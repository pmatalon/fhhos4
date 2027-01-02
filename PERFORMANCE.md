# Performance

Performance is key for this project. This file is what is current: the rules, how to measure and validate a change, the
profile, and the next optimization ideas with their expected gains, so that each optimization starts from data. The
measurements themselves, each with its date, are in its log, `performance/` (search it, don't read it whole):
- `performance/done.md`, "Done": the optimizations done and the ideas measured;
- `performance/mpi.md`, "Distributed memory (MPI)": several processes, the cluster's rounds;
- `performance/clients.md`, "NGSolve", "Code_Aster", "PETSc", "QuickPEM++": the client codes and the other solvers
  (Disk++ and HArDCore3D: "Done");
- `performance/design-choices.md`, "U-AMG's design choices": the measurements behind them.

A section named in quotes here, in the log or in a comment of the code ("Done", "Distributed memory (MPI)"...) is one of
these files. After measuring or optimizing, record the measurement in its file, and update the profile and the ideas
here (an idea done or rejected moves to the log).

## Rules

- **The papers stay reproducible.** With the default options, the iteration counts of `reproducibility/*.md` must not
  change (`ctest` checks them).
- **Rounding-level differences are allowed.** A change may reorder the arithmetic operations (the order of a sum,
  several partial sums, vectorized reductions...) if it helps performance, even if the results are then no longer
  bit-identical. A change of the numerical method (another smoother, prolongation, precision...) must be an opt-in
  option, never the default. A bit-identical change is the easiest to validate (`solutions.sh`): prefer it when it
  costs nothing. The sign of a zero never counts (+0 and -0 are equal).
- **Measure before and after**, sequential (`-threads 1`) and parallel (default: all logical cores, 16 here, and since
  2026-10-08 one thread per physical core, 8 here, in the solver; the solver measurements before that date used 16),
  elapsed time,
  best of 2 runs. The noise is about ±10% (WSL2). Run nothing else meanwhile: no build, one heavy job at a time
  (13 GB of RAM).
- The 2023 AMG paper reports **sequential** CPU times (§4.2, Fig. 4.5): parallel gains don't show there,
  sequential ones do.
- **Comparisons with other solvers** (BDDC, BiCGSTAB, MUMPS...) keep the same configured tolerance for both (each
  solver its own norm), even when U-AMG's true residuals end up much smaller: a user who changes solvers keeps the
  tolerance. A looser tolerance for U-AMG is never a speedup; the gains come from cheaper or fewer iterations, or a
  cheaper setup.

## Machine

AMD Ryzen 7 7735HS (8 cores, 16 threads), 13 GB of RAM, WSL2, a laptop: on battery, everything is ~35% slower
(2026-10-13); `cat /sys/class/power_supply/AC1/online` gives 1 when it is plugged in. No `perf` in WSL2; `valgrind` is installed (system,
`/usr/bin/valgrind`, not in the conda env), `gdb` is not but may be.

Memory: WSL can crash (the whole VM restarts). It crashed twice on 2026-10-04 during a measurement, cause not
identified: once during runs of `timing.sh`, once during a build with two compilations in parallel (`Program.cpp`
alone peaks at ~3.5-4 GB). The measurement was then redone with `ninja -j1` and a watchdog that kills the compiler
or the run if `MemAvailable` drops below 2.5 GB: the minimum was 7.4 GB (runs of `timing.sh`: at most 2.5 GB each),
no crash. `/tmp` is a tmpfs (in RAM): put no build tree there.

Fresh memory is slow (page faults): the first write to newly allocated memory runs at ~1.3 GB/s, against ~12 GB/s
once mapped, and ~2.5 GB/s with `madvise(MADV_HUGEPAGE)` (transparent huge pages are in `madvise` mode). glibc maps
the large allocations afresh each time (and unmaps them when freed): a large array allocated at each step (e.g. each
coarsening pass) pays it each time. Reuse such buffers (`LocalMatrices` does).

## How to measure

The scripts and headers are in `scripts/perf/` (run the scripts from `build/`, with the conda env activated; keep a
copy of the old binary, e.g. `cp bin/fhhos4 /tmp/fhhos4_before`, to compare with it).

- **Times**: `scripts/perf/timing.sh <output dir> [binary]` runs the reference cases below, sequential (`-threads 1`)
  and parallel (`-threads 0`), twice each, and writes the best times in `best.txt`. They come from the `Setup` and
  `Solving` rows (`Elapsed time` column) of the table printed after the solve.
- **Reference cases** (U-AMG, with the smoother of the measurements below, block Gauss-Seidel: the default is block
  Chebyshev since 2026-10-28):
  - Cube-tet, k=0: `./bin/fhhos4 -geo cube -mesh tetra -k 0 -n 32 -s fcguamg -smoothers bgs -no-cache` (318k face unknowns)
  - Cube-cart-aniso100: `./bin/fhhos4 -geo cube -mesh cart -mesher inhouse -k 0 -n 64 -aniso 100 -s fcguamg -smoothers bgs -no-cache`
  - High order: `./bin/fhhos4 -geo cube -mesh tetra -k 2 -n 16 -s fcguamg -smoothers bgs -hp-cs h -no-cache` (262k face unknowns).
    `-hp-cs h`: the h-coarsening of the k=2 blocks, the default until 2026-10-05, on which the k=2 measurements of
    this file were made. The default is now p_h (see Done).
  - The variants of Fig. 4.5 / Table 4.4: `-coarsening-prolong 6` (P_F, default), `4` (Q_F^smooth), `5` (P_F^(0)), `3` (Q_F).
- **Times by phase and level (library)**: `Verbosity = 3` (the program's `-s fcglibuamg`) prints the wall time of each
  phase of the setup (condensation, aggregation, prolongations, coarse operators, smoothers, factorization of the
  coarsest level...) and of the solve (smoothing, residuals, restrictions, prolongations, Krylov iterations of the
  K-cycle, coarse solve, Krylov method), then the share of each level (`src/Utils/PhaseTimes.h`: a phase's time
  excludes the coarser levels, so a slow coarse solve shows on the coarsest level): the first look before `Prof.h`.
- **Profiling**: no sampling profiler, so temporary wall-clock timers around the steps, per multigrid level:
  `scripts/perf/Prof.h` (`PROF_START`/`PROF_STOP`, printed at exit). Include it in the files to instrument, never
  commit the instrumentation. It also counts each region's page faults, the process's and the calling thread's: a
  region whose faults are all the calling thread's writes its fresh memory sequentially (Done, "OpenMP scaling of the
  library's setup and solve": the instrumentation scripts and the A/B of library variants by `LD_PRELOAD` in
  `build/prof_omp2/`). Profile on a problem that doesn't fit in the caches (Cube-tet n=48 rather than n=32, with
  glibc's thresholds of a large problem), or the vector operations look cheap.
- **Validation of a change**: the `validate` skill (`.claude/skills/validate/SKILL.md`): the version before saved,
  `scripts/perf/solutions.sh` (the solutions of ~40 cases bit for bit against it), `ctest` (the papers' iteration
  counts), the other build trees. Also:
  - `scripts/perf/amg_papers.sh <output dir> [binary]`: the AMG configurations of the papers, at reduced sizes (the
    paper sizes don't fit in 13 GB), 30 runs in ~6 minutes. Then `scripts/perf/fingerprint.sh <dir before> <dir after>`
    compares their iteration tables (iteration, inner iterations, residual): they must be identical.
    The runs: Cube-cart n=32, Cube-tet n=16, Complex-tet (`-geo platewith4holes`) n=4, Heterog1e8 n=256,
    Cube-cart-aniso100 n=32, Cube-tet-aniso20 n=16 and Cube-tet n=32 (Fig. 4.4), each with `fcguamg` and
    `fcgaggregamg`; Cube-tet n=16 with `-cs mpa|dpa`; Cube-tet n=16 and Cube-cart-aniso100 n=32 with
    `-coarsening-prolong 3|4|5|6`; the biharmonic Table 3 runs (n=8,16, `-bihar-prec s|no`) and the commented-out
    k=3 runs (`-opt2 0|2`) of `2023_biharmonic_problem.md`. After a change that reorders operations, the residuals
    may differ in their last digits: the iteration counts must be identical.
  - When replacing a computation: temporary bit-for-bit checks of each new matrix against the old computation,
    with `scripts/perf/BitCheck.h` (same structure, `memcmp` of the values), on the runs of `amg_papers.sh`
    (`grep BITCHECK` in the logs).
- **Setup only (U-AMG)**: `scripts/perf/UAMGDump.h` dumps the inputs of `UncondensedAMG::Setup()` (the condensed
  operator, A_TT, A_TF, A_FF and the parameters of the multigrid; temporary instrumentation, see the header), and
  `scripts/perf/uamg_harness.cpp` runs the setup alone on them (`build_uamg_harness.sh`: ~30 s to compile with the
  flags of the build, against a ~2.5-minute rebuild of `Program.cpp`, and no assembly: 178 s sequential at k=2 n=16).
  Its setup times are within 5-15% of `timing.sh`'s. It can save the operator and the prolongation of each level,
  and compare two such runs (same structure? largest differences): the quick check of a change of the setup, before
  the validation above. Compile it against a `git archive` of HEAD for the "before" times.
- **On several processes (MPI)**: `scripts/perf/scaling_mpi.sh <output dir> <arguments>` (from `build-mpi/`), see
  "Distributed memory (MPI)" below.
- **On a cluster without internet (PBS)**: `scripts/cluster/pack.sh` makes the conda env (conda-pack, for the cluster's
  glibc) and the sources to copy there; `scripts/cluster/run.pbs`, submitted from the sources, builds, runs `ctest`
  and the scaling runs on one node (or across several: step `nodes`), several versions in the same job (`OTHERS`);
  `scripts/cluster/collect.sh <job>...` puts the jobs' logs into one archive to bring back (the comments of the
  scripts).
  Plots: `scripts/perf/plot_scaling.py <output dir> [<label>=]<results dir>...` (matplotlib): strong scaling per case
  and weak scaling, setup and solve apart, several runs overlaid (the last in solid lines).
- **Memory per process**: `scripts/perf/Mem.h` (`MemPoint("label")` at the steps to measure: the resident memory and its
  peak since the previous point, per process, on stderr; temporary instrumentation, never committed). Run the cases
  sequentially, under a watchdog on the sum of the processes' resident memory.
- **Kernel micro-benchmarks**: the matrices of a run can be exported with `-export mg -o <dir>` (`levelN_A.dat`,
  `levelN_P.dat`, `levelN_R.dat`, Matrix Market, 17 digits) and loaded with `Eigen::loadMarket` in a standalone
  program compiled with the flags of the build (`grep FLAGS build/build.ninja`): iterating on a kernel then takes
  seconds instead of a 2-minute rebuild of `Program.cpp`. Check its outputs with `memcmp` against the old kernel.

## Exactness facts (to keep the results bit-identical)

- **Eigen's sparse product** `A * B` (row-major): each coefficient is summed in the storage order of the row of `A`,
  the first term is assigned (not added to 0), the explicit zeros are kept, and the rows are sorted.
  `SparseMatrixOps::Multiply` does the same, whatever the number of threads. Eigen evaluates the products from left
  to right: `P.transpose() * S * P` is `Multiply(Multiply(Pt, S), P)`.
- **`S.selfadjointView<Eigen::Lower>()`** only reads the lower triangle: `SparseMatrixOps::FullFromLower(S)`. It
  matters: the Galerkin operators are not bitwise symmetric.
- **`NonZeroCoefficients::Add`** drops the coefficients of absolute value <= `NonZeroCoefficients::ZeroThreshold`
  (1e-15). `setFromTriplets` sorts the rows and sums the duplicates.
- These facts matter when a change must be bit-identical (e.g. a refactoring, to validate it with `solutions.sh`).
- **Eigen's sparse matrix-vector product** (row-major, Eigen 3.5 of the conda env): each row is summed with two
  accumulators, for the even and odd positions of the row, added at the end (`res += alpha * (even + odd)`). Its
  sparse triangular solves (`triangularView<Lower|Upper>().solve()`) subtract the products one by one, in the order of
  the row, then divide by the diagonal. The build targets `-march=nocona` (no FMA): `a*b + c` is a multiplication then
  an addition, so hand-written loops reproduce these exactly (`GaussSeidel`'s kernels do).
- **Products by zero**: `s - a*0 = s` (exactly, up to the sign of a zero `s`): the products by an initial guess x = 0
  can be skipped (`BlockGaussSeidel` does). The flag `xEquals0`, passed down the cycle, says when x = 0: in the first
  sweep of the pre-smoother of every coarse level (the coarse correction starts from 0, `Multigrid.h`), and of the
  fine level when the multigrid is the preconditioner of FCG (`fcguamg` etc.: each application solves A e = r from
  e = 0, `Preconditioner.h`). Not on the fine level of a standalone multigrid (`-s uamg`, `mg`...) after its first
  iteration, nor in the later sweeps of a pre-smoother with several iterations, the second visit of a coarse level
  in a W-cycle, or the post-smoother.
- **The hybrid smoothers** (`hbgs`, `hrbgs`: Gauss-Seidel inside the chunk of rows of each thread, Jacobi between
  the chunks) give results that depend on the number of threads, not on the run (since 2026-10-11: the values of the
  other chunks from the start of the sweep, see Done; before, a thread read x while another one wrote it). On 1 thread
  (and the scalar ones on a matrix of at most 20000 non-zeros), they are the sequential smoothers, bit for bit.

## Current profile (U-AMG; parallel: 16 threads, the default before 2026-10-08)

**OpenMP scaling, what stays sequential** (2026-11-21, after Done "OpenMP scaling of the library's setup and solve",
whose conditions: Cube-tet k=0 n=48, `-s fcglibuamg`, glibc's thresholds of a large problem, instrumented build,
medians of 5 interleaved runs). By step, 1 / 8 threads (s), and the speedup on 8 threads (the laptop's memory-bound
limit: ~3.5x, Done):
- Setup 6.32 / 1.98 (3.2x): the passes 4.26 / 1.25 (3.4x): `ComputeProlongation()` 1.70 / 0.40 (4.2x), `Build()`
  0.78 / 0.19 (4.0x), local Galerkin products 0.67 / 0.17 (3.9x), interface collapsing 0.56 / 0.13 (4.2x),
  decomposition 0.40 / 0.14 (2.9x), the aggregation 0.165 / 0.186 (sequential: its order 0.046 / 0.065, its greedy
  0.096 / 0.113; since then, Done: the order parallel, 0.046 on 8 threads; the greedy on renumbered cells on 8 threads,
  `Aggregate()` x0.86). Outside the passes: the condensed matrix 0.59 / 0.18 (3.2x), the chaining of P 0.51 / 0.17
  (3.0x), the smoothers (Lanczos) 0.40 / 0.14 (2.9x), the assembly of the coarse operators 0.17 / 0.045 (3.8x),
  `R = P^T` 0.15 / 0.06 (2.4x), the condensation 0.14 / 0.08 (1.7x: not explained).
- Solve 6.55 / 2.15 (3.0x): the cycle 6.24 / 1.91 (3.3x; post-smoothing 3.4x, pre-smoothing 3.2x, restriction 3.6x,
  prolongation 2.9x), FCG's vector operations 0.17 / 0.095 (1.75x), the K-cycle's 0.023 / 0.014.
- The sequential first writes of fresh memory: 18 MB in the setup (361 MB before), 8 MB in the solve (the first
  iterations).

So on 8 threads the setup's only sequential step left is the aggregation (9% of it, its greedy since 2026-11-23; Done:
an exact parallel greedy costs more than it saves), and the others gain 2.4-4.2x against a memory limit of ~3.5x here:
bound by the laptop's memory (2 channels), not by sequential parts. The steps at 2.4-3x (decomposition, chaining,
smoothers, `R = P^T`) do scattered writes or grow their chunks by `push_back()` (`BuildByRows()`). On 32 cores of the
cluster (2026-11-22, in "Distributed memory (MPI)"): the aggregation becomes 26% of the setup, the smoothers barely
scale, and the solve loses 1.2-1.3x to the NUMA placement across two NUMA nodes.

**Setup and solve by step through the library, 1 / 8 threads** (2026-11-21, `3b42f153`, before the OpenMP changes
above; the question: why do threads gain less than processes on the cluster?). Cube-tet k=0 n=32 (318k faces, 24 iterations), `-s fcglibuamg`,
`OMP_NUM_THREADS`, plugged in, the second of 2 runs (within 2% of the first); timers of `Prof.h` in a copy of the sources (`build/prof_omp/`). Setup 1.37
/ 0.53 s (2.6x), solve 1.15 / 0.53 s (2.2x). By step, 1 / 8 threads (s):
- The passes 1.13 / 0.41: prolongation 0.41 / 0.08, Galerkin products 0.17 / 0.05, `Build()` 0.16 / 0.06,
  interface collapsing 0.11 / 0.04 (3-5x); chaining of P 0.16 / 0.08, decomposition 0.08 / 0.04 (2x); the pairwise
  aggregation 0.035 / 0.052, slower on 8 threads (sequential: its order defines the aggregates). The freeing between
  the passes is gone (0.001).
- Outside the passes: the condensation 0.03 / 0.02 and the condensed matrix 0.09 / 0.04, the smoothers 0.06 / 0.035
  (Lanczos), `R = P^T` 0.02 / 0.01, the assembly of the coarse operators 0.04 / 0.01.
- Solve: the cycle 1.09 / 0.44; FCG's own vector operations (Eigen's dots and updates, sequential) 0.044 / 0.063,
  slower on 8 threads: 12% of the solve there. Its `A d` comes from the cycle (0 s).
- Fresh memory: with glibc keeping the freed memory mapped (`MALLOC_MMAP_THRESHOLD_=33554432
  MALLOC_TRIM_THRESHOLD_=4294967296 MALLOC_TOP_PAD_=268435456`), on 8 threads, medians of 5 interleaved runs: setup
  0.538 -> 0.491 s (-9%), solve 0.516 -> 0.516 s (the -15% / -16% of a first pair of runs was noise). Page faults
  (`getrusage` in the timers): the setup 22.8k -> 13.9k (`R = P^T` 3.9k, condensed matrix 3.7k, chaining 3.6k,
  prolongation 3.4k, decomposition 2.9k, `Build()` 2.5k...), the solve's cycle 6.7k -> 0 (~1 MB per iteration: glibc
  already reuses most of the freed vectors), FCG 0: allocating the solve's vectors once gains nothing at this size;
  with every vector fresh (a large problem), -35% of the solve (Done, "The vectors of the solve allocated at the
  setup"). On 1 thread, too noisy that day to conclude (1.1-2.6 s for the same solve: an indexer running). The setup
  on a problem 30x larger: +26% (Done, "The setup's arrays").

On 8 threads, no step left dominates the setup: the steps that gain only ~2x may be the laptop's bandwidth (one thread
reads half of it); the cluster's 32 cores: 2026-11-22, in "Distributed memory (MPI)".

| Case | Setup, sequential / parallel | Solve, sequential / parallel |
|---|---|---|
| Cube-tet k=0 n=32 | 3.2 / 1.7 s | 0.7-0.9 / 0.7-0.9 s |
| Cube-cart-aniso100 n=64 | 4.2 / 2.5 s | 0.5 / 0.5 s |
| Cube-tet k=2 n=16 | 3.7 / 1.8 s | 3.7 / 3.5 s |

**Setup breakdown before the flat passes** (2026-10-12, see "Coarsening passes on flat arrays" in Done for what
remains; timers of `Prof.h` in a copy of `src/`, `build/bench_setup/`:
`uamg_harness` on the dump of Cube-tet k=0 n=32, the scratch driver on HArDCore3D's 32^3 systems; logs in `logs/`).
The setup is the h-coarsening passes of the first h-coarsened level, at any k: at k >= 1 (`p_h`), the p-levels only
cost their extraction and smoothers, and the passes run on the k=0 level.
- Cube-tet k=0 n=32 (318k faces), 1 / 4 threads: setup 3.57 / 1.94 s, of which level 0 3.30 / 1.77 s: 4 passes on
  nearly the fine size (faces 1.45x, 2.22x, 3.45x, 5.57x fewer; tetrahedra share one face per pair). By step, all
  levels: hybrid meshes 1.47 / 0.80 s (`Build()` 0.55 / 0.23, of which neighbours and couplings 0.36 / 0.12;
  `Coarsen()` 0.85 / 0.52, of which the aggregates' neighbours (`std::map`) 0.28 / 0.11, removed faces 0.21 / 0.08,
  pairwise aggregation 0.18 / 0.16 and interface collapsing 0.17 / 0.17, both sequential; auxiliary coarse meshes
  0.08 / 0.05); P_F 0.73 / 0.32 s (`IterationMatrix()` 0.18 / 0.05, rows of the removed faces and their block Jacobi
  0.17 / 0.07, `Theta()` 0.16 / 0.08, `J * Y` 0.09 / 0.04, `Pi`, `Pi * Theta`, row selections 0.12 / 0.06); local
  Galerkin products 0.51 / 0.17 s (products 0.32, decomposition 0.15, assembly 0.04 on 1 thread); `BuildQ_F`,
  `BuildQ_T` 0.24 / 0.15 s; the other products (`Q_T^T A_T_F`, `A_T_Tc`, `A_T_Fc`) 0.21 / 0.09 s; chaining of P
  0.14 / 0.08 s; freeing the meshes and matrices of the passes 0.10 / 0.15 s; `R = P^T`, smoothers, coarse solver
  0.04 / 0.04 s. Peak 0.6 GB.
- HArDCore3D 32^3, symmetric path (driver, `sym=1`, FCG), 1 / 4 threads: k=0 (95k faces) setup 0.53 / 0.36 s for a
  solve of 0.22 / 0.16 s, of which the 3 passes of level 0 0.45 s (1 thread); k=1 setup 0.71 / 0.45 s (solve 1.02 /
  0.67 s): extraction of the p-level 0.05 / 0.03 s, smoothers 0.06 / 0.04 s, passes of the k=0 level 0.51 / 0.29 s.
  Non-symmetric path (`diff_n32_k1`, 1 thread): 0.73 s, of which extraction 0.09 s, downwind orders 0.06 s, passes
  0.44 s. fhhos4 Cube-tet k=2 n=16 (`p_h`, 1 thread): 0.46 s, of which smoothers and extraction 0.14 s, passes 0.30 s.
- No step dominates (about 15 steps of 0.1-0.4 s on 1 thread), and none is arithmetic: a pass costs ~10 us per
  element at level 0 (2.9 s for the 305k elements of the 4 passes), thousands of cycles for 4-10 faces, i.e.
  vectors per element, face and aggregate, `std::map`s, mutexes, triplets sorted by `setFromTriplets`, `block()`
  scans and the freeing of all of it. On 4 threads, the sequential parts (pairwise aggregation, interface collapsing,
  freeing) take 0.48 of the 1.94 s. Hence idea 2, extended to the whole pass (done).

**Solve at k=2 through the library, default smoother (Chebyshev of the 4th kind, degree 2)** (2026-10-19; NGSolve's HDG
systems exported to `build-python/profile/`, the public API driven by `driver.cpp`, wall-clock timers of `Prof.h` in a
copy of the sources (`tree/`), callgrind on 1 thread; `PCoarsening::ToZero`, so k=2 -> 0 directly, as `Minus2`).
- Cube-tet 27k cells (313k face DoFs, 12.7M non-zeros, blocks 6x6), 42 iterations: solve 3.18 s on 1 thread, 1.52 s on
  8. The fine level's smoothing is 88% / 80% of it (pre 1.20 / 0.50 s, post 1.60 / 0.71 s); the coarse levels (K-cycle)
  0.35 / 0.21 s, the transfers 0.08 / 0.07 s. Per iteration, the fine level does 5 products by A (pre-smoother from 0:
  2, with the residual; post-smoother: 3, with A x for FCG) and 4 sweeps of block solves: one SpMV 8.4 / 4.4 ms (8
  threads: 34.5 GB/s, the machine's bandwidth), one block-solve sweep 3.6 / 0.93 ms (Eigen's LU solves of the 6x6
  blocks: ~20% of the instructions of the run, callgrind). So 42 + 14.5 + ~10 ms (vector updates) per iteration on 1
  thread, 22 + 3.7 + ~3 ms on 8. Lanczos (10 iterations) 143 / 67 ms of the setup (1.43 / 0.48 s).
- Square-tri 189k cells (848k face DoFs, 12.7M non-zeros, blocks 3x3), 16 iterations: solve 2.72 s on 1 thread, 1.32 s
  on 8. Fine smoothing 1.72 / 0.67 s, coarse levels 1.22 / 0.63 s (31-45%: the k=0 p-level has 1/3 of the fine rows,
  visited twice per iteration by the K-cycle). One SpMV 11.1 / 5.5 ms, one block-solve sweep 11.3 / 3.0 ms: on 3x3
  blocks, Eigen's LU solves cost as much as the product by A. Lanczos 0.30 / 0.13 s of the setup (2.24 / 1.01 s).
- Against NGSolve's BDDC + CG on 8 threads (Cube-tet k=2: 22 ms per iteration vs U-AMG's 35 ms): see the ideas
  "Inverse diagonal blocks" and "Block CSR storage" below, the two levers this profile sizes.

**The assembly (printed as "Assembly time", not in the Setup row) dominates the runs** (2026-10-04, `timing.sh`
logs, sequential / 16 threads): Cube-tet k=2 n=16 178 / 38 s (setup 3.7 / 1.8 s); Cube-cart-aniso100 n=64 102 / 16 s
(setup 4.2 / 2.5 s); Cube-tet k=0 n=32 5.1 / 1.4 s. Breakdown (timestamps of the assembly log, n halved):
- The static condensation (`A_T_ndF^T * Solve_A_T_T(A_T_ndF)`, global product) takes 0.08 s: negligible.
- k=2 (Cube-tet n=8, 27.5 s): computing the local matrices takes 26.9 s (~9 ms per element). Not profiled yet.
- Cartesian meshes (Cube-cart n=32, 13.2 s, with or without `-aniso`): the right-hand side takes 12.5 s (0.1 s on a
  tetrahedral mesh). On a Cartesian cell, `ReferenceCartesianShape::Integral(RefFunction)` integrates a
  non-polynomial function with `GaussLegendre::MAX_POINTS` = 20 points per direction (8000 in 3D), and
  `PhysicalShape::InnerProductWithBasis` evaluates f again for each basis function; tetrahedra use Keast's default
  rule (degree 8). Fewer points change the right-hand side at the level of the quadrature error (opt-in, or a
  decision); evaluating f once per point for all the basis functions is bit-identical (10x fewer evaluations at k=2).
- Still so on 2026-12-14 (`9183c250`, callgrind, Cube-cart inhouse n=8, 1 thread; assembly 1.08 s at k=1, 3.18 s at
  k=2, plugged in, best of 2): the right-hand side (`HHOCellSpace::InnerProdWithBasis`) 87% of the assembly's
  instructions at k=1, 73% at k=2; the local matrices (`AssembleLocalMatrices()`) 11% / 26%; the L2 error after the
  solve (same quadrature, not in "Assembly time") costs as much as the assembly at k=1 (7.3 / 8.2 G instructions),
  half of it at k=2 (11.2 / 24.7 G); the sine 42% of the whole run at k=1. Since 2026-12-18 the source term takes k+2
  points per direction (Done): negligible; the L2 error keeps the 20 points. See Next ideas, "The assembly on
  Cartesian meshes".
- Basis ids (2026-10-07: the matrices stored by the reference shapes are keyed by `FunctionalBasis::Id`, an atomic
  counter, instead of the address of the basis): assembly, setup and solve times unchanged on Cube-tet k=0 n=32,
  k=2 n=16, Cube-cart k=2 n=24 and the cases of `timing.sh` (Cube-tet k=2 n=16, 16 threads, interleaved runs:
  44.8 / 47.7 s before, 44.8 / 47.4 s after). Square-tri got faster: k=3 n=128 sequential 49-60 -> 39-43 s,
  k=1 n=256 10.2 -> 9.7 s. Not explained (no work removed; the bases are 8 bytes larger: memory layout?).

The breakdowns below, except the first, were measured before the optimizations of the hybrid meshes and of the
Galerkin products (see Done).

- **Setup after the local Galerkin products** (2026-10-04, `uamg_harness` with timers, sequential / 16 threads).
  k=2 n=16 (3.8 / 1.8 s): the coarsening passes take 2.7 / 1.3 s: building P_F 1.05 / 0.46 s (`Theta()` 0.53 /
  0.29 s, `BlockJacobi::IterationMatrix()` 0.21 / 0.05 s, `J * Y` 0.11 / 0.05 s, row selections 0.09 / 0.05 s), the
  local Galerkin products and their companions 0.56 / 0.23 s (see Done), the hybrid meshes 0.28 / 0.22 s; the rest
  (chaining of P, `R = P^T`, smoothers, coarse solver) 1.1 / 0.5 s. k=0 n=32 (2.9 / 1.7 s): the passes take 2.7 /
  1.3 s: hybrid meshes 1.17 / 0.67 s, building P_F 0.67 / 0.25 s, local Galerkin products and companions 0.59 / 0.20 s.
  See the ideas 2 to 5.

- **The solve barely benefits from the threads** (except with the library's default hybrid smoother, see Done).
  The sweeps of the default smoother (lexicographic Gauss-Seidel, as in the paper) are sequential; only the residual/`Ax` products and the intergrid transfers are parallel. Those are
  Eigen's: its row-major sparse matrix x vector product is already parallel (OpenMP, from 20000 non-zeros, dynamic
  schedule), so rewriting it adds no parallelism. And it is memory-bound: one thread already reads ~17.5 GB/s of the
  machine's ~35 GB/s, so the threads give at most ~2x on it (k=2, fine A: 7.4 -> 4.1 ms). Eigen's sequential
  operations are the sparse x sparse products and the transposes (in the setup: replaced by `SparseMatrixOps`), the
  products by a transposed matrix or a `selfadjointView` (scatters; not in the default solve path), and the
  triangular solves (sequential by nature).
- **Solve, k=0, sequential (0.8-0.9 s)**: the fine level is 2/3 of it: smoothing 0.42 s (post-smoother, backward
  sweep + `Ax`: 0.24 s; pre-smoother, forward sweep from 0 + residual: 0.18 s), prolongation 0.11 s, restriction
  0.10 s; level 1: 0.15 s. The fine kernels are limited by their scattered accesses to x: the numbering of the fine
  faces (GMSH) has little locality (mean |i-j| ~38000 over the non-zeros, against ~1100 on level 1, numbered by the
  aggregation), the fine SpMV runs at ~9 GB/s against ~19 GB/s on level 1. The division by the diagonal is not
  what bounds the sweeps: multiplying by its precomputed inverse instead gives no measurable gain.
- **Solve, k=2, sequential (3.7 s)**: by level, L0 2.1 s, L1 1.0 s, L2 0.2 s. Smoothing 2.75 s, of which the
  residual/`Ax` products after the block sweeps take ~0.6 s; restriction 0.32 s and prolongation 0.30 s (P has 37
  non-zeros per row at k=2: about as many as A); coarse solve 0.01 s.
- **Setup, k=0, 16 threads (2.1 s)**: hybrid meshes 0.9 s (build 0.16 s + auxiliary coarse mesh 0.12 s + coarsening
  0.45 s, including the sequential pairwise aggregation 0.18 s and interface collapsing 0.19 s + freeing 0.17 s);
  sparse products 0.4 s; `FullFromLower(S)` 0.16 s; `BuildQ_F` 0.10 s; `Theta()` 0.08 s; other transposes 0.09 s.
- **Setup, k=2, 16 threads (3.7 s)**: sequential transposes 1.2 s (`FullFromLower(S)` 0.81 s, `R = P^T` 0.24 s,
  column-major copy of `A_T_F` in `HybridAlgebraicMesh::Build()` 0.20 s); products 1.2 s (including `P^T*S` 0.52 s
  and `(P^T*S)*P` 0.43 s); `Theta()` 0.28 s; P chaining 0.20 s; hybrid meshes 0.4 s.
- **The setup is a sequence of pairwise passes** (measured 2026-10-03, timers per pass). `-cs mpa` (default) repeats
  the pairwise aggregation until the face coarsening factor reaches 3.8: Cube-tet k=0 n=32, 13 passes over 4 levels
  (4 on level 0: the face count only drops by 1.45x per pass at first); Cube-cart-aniso100, 2 per level. Each pass
  rebuilds a hybrid mesh, builds P_F and computes `P^T S P`, and the non-zeros of S barely drop from one pass to the
  next (level 0, k=0: 2.18M, 2.18M, 1.91M, 1.60M; k=2: 10.6M, 10.3M, 8.9M, 7.4M), so every pass costs about as much as
  the first: the passes after the first take 46-48% of the setup at k=0, 27-38% on Cube-cart-aniso100 n=64, 53-57% at
  k=2. Sequential / 16 threads, over all passes: the pairwise algorithm itself (`PairwiseAggregation::Perform`) 0.14 /
  0.18 s at k=0 (4% / 9% of the setup), 0.01 s at k=2; the hybrid-mesh bookkeeping around it 1.66 / 0.91 s at k=0
  (43-44%), 0.62 / 0.51 s at k=2; the algebra (P_F, Galerkin products, chaining) 1.77 / 0.73 s at k=0, 7.5 / 2.8 s at
  k=2 (sequential: `P^T*S` 2.0 s, `(P^T*S)*P` 1.6 s, `FullFromLower(S)` 1.5 s; replaced since by the local Galerkin
  products, see Done).
- **Eigen's own kernels are at the hardware limit: neither rewriting them nor BLAS/LAPACK would help** (micro-benchmark,
  2026-10-03, exported matrices of Cube-tet k=0 n=32 and k=2 n=16, flags of the build). Sparse matrix-vector product
  (`A`, `P`, `R` of levels 0-1): hand-written CSR loops (1 or 4 accumulators) take the same time as Eigen's, within the
  noise. At k=2, Eigen's reaches 18 GB/s sequential and 32 GB/s on 16 threads, for a read bandwidth of 17.5 / 35 GB/s.
  At k=0, the fine `A` (12 GB/s) and `R` stay below it because of their scattered accesses to x (see above), which no
  SpMV implementation avoids. OpenBLAS (in the conda env; it selects AVX2 kernels at runtime): `ddot`/`daxpy` take the
  same time as Eigen (n ~300k, ~0.05-0.1 ms). On the 6x6 diagonal blocks (k=2), LAPACK `dgetrs` is 1.8x slower than
  Eigen's `PartialPivLU::solve` (126 vs 70 ns per block) and BLAS `dgemv` 2.1x slower than Eigen's product (43 vs
  20 ns): the call overhead dominates at this size. The rewritten smoothers are faster because they read the matrix
  fewer times, skip work and run in parallel (see Done), not because their primitives are faster than Eigen's. The
  remaining gains are in fewer bytes per non-zero (block CSR), locality, and fused passes.

## Next ideas, by area

Each with its expected gain. An entry done or rejected moves to the log (`performance/`), its measurements with it; the
history of the entries trimmed here is in the log's "From Next ideas".

### Threads and NUMA

- **What the NUMA fix left** (the fix: 2026-12-23, commit ba83c648, the solve x0.93 at k=0 n=64 and x0.90 at k=2 n=32 on
  1 x 32; its diagnosis and the follow-ups: "Distributed memory (MPI)") — on a cluster node (the laptop has one NUMA
  node), bit-identical or without code:
  - the pre-smoother's block inverses, zero-filled by the calling thread (`BlockDiagonalSolver::SetupFromBlocks()`,
    `blocksT.resize()`): to write first with the static split, as `CopyFrom()`;
  - the smoothers' work vectors, in memory that malloc reuses already placed: fresh memory for them, first
    `GLIBC_TUNABLES=glibc.malloc.mmap_threshold=1048576` in the environment (turns off glibc's growing threshold; no
    code). The interleave gains 4% more: the bound of both; the setup's slowdown at k=2 (x1.09) is the work vectors;
  - Lanczos's products in the smoothers' setup on 1 x 32 (profiled 2026-12-23): 0.105 of 0.122 s at k=0 n=64 (32 x 1:
    0.013), level 0's ten products of Eigen's `Ap.noalias() = A * p` at ~20 GB/s: `SparseMatrixOps::MultiplyInto()`
    there instead (bit for bit), and `scripts/perf`'s micro-benchmark of Eigen's product on the cluster's 32 threads,
    to find why;
  - the k=0 gap that the interleave leaves (1.53 times on 1 x 32): `perf stat` with the events' names fixed;
  - one process on a whole node (the round of 2026-12-31): from 64 threads to 128 (the second processor) the weak
    scaling's work doubles and its times x3.5 (the condensation x5.7, the smoothing x4.4); on 128 threads the strong
    scaling is slower than on 64.
- **The aggregation in parallel** — what is left (the order and the greedy in parallel: "Done", 2026-11-23 and
  2026-11-25; on 32 cores the order 0.103 -> 0.032 s, the greedy 0.166 -> 0.098 s, 2026-12-23; small at k=2, where it
  runs on the k=0 level).
  - The order: its per-cell data together as the sequential order's (the claim, the start and size of the neighbour
    list, the count in one struct: ~6 accesses per cell instead of ~9, ~1.5 times faster parallel levels), and a
    threshold of ~300-500 cells on 8 threads (the levels on one thread are 0.009 of its 0.046 s).
  - The greedy, the options left, estimated on 32 threads at k=0 n=64:
    - Overlapping it with work that does not depend on it: level 0's smoothers' setup (it reads only level 0's
      operator: in double, in single precision, or in block CSR built from it by `OnStartSetup()`, and for a
      non-symmetric matrix the downwind order, also from the operator) and the first pass's decomposition (only the
      lists of `Build()`). At most ~0.1 s (the smoothers' setup), 0.05-0.08 s likely; nothing on one thread or with
      processes, less now that the greedy is faster. High cost: the greedy on its own thread beside an OpenMP team of
      one thread fewer, the order of the setup changed across `Multigrid.h`, `Level.h` and `UncondensedLevel.h`, logs
      from two threads, the MPI calls on the main thread only, the coarsening that stops at level 0.
    - Opt-in, the cells split among the threads: as the processes do (ranges of cell numbers, an order and a greedy
      per thread: the whole aggregation 0.28 -> ~0.02 s, the setup -23%; the aggregates depend on the number of threads
      and on the numbering of the cells, whose ranges are not compact subdomains), or the parallel order cut into one
      block per thread (consecutive levels of the search: compact layers), the same greedy in each, the cells of the
      other blocks unavailable (the aggregates of the sequential greedy except near the boundaries of the blocks; the
      greedy, ~0.1 s after the renumbering, -> ~0.01 s, the setup -8%; ~40 lines, an option of the library and the
      program, its documentation and a test). The iterations vary by at most one with the processes; to check with
      `amg_papers.sh`.
- **The condensation, 1.7x on 8 threads** (0.14 / 0.08 s at n=48) — to profile: its sequential part is not known (its
  loops are parallel; the per-cell heap allocations of Eigen's dense blocks, `_W`'s outer index zero-filled by Eigen?).
- **`BuildByRows()`'s chunks** (the products, the chaining of P, 3.0x on 8 threads): each chunk's vectors grow by
  `push_back()` (reallocations: about twice the final bytes written, and fresh memory), then are copied into the
  matrix. A symbolic pass (the sizes of the rows) would write the matrix once, at the cost of a second pass over the
  products' rows: to measure. The chunks are padded against false sharing since 2026-12-09 (Distributed memory): its
  3.0x not measured again.

### Several processes

- **Stage 2: the coarse levels on rank 0's node** (ADR-0026; the measurements: "Distributed memory (MPI)") — for
  more than 1024 processes. Implemented 2027-01-02, to measure. At M = 20 and R = 1000 (the library's defaults), from
  128 to 1024 processes, the solve without the coarse solve is flat at k=1 and +22-25% at k = 0, 2, but the coarse solve
  doubles with the processes (23-43% of the solve at 1024). The switch (`RedistributeCoarseLevels`, the library's
  default) keeps the slope: its gathers in two hops are cheap (0.63 ms per visit at 4096), but rank 0's work on the
  gathered level grows, ~7 rows per process (at 1024 0.15-0.52 s of the solve, doubling: ~0.6-2 s at 4096 if it holds).
  Stage 2 (`RedistributeCoarseLevelsOnFirstNode`, program `-redistribute-coarse-levels-on-first-node 1` with
  `-redistribute-coarse-levels 1`; off by default): that level first onto the first processes of rank 0's node, one per
  node, each receiving a node's share (the same two hops), coarsened there in distributed passes down to the gather
  onto rank 0; the iterations -1 to +2 against the switch alone in the local tests. Extrapolated, not measured, for the switch alone:
  +0.35 s in the solve at 2048 (k = 0, 1; k=2 +0.6 s), +1.05 s at 4096 (k=2 +1.9 s); to measure, stage 2 against the
  switch alone at 256-1024 and at 2048 and 4096 (below): the coarse part of the solve and the iterations. Stage 2 leaves
  the setup's growth (x2.8-4.9 from 128 to 1024): mostly levels 0 and 1, the factorization 3-23%.
- **The cluster's open questions** (from the rounds of 2026-12-31 and 2027-01-01, "Distributed memory (MPI)"):
  1. 2048 and 4096 processes: whether the coarse solve keeps doubling (with the switch, rank 0's levels). Every run
     of the round of 2027-01-01 there was killed at 20 min in rank 0's partition by GMSH.
     The partitions first, out of the measured jobs: in a job of one node with the walltime
     they need (`OpenPart()` writes GMSH's split files with ghost cells into `<mesh>_<P>parts/` of the cache: the env's
     `gmsh` executable or its Python API with the options of `GMSHMesh.h` would make them without P processes), or at
     least `TIMEOUT` above the partition's time (the first run pays it, the next reads the cache). Before the round,
     locally: what the partition's time depends on. Job 4's probe took ~2 min for ~73k cells into 2048 parts, job 5's
     more than 5 min for ~154k cells into 4096, while 18.7M cells into 1024 took 19 min (job 3239859): a cost per part
     (METIS's k-way, the ghost cells, or writing P files on GPFS), to time with GMSH on a small mesh into 1024-4096 parts.
     Beyond 1024, n0 = 10: GMSH's METIS overflows above ~29M cells ("Distributed memory (MPI)", the round of
     2027-01-01).
  2. A second setup in the same processes (the connections open): what the default, R = 1000 and the switch cost then,
     and whether level 1's setup at 1024 (0.74 s on 1024 x 1 against 0.32 s on 128 x 8, the setup's gap to the hybrid)
     is connections or work. Needs a way to set up twice in one run (the program has none; the library's test client?).
  3. The k=0 failure on 2 MUMPS processes (`INFOG(1)` = -40 or signal 11, three rounds): locally first (k=0, a coarsest
     level of ~30k rows by `-coarse-level-min-rows-per-proc`, MUMPS on 2 processes). R = 1000 avoids it at 1024 (9-37
     processes), not the bug.
  4. UCX with the switch: its first gather costs ~nothing (4 ms at 1024, against 1142 ms over OFI's verbs), and it
     hung only in MUMPS's setup (three rounds), which the switch does not call (Eigen's factorization on rank 0). A
     probe over UCX with `-redistribute-coarse-levels 1`, then the switch's points over UCX against verbs.
  5. The V-cycle with the switch (more iterations with it).
  6. The library page's strong curves from one starting point: k=2 from 32 processes too (`run.pbs`'s
     `STRONG_NODES_FROM`, set on 2027-01-02), then `library/doc/performance.md`'s "from 64 processes" removed. Its cost
     in the job of one node (from job 3241927's k=2 n=60 on 64: 3 min 09 per run, 2 min 57 of them the assembly, 1.1 GB
     per process): ~6 min per run on 32, ~2.2 GB per process (k=1 n=102 took 3.0 GB there), ~12 min for the two runs.
  7. The elasticity figure's gaps (`library/doc/performance.md`, job 3240744), set in `run.pbs`'s `step_aster_scale` on
     2027-01-02: (a) HPDDM at k = 2 on 256 processes (22.2M), cut by its run's limit mostly by Code_Aster's mesh (37
     min on 256 processes, against ~2 min for 10.3M on 128 and 512: not understood): the limit of the k = 2 runs on the
     finest mesh 2400 -> 5400 s; (b) a strong scaling at k = 2, 2.8M on 32 to 512 processes (HPDDM 181 s on 32, the
     mesh 7-145 s): ~10 min in all, 64 and 128 in the job of one node; `plot_curves.py`'s strong panel keeps k = 1 only
     (its `refines`, its title): to extend when the points are back; (c) the weak scaling's 4th point, 82M on 2048
     processes (40k DoFs per process, as 10.3M on 256): a job of 16 nodes, `STEPS="machine aster_scale" PMIN=2048`, its
     run's limit 7200 s (the mesh took 72 min on 1024 in job 3240744), ~2 h. 82M on 1024 (80k per process, killed at
     the job's memory limit) left out: 72 min of mesh for nothing; it needs 8 GB per process (64 processes per node on
     16 nodes), not in this round. The job of 8 nodes: up to ~1 h more for (a) and (b), ~1 h 15 less without 82M on
     1024.
  8. Code_Aster: 82M needs more than 4 GB per process (`MEM=750gb`, the `par` nodes' 768 GB, or 64 processes per node)
     and 72 min of mesh; its 10.3M mesh on 256 processes took 35 min (2 min on 128, 512, 1024): another count or last.
- **The halo exchange of the distributed products behind `Diag * x`** — not measured, small effort, bit-identical (the
  same sums). `DistributedMatrix::Multiply()` exchanges the ghost values and waits (`UpdateGhosts()`, `MPI_Waitall`),
  then computes `Diag * x`, then `Offd * ghosts`. Posting the receives and sends, computing `Diag * x`, then waiting and
  adding `Offd * ghosts` hides the exchange behind the larger part of the product (PETSc's MPIAIJ product does so,
  from memory); the Chebyshev smoothers (products) too. Expected: little on one node (MPI through shared memory, the
  solve bound by the bandwidth: "Distributed memory (MPI)"), more across nodes; less than hoped if MPI makes no
  progress outside its calls (MPICH by default) while the OpenMP threads compute.
- **The downwind renumbering, what remains** (done on the levels in single precision on one process, 2026-11-30 and
  2026-12-05: "Done", `PermuteInDownwindOrder`; solve x0.68-0.85 on HArDCore3D's 32^3 convection-dominated systems):
  the levels in double (their operator in double is the setup's, read after their order: a copy) and on several
  processes; then `SweepOrder` goes away.

### The solve's kernels

- **Faster transfers by the prolongations of the passes at degree 0** — estimated, medium effort. Since 2026-10-22 the
  levels with blocks keep the prolongations of their passes (see "Transfers by the prolongations of the passes" in
  Done); at degree 0 their sparse products are slower than P's (+27..+68%), because the factors have many rows of one
  non-zero (the injections of the kept faces) and the restriction runs over all the coarse faces of each pass (327k
  rows against 57k for R at k=0 n=32). A kernel per pass: the kept faces as an index array (a gather for the
  prolongation, a sum for the restriction), the removed rows in CSR, and the passes applied in one parallel region,
  could make them win there too: the setup -3..-14% of the product, and 22% fewer non-zeros read.
- **The parallel smoothers, what remains** (the block Chebyshev, the library's default for a symmetric matrix, and the
  hybrid Gauss-Seidel for a non-symmetric one: "Done"):
  - fhhos4's tetrahedral meshes (GMSH numbering, little locality): the hybrid smoother loses 5-6 iterations at
    k = 0 (28 -> 33-34) and gains nothing there. A multicolour Gauss-Seidel, or a renumbering of the chunks
    (see "Renumbering the fine unknowns", "Tried, not kept" in "Done"), might do better; gain unknown.
  - Disk++'s meshes (2026-10-13, see Done, "Speedups in the client codes, recomputed"): 25-67% external non-zeros on
    the two finest levels, so the deterministic hybrid sweeps fall back to the sequential ones there and the k >= 1
    solve on 8 threads is no faster than on 1 (2x slower than the racy smoother of 2026-10-10). Estimated, medium
    effort: in the library, chunks that follow the cells (e.g. the faces renumbered by their first cell in A_TF, the
    cells of the clients being numbered with some locality), or a partition of the face graph; a renumbering changes
    the sweeps, hence the iterations (the library's default may change; the program's path, `bgs`, is not concerned).
  - In the downwind order, the transport crosses one chunk boundary per sweep (Jacobi between the chunks): 5
    iterations instead of 4 at k=1 on 2-4 threads (HArDCore3D's convection-dominated case, 32^3; the racy version
    sometimes read updated upstream values). Recovering it would need the threads to follow the flow from one chunk
    to the next (a wavefront: less parallelism); not tried.
- **Shorter dependency chains in the sweeps** — estimated, small effort. In `BlockRowRhs` (forward block sweeps,
  row by row) the sum of a row is one chain of ~40 dependent subtractions at k=2 (3-4 cycles each): 2 to 4 partial
  sums would bring the forward sweep (~11 ms on the fine level, k=2 n=16) closer to the SpMV (~7-8 ms).
- **Residual from the block sweep without the extra pass (symmetric matrices)** — estimated from the measurements
  of the patch ("Residual of the block pre-smoother from the sweep", "Tried, not kept" in "Done"), medium effort, on
  top of it. The pass `P x_new` after the sweep costs about one product by A (CSR: ~2 ms per smoothing at Cube-tet
  n=10 k=2 on 1 thread; the two of an iteration, pre and post, ~4 of its ~13 ms). For a symmetric A,
  `U_I x_new = sum_{J>I} A_JI^T x_J`: scattered from the lower blocks of each later block row J right after the solve
  of x_J, while the sweep has them in cache: no pass at all, up to ~-30% of the solve on 1 thread, less the scatter's
  flops in the sequential sweep. Needs the smoother to know the matrix symmetric (the non-symmetric ones use it too:
  `-uamg-nonsym`, the library's `SetupNonSym()`); the Galerkin operators are symmetric to rounding only, which is
  enough for a residual.
- **The block size dispatched once per sweep in `BlockGaussSeidel`** — estimated, small effort. The sweeps dispatch it
  at each block row (`ProcessBlockRow()` -> `DispatchBlockSize()` -> `BlockRowRhs()`); in the residual pass of the
  patch of "Residual of the block pre-smoother from the sweep" ("Tried, not kept" in "Done"), dispatching it once per
  pass took the double block CSR pass from 2.3-2.5 to 1.3 ms (1 thread). The same in the sweeps may help the block
  CSR sweeps (a sweep from x = 0, which skips the upper blocks, 2.2-2.8 ms against 1.8-2.0 ms for a full one in double
  block CSR).
- **FCG's own A d in parallel** — estimated from the attribution of the patch of "Residual of the block
  pre-smoother from the sweep" ("Tried, not kept" in "Done"), small effort; not the priority (2026-11-03).
  When the multigrid doesn't return A x (its fine post-smoother is a Gauss-Seidel that doesn't deduce it: `bgs` and
  the parallel hybrid sweeps; Chebyshev does), FCG computes `A.selfadjointView<Eigen::Lower>() * d`
  (`FlexibleConjugateGradient.h`), sequential in Eigen. Taking A x from the cycle instead gave x0.96 (CSR), x0.93
  (double block CSR), x0.85 (mixed precision) on Cube-tet n=16 k=2, 8 threads; a parallel product (the full matrix,
  row-major, or a parallel symmetric one) should give most of it, for every such smoother. The full matrix is not
  bitwise symmetric (the Galerkin operators, above): its product changes FCG at rounding level (as the patch did).
- **The coarse levels in 2D** — measured, not explored: 31-45% of the solve at k=2 (the k=0 p-level has 1/3 of the
  fine rows, and the K-cycle visits it twice per iteration). Its SpMV scales 1.6x on 8 threads, its diagonal sweep not
  at all (0.15 -> 0.21 ms). Options (all changing the method, opt-in): a V-cycle below the first coarse level, or
  Minus2-like intermediate p-levels, which don't exist at k=2.
- **32-bit indices for the levels in a 64-bit build** (`ENABLE_64BIT_INDEX`) — measured as an upper bound
  (2026-11-18), large effort, bit-identical. A 64-bit build stores every level in `int64_t`; the hierarchy could use
  `int` (the client's matrices and the condensed one keep `fhhos4::SparseIndex`). Upper bound: the whole program in
  `int` against in `int64_t` (`build-mpi` / `build-mpi-bigindex` at `0e13e5e9`, 1 process x 8 threads, `fcguamg
  -uamg-mixed -smoothers bcheb4,bcheb4 -cycle K,2,2`, alternated, best of 2, plugged in; `build/index_ab/`): the same
  iterations; solve Cube-tet k=0 n=32 0.403 -> 0.372 s (x0.92), k=1 n=16 0.205 -> 0.184 s (x0.90), k=2 n=16 0.638 ->
  0.599 s (x0.94), Square-tri k=1 n=256 0.506 -> 0.458 s (x0.91; the other `int` run 0.505); setup x0.76-0.96, mostly
  the setup's own arrays (`BigNumber`), which this change would not touch. The real gain is smaller: FCG's product in
  double keeps its 64-bit indices. A level needs 64-bit offsets only above 2^31 non-zeros (Eigen's CSR: one index type
  for the offsets and the columns), i.e. on one process ~150M tetrahedra at k=0, 17M at k=1, 4.6M at k=2, 1.5M at k=3
  (~470 non-zeros per cell at k=2): only the fine level, and only in scalar CSR (block CSR counts blocks). The smaller
  index types on the coarse levels of a 32-bit build: not worth it (block CSR leaves 0.11 of the 4.13 bytes per
  non-zero to the index at k=2; 16 bits fit only levels of < 32768 rows, which stay in the 16 MB L3).
- **Matrix-free prolongation** (P not stored, applied from its factors) — estimated, medium effort, small gain.
  Structure of P_F (`-prolong 6`, `BuildProlongation`): P = E_K Q_F + E_R J Y, with Y = E_R Π Θ + E_K Q_F. E_K and
  E_R select the rows of the kept faces (41-43% of the fine faces; Q_F injects the coarse face: 1 non-zero per row)
  and of the removed faces (interior to an aggregate). Θ = -A_TcTc^-1 A_TcFc is the reconstruction in the coarse
  cells, and Π copies the constant mode of the coarse cell to the first coefficient of the removed face (only row 0
  of Θ is used). J = I - (2/3) D^-1 S is block Jacobi, used on the removed rows only. The product J Y fills in: a
  removed row of P has 11 non-zeros at k=0 and 62 at k=2, against 7 and 40 in the same row of S. Applying P e from
  the factors: Y (row 0 of Θ per coarse cell, injection on the kept faces), then `Y - (2/3) D^-1 (S Y)` on the
  removed rows. That reads ~25-35% fewer bytes than P (S's removed rows + the D^-1 blocks: 7 MB at k=2), but gathers
  in the fine vector Y, with the poor locality of the fine numbering, whereas `P * e` gathers in the coarse vector,
  which stays in cache. Estimate: prolongation -20-30% at k=2, perhaps more at k=0, where `P * e` (3.0 ms, 10 GB/s)
  is slowed by its many 1-non-zero rows. That is 2-4% of the solve. Applying P^T matrix-free is worse: a full product
  by S, plus scatters into the coarse vector (slower: "Restriction without R", "Tried, not kept" in "Done"). So
  restriction would keep `R * r`, and R is as
  large as P. Drawbacks: one implementation per prolongation option; the coarse mesh data (aggregates, Θ, D^-1) must
  survive the setup in compact arrays; the setup still builds P for the Galerkin product P^T S P (the peak memory
  doesn't drop). Rounding-level differences (the factors are applied in another order, and the coefficients <= 1e-15
  of P are no longer dropped): check the iteration counts. A cheaper first step, with the same gain on the 1-non-zero
  rows: store the kept faces of P as an index array (coarse face of each kept face: a copy, bit-identical) and only
  the removed rows in CSR.

### The setup

- **Fewer Lanczos iterations for lambdaMax** — estimated, small effort, changes the Chebyshev coefficients (a decision:
  the iteration counts may move). 10 iterations, 143 / 67 ms of the setup (1 / 8 threads) at k=2 in 3D, 0.30 / 0.13 s
  in 2D (10-14%). The inverse diagonal blocks would make each iteration cheaper anyway.
- **The extraction of the blocks from a monolithic matrix** (`ExtractBlocksSym()`, after the interface redesign:
  "The inputs of the library read in place" in Done): 0.17-0.32 s on 8 threads for 28-40M non-zeros, only 1.8-2.5x
  faster than on 1 thread. It reads the rows of the cells twice (`A_TT`, then `A_TF`: one `BuildByRows` per block), and
  `BuildByRows` writes each block twice (its chunks, then their concatenation); the map of the DoFs is filled
  sequentially. Expected: one pass on the rows of the cells for both blocks, written once (counts, then the
  values), about 2x. Bit-identical. Worth it for the frameworks that assemble a monolithic matrix (NGSolve, PETSc's
  AIJ).
- `Level::ComputeGalerkinOperator()` computes `R * A * P` with Eigen's sequential products: used by the multigrids
  with the Galerkin operator that don't set their coarse operators themselves (e.g. the geometric multigrid with
  `-g 1`). `SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(R, A), P)` gives the same matrix, bit for bit.
  Not measured yet: profile those setups first.

### The program

- **The assembly on Cartesian meshes** (the program only; Current profile, "The assembly", 2026-12-14) — estimated.
  The source term's quadrature is done (Done, 2026-12-18); what remains: (1) The local matrices (`A`, `P`, the
  factorization of the cell block) computed once per diffusion tensor (`K.Id`) on a reference cell, its faces in a
  geometric order, then copied with their face blocks permuted per cell: a cell's local face order is the mesher's
  creation order (`Element::AddFace()`, the boundary faces first). Only where all the cells are equal (inhouse
  `cart`); not GMSH's Cartesian meshes (face orientations), nor polygonal or agglomerated cells. They are most of
  the assembly since 2026-12-18 (3D k=2: most of its 6.4 s). (2) The L2 error after the solve (20 points per
  direction; as costly as the assembly before 2026-12-18 at k=1), bit-identical: per cell, f evaluated once per
  quadrature point, the basis functions tabulated once on the reference points (`ReferenceCartesianShape`, keyed by
  basis id like its mass matrices), each integral summed in the same order.

### Elasticity and the other solvers

- **Nearly incompressible elasticity and plasticity** (Code_Aster's Cook's membrane, "Cook's membrane against HPDDM"):
  fhhos4's iterations x5.8 from ν = 0.3 to 0.4999 and x6-x8 with the plastic zones (2190 per solve at the end). The
  rigid body modes miss the near null space (the locally divergence-free fields); the usual remedy in AMG: smoothers
  on patches (all the faces around a cell or a vertex solved together). To study before a cluster round on it.
- **Why HPDDM fails on Code_Aster's plate at 2.5M** (32-256 processes; "Code_Aster") when it converged at 321k on 4
  processes: more modes, or the same size on more processes, to tell the size from the subdomains' shape; a round on it
  would cost little only with a cap on its iterations (`-ksp_max_it`), its failures having taken 1 h 44 of the round of
  2026-12-29.
