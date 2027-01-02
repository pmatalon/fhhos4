# Performance

Performance is key for this project. This file records what has been measured, how to measure and validate a change,
and the next optimization ideas with their expected gains, so that each optimization starts from data.
Update it after measuring or optimizing something.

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

## Done

- **U-AMG setup** (commit `fe213081`, 2026-10-02): coarse `A_F_F` and chained `Q_F` only computed when the options
  use them; `BlockJacobi::IterationMatrix()` built in parallel, and only for the rows of the removed faces in the
  prolongations 4 and 6; all the sparse products of the setup computed in parallel (`src/Utils/SparseMatrixOps.h`).
  Bit-identical. Setup time, before -> after:

  | Case | Sequential | Parallel (16 threads) |
  |---|---|---|
  | Cube-tet k=0 n=32, P_F | 6.41 -> 3.82 s | 5.66 -> 2.06 s |
  | Cube-tet k=0 n=32, Q_F^smooth / P_F^(0) / Q_F | 6.12 / 4.67 / 4.35 -> 3.53 / 3.47 / 3.30 s | 5.74 / 3.97 / 3.78 -> 1.97 / 2.04 / 1.89 s |
  | Cube-cart-aniso100 n=64 | 8.13 -> 4.78 s | 7.25 -> 2.92 s |
  | Cube-tet k=2 n=16 | 17.79 -> 9.07 s | 17.03 -> 3.91 s |

- **Smoothers** (2026-10-03): the default smoothers of U-AMG (`bgs`/`rbgs`), and of the other multigrids. Bit-identical
  (`solutions.sh`: all cases `OK`). The positions of the diagonal blocks in the rows are computed once
  (`DiagonalBlockPositions`); the matrix must be compressed, with its rows sorted by column index (checked; Eigen's
  matrices always are: `setFromTriplets`, `BuildByRows`).
  - `GaussSeidel` (block size 1, i.e. k=0): each sweep reads the rows once instead of twice (Eigen's `b - U*x` then
    triangular solve), the diagonal positions are computed in the setup, the residual/`Ax` loops are parallel (rows
    independent, like Eigen's product). Fine-level kernels (micro-benchmark, k=0 n=32): forward sweep from 0 +
    residual 6.2 -> 4.7 ms, backward sweep + `Ax` 9.5 -> 6.3 ms.
  - `BlockGaussSeidel` (k>=1): the sum of each row in a register (it was accumulated in an Eigen vector: a
    store/load chain per coefficient), no integer division per coefficient (`j / blockSize`: the diagonal block is
    located in the setup), in backward sweeps the rows of a block row processed together (independent chains, and
    their memory accesses start together; in forward sweeps, row by row is faster: one sequential stream), and the
    products by the zero initial guess skipped (when `xEquals0`, see the exactness facts). Fine level, k=2 n=16:
    micro-benchmark, forward sweep 28 -> 11 ms, backward sweep 37 -> 18 ms; in the solve (35 iterations, sequential),
    pre-smoother (forward sweep from 0 + residual) 1.49 -> 0.75 s, post-smoother (backward sweep + `Ax`) 1.49 -> 0.80 s.
    The hybrid smoother (`hbgs,hrbgs`, k=2 n=16, 16 threads): solve 3.2-3.6 -> 2.6 s.
  - `BlockSOR` (`bsor` etc. with omega != 1, and the standalone solvers `bgs`/`rbgs`): the same sums in registers,
    without division.

  Solve time (best of 2), before -> after (setup unchanged):

  | Case | Sequential | Parallel (16 threads) |
  |---|---|---|
  | Cube-tet k=0 n=32, P_F | 0.95 -> 0.81 s | 0.95 -> 0.81 s |
  | Cube-tet k=0 n=32, Q_F^smooth / P_F^(0) / Q_F | 0.94 / 1.04 / 1.04 -> 0.76 / 0.85 / 0.88 s | 1.00 / 1.01 / 1.08 -> 0.89 / 0.89 / 0.90 s |
  | Cube-cart-aniso100 n=64 | 0.59 -> 0.47 s | 0.61 -> 0.52 s |
  | Cube-tet k=2 n=16 | 6.24 -> 3.71 s | 6.95 -> 3.56 s |

  Tried, no gain: a hand-written solve of the small diagonal blocks (bit-identical to Eigen's LU solve): same time,
  the block solve is latency-bound (chain of divisions), not overhead-bound; software prefetch of the next block row
  in the backward sweep: up to -10% on the row-by-row version, still slower than processing the rows together; glibc's
  malloc thresholds (`MALLOC_MMAP_THRESHOLD_`, the cycle allocates its vectors): no effect; in the scalar sweeps,
  multiplying by the precomputed inverse of the diagonal instead of dividing by it (allowed, not bit-identical):
  0.92x-1.12x, noise (micro-benchmark, k=0 n=32, levels 0 and 1).

- **Hybrid meshes of U-AMG** (2026-10-04): bit-identical (temporary checks against the old computations on the runs
  of `amg_papers.sh`, plus k=1 and k=2 in 2D and 3D and `-prolong 5|6`: 13.9M couplings and 258 `Theta()`, no
  mismatch; `fingerprint.sh` identical; `ctest` 85/85).
  - The auxiliary coarse mesh of each pass, and the coarse mesh of the non-chained prolongations (`-prolong` != 2), only
    build the faces of their elements (`HybridAlgebraicMesh::BuildElementFaces()`): the prolongations only use those
    (`Theta()`) or the matrices (`-prolong 7`). No faces' elements, column-major copy of `A_T_F`, neighbours and
    couplings.
  - The couplings of `Build()` come from the traces of the blocks `A_T_F(element, face)`, summed once per element and
    face during the pass over the rows of `A_T_F`, in the order of `DenseMatrix::trace()`. They were computed from two
    dense blocks extracted with `block()` (heap allocations, scan of the rows) per neighbour and direction.

  Timers around the two steps (all passes and levels) and setup (`timing.sh`, best of 2), before -> after:

  | Case | `mesh.Build()`, seq. / 16 threads | Aux. coarse mesh, seq. / 16 threads | Setup, seq. / 16 threads |
  |---|---|---|---|
  | Cube-tet k=0 n=32, P_F | 0.59 -> 0.43 / 0.14 -> 0.14 s | 0.25 -> 0.05 / 0.11 -> 0.06 s | 4.29 -> 3.38 / 1.96 -> 1.74 s |
  | Cube-cart-aniso100 n=64 | 0.50 -> 0.46 / 0.20 -> 0.21 s | 0.30 -> 0.09 / 0.16 -> 0.11 s | 4.67 -> 4.32 / 2.73 -> 2.63 s |
  | Cube-tet k=2 n=16 | 0.33 -> 0.20 / 0.15 -> 0.12 s | 0.15 -> 0.03 / 0.11 -> 0.01 s | 8.20 -> 7.84 / 3.23 -> 3.16 s |

  Over the 4 coarsening prolongations at k=0, sequential: `mesh.Build()` 0.55 -> 0.45 s, auxiliary mesh 0.23 ->
  0.05 s, i.e. setup -0.2 to -0.36 s (-6 to -10%); on 16 threads, -0.01 to -0.09 s. The sequential setup before
  with P_F (4.29 s) is a slow outlier (its solve, unchanged, too: 0.89 vs 0.74 s): the timers give -0.36 s. The
  couplings were a smaller part of `Build()` than the profile suggested (0.39 s for its whole neighbours loop): the
  rest of that loop (vectors growing per element, sort, a mutex per element, scattered accesses to the neighbours)
  remains, see idea 2.

- **Local Galerkin products in U-AMG** (2026-10-04): not bit-identical (sums in another order), iteration counts
  unchanged. `src/Solver/Multigrid/UncondensedAMG/LocalMatrices.h`. A_TT is block-diagonal, so the condensed operator
  is a sum of local matrices on the faces of the cells, `S = sum_T S_T`, and P_F sends the faces of a cell only to the
  coarse faces of its aggregate (kept faces: injection; removed faces: smoothed reconstruction in the aggregate). So
  `P^T S P = sum_T P_T^T S_T P_T` (P_T: the rows of P on the faces of T), a sum of dense local matrices S_K on the
  aggregates. The coarsening passes go on with them, from one pass and one level to the next (`LocalOperator`, shared
  by the levels): the operator of a level is only assembled at its end, for the smoothers and the coarse solver. The
  block Jacobi of P_F uses the rows of the removed faces assembled from the local matrices, and only factorizes their
  diagonal blocks (`BlockJacobi::SetupForIterationMatrix()`, also used with the global products: bit-identical there).
  - The fine operator is decomposed once: `S_T(f,g) = S(f,g) / c`, where c is the number of cells containing both f
    and g. Exact for c <= 2: the reassembled S is bit-identical to `FullFromLower(S)` (Cube-tet k=0 and 2, Cube-cart,
    Square-tri k=3, polygonal meshes). Off the diagonal, c = 1 on the simplicial and Cartesian meshes; on the
    polygonal meshes built with `-polymesh-fcs n`, ~2400 pairs of faces are shared by 2 cells at n=64: no fallback
    needed. On the coarse levels, two coarse faces share at most one aggregate (one coarse face per pair of
    neighbouring aggregates), but the local products don't rely on it.
  - Used with `-face-prolong 1|2` (interface collapsing) and `-coarsening-prolong 3|4|5|6`; the other options keep the
    global products (with `-face-prolong 3`, the faces are aggregated independently of the cells: P leaves the
    aggregate).
  - The coarse operators are now exactly symmetric (the global products were not, at the rounding level).
  - Checks: on every pass of Cube-tet k=0 n=32 and k=2 n=16 and of 20 other configurations (Cube-cart, anisotropic,
    Complex-tet, Heterog, Square-cart, biharmonic, k=1-3, `stri`, `-coarsening-prolong 3|4|5`, `-cs dpa|mn`,
    `-face-prolong 2`, `-fcs i`, `-prolong 5`), the local product had the structure of the global one, and
    `|diff| / sqrt(|d_i d_j|) <= 1.2e-15`; per coefficient, relative differences up to 4e-9 on cancelled coefficients,
    as large as the global product's own asymmetry. Whole setup (`uamg_harness`): the operator and the prolongation of
    every level have the same structure as before (same aggregates), `|diff| / sqrt(|d_i d_j|) <= 8e-15`. `ctest`
    92/92; `amg_papers.sh`: identical iteration tables (even the 3-digit residuals); `solutions.sh`: `DIFF`,
    `RESIDUALS-DIFF` in 2 cases, and one `ITERATIONS-DIFF`: the hybrid smoother in parallel, which gives 37 or 38
    iterations from one run to the next, before too. Identical iteration counts also with `-fcs i`, `-cs mn`,
    `-face-prolong 2`, `-prolong 5|6`, `-hp-cs p_h|h_p`, Cube-cart k=1, Square-tri k=1, `stri` k=3, Heterog k=1,
    `poly` (`-polymesh-fcs c|n`) and the in-house `quad` mesh (`-face-prolong 3`, which keeps the global products, runs
    for more than 10 minutes on Cube-tet k=0 n=16, before as after: not compared).
  - Memory: the local matrices of a pass take about as much as S (k=2 n=16: 105 MB for the cells of the first pass).
    Two buffers, reused from one pass to the next (see the first access to fresh memory, in Machine), freed at the end
    of the setup.

  The replaced operations took (all passes, sequential / 16 threads) 4.8 / 1.55 s at k=2 n=16 (`Pt*S` 1.99 / 0.42 s,
  `(Pt*S)*P` 1.52 / 0.33 s, `FullFromLower(S)` 1.27 / 0.75 s, transposes 0.03 / 0.04 s) and 0.89 / 0.35 s at k=0 n=32.
  Their replacements take 0.56 / 0.23 s at k=2 (products 0.29 / 0.12 s, decomposition of the fine operator 0.12 /
  0.04 s, rows of the removed faces 0.07 / 0.03 s, assembly of the operators of the levels 0.06 / 0.03 s, block
  Jacobi factorizations 0.02 / 0.01 s) and 0.59 / 0.20 s at k=0 (products 0.28 s, rows of the removed faces 0.15 s,
  decomposition 0.11 s, assembly 0.04 s sequential).

  Setup (`timing.sh`, best of 2), before -> after; the solve is unchanged:

  | Case | Sequential | Parallel (16 threads) |
  |---|---|---|
  | Cube-tet k=0 n=32, P_F | 3.49 -> 3.20 s | 1.96 -> 1.71 s |
  | Cube-tet k=0 n=32, Q_F^smooth / P_F^(0) / Q_F | 3.31 / 3.19 / 3.05 -> 2.95 / 2.82 / 2.62 s | 1.91 / 1.87 / 1.76 -> 1.64 / 1.62 / 1.50 s |
  | Cube-cart-aniso100 n=64 | 4.45 -> 4.20 s | 2.63 -> 2.49 s |
  | Cube-tet k=2 n=16 | 8.07 -> 3.68 s | 3.39 -> 1.78 s |

  Cube-tet k=0 n=48 (16 threads, 2 runs each): setup 7.1-7.7 -> 6.2 s, solve unchanged (3.0 s), peak memory of the
  whole run 4.32 -> 4.04 GB. At k=0, `P^T S P` was ~18% of the setup on 16 threads (~45% at k=2): the hybrid meshes
  are now the largest part (idea 2).

  How it was developed: a prototype computing both products in each pass (`uamg_harness`), then the decomposition
  of the fine operator only, and the assembly only at the end of a level. A first prototype was 2.4x faster than the
  global products at k=2 but slower at k=0: a heap allocation per cell (1x1 to 6x6 blocks at k=0), a sort per row in
  the assembly, and the first access to ~400 MB of fresh memory per pass (page faults); reused buffers, rows written
  in place (their lengths counted first) and plain loops instead of Eigen's dynamic-size products fixed it.

- **U-AMG at k >= 1: p-levels, then h, by default** (2026-10-05): `-hp-cs p_h` instead of `h` when k >= 1
  (`ProgramArgumentsDefaults.cpp`). A change of the method, decided by the user: the h-coarsening of the degree-k
  blocks transfers their higher modes by plain aggregation (identity blocks of Q_T, Q_F; trace of the constant
  only), whereas p_h only h-coarsens at k=0, where the operators of the paper apply. The published U-AMG runs are
  at k=0: `amg_papers.sh` gives identical iteration tables, except the commented-out k=3 biharmonic runs (outer
  iterations 27 -> 27 and 35 -> 31, solve 6.6 -> 2.9 s and 3.6 -> 1.4 s with `-opt2 0` and `2`).
  32 cases (`fcguamg`, 16 threads, one run each, logs in `build/bench_hp/`), setup + solve:
  - Cartesian, triangular, polygonal, heterogeneous (2D/3D, k=1..3): 1.5-4x fewer iterations, 1.2-4x faster.
  - Tetrahedral (Cube-tet, Complex-tet, Cube-tet-aniso20): same iterations (the k=0 U-AMG sets them), 1.2-3x
    faster: operator complexity 1.5-1.7 -> 1.04-1.2. Cube-tet k=2 n=16: setup 1.8 -> 0.3 s, solve 3.4 -> 2.1 s.
  - Anisotropic Cartesian (aniso100, 2D/3D): 0-5 more iterations, as fast or faster (cheaper cycle).
  - Peak memory -10 to -25% (Cube-tet k=1 n=32: 4.27 -> 3.28 GB). Same growth of the iterations with n.

  The high-order reference case of `timing.sh` keeps `-hp-cs h`, so that its series stays comparable: the k=2
  measurements of this file (profile, ideas) concern that path, no longer the default.

- **Library `fhhos4`** (2026-10-07, `README_library.md`): no change of the results of the program (`amg_papers.sh`:
  identical iteration tables, 30 runs; `ctest`). Changes of its paths: `Utils::FatalError()` throws instead of
  `exit()` (no effect when nothing is thrown: not measured); the block `A_F_F` is optional and no longer extracted on the
  p-levels when the options don't use it (default: the algorithm only uses `A_T_T` and `A_T_F`), which a client then
  doesn't need to assemble. In HArDCore3D (`hho-diffusion -c 1 2`, sequential, tolerance 1e-12, solve wall time
  including the client's assembly of `A_TT` and `A_TF`): 32^3 k=1 2.5 s (FCG + K-cycle, 19 iterations) vs 4.6 s for its
  Jacobi-BiCGSTAB (260 iterations), k=2 8.3 vs 17.3 s, 48^3 k=1 9.5 vs 25.5 s; BiCGSTAB + V-cycle 4.0 / 13.3 / 18.4 s.
  Beware of HArDCore3D's test case 1 (`sin(pi x) sin(pi y) sin(pi z)`, constant diffusion): the first eigenfunction of
  the Laplacian, so a Krylov method converges in a few iterations, whatever the preconditioner.

- **Library: hybrid Gauss-Seidel by default on several threads** (2026-10-08, idea 6). The smoothers of
  `fhhos4::Solver` default to empty: `Setup()` then chooses `hbgs`/`hrbgs` (Gauss-Seidel in the rows of each thread,
  Jacobi between the threads) when `Krylov` is `fcg` and several threads run, `bgs`/`rbgs` otherwise. The program is
  unchanged (`-smoothers bgs,rbgs`: the papers), and so are its library runs (`-s libuamg`, which pass the program's
  smoothers). Done in two steps: at k >= 1 first, with the existing hybrid smoother; then at k = 0 too, once
  `hbgs`/`hrbgs` with blocks of size 1 ran the scalar kernels of `GaussSeidel` (its hybrid mode, `HybridSweep()`:
  the sequential kernels on the chunk of each thread; the residual computed apart, since the fused residual of the
  sequential sweeps doesn't hold between chunks; from x = 0, the products by the values not computed yet are skipped,
  as in the sequential sweeps; parallel above 20000 non-zeros). Before, they ran `BlockGaussSeidel`'s code with 1x1
  blocks. The default sequential sweeps are unchanged (identical residual tables, `-threads 1`).

  Solve wall time, `bgs,rbgs` -> `hbgs,hrbgs`, FCG + K-cycle (setup unchanged, 1-2 runs each). HArDCore3D:
  `hho-diffusion -c 1 2 --solver_type fhhos4`, tolerance 1e-12, through a temporary override of the smoothers in the
  library; fhhos4: `-s fcguamg`, tolerance 1e-8. First step (block code at k = 0, i.e. on the k=0 levels too):

  | Case | 1 thread (`bgs`) | 8 threads | 16 threads |
  |---|---|---|---|
  | HArDCore3D 32^3 k=1 (19 its) | 1.08-1.10 s | 1.06-1.17 -> 0.72-0.74 s | 1.33-1.43 -> 0.97-1.22 s (20 its) |
  | HArDCore3D 32^3 k=2 (26 its) | 4.61 s | 4.00-4.11 -> 2.44-2.75 s | 4.78-4.82 -> 2.95-3.66 s |
  | HArDCore3D 48^3 k=1 (20 its) | 4.94 s | 4.19-4.59 -> 2.58 s | 4.17-4.22 -> 2.83-2.90 s |
  | HArDCore3D voro-16 k=1 (16 its) | 0.73 s | 0.71-0.72 -> 0.48-0.49 s | |
  | HArDCore3D voro-16 k=2 (20 -> 21 its) | 2.89 s | 2.71-2.76 -> 1.81-1.82 s | |
  | fhhos4 Cube-tet k=1 n=16 (33 -> 38 its) | | 0.59-0.60 -> 0.46-0.47 s | 1.00-1.31 -> 0.65-0.70 s (37-39 its) |
  | fhhos4 Cube-tet k=2 n=16 (33 -> 37-38 its) | | 1.77-1.85 -> 1.20-1.23 s | 2.01-2.10 -> 2.39-2.53 s (39 its) |

  On 2 threads, HArDCore3D 32^3 k=2: 3.86 -> 3.15 s (26 its). The tetrahedral meshes of GMSH lose more iterations
  (their face numbering has little locality: more couplings between the chunks of the threads). L2 errors of
  HArDCore3D identical to the references (`bench_lib/quick_check.sh`, and its 4 runs on 8 threads). Not chosen:
  - k = 0: the hybrid smoother runs the block code with 1x1 blocks, slower than the scalar `GaussSeidel`. HArDCore3D
    48^3 k=0, 8 threads: 0.77 -> 0.86-0.94 s (32 -> 33 its); fhhos4 Cube-tet k=0 n=32: 16 threads 0.85-1.04 ->
    0.97-1.30 s (28 -> 31 its), 1 thread 0.75 -> 1.64 s.
  - 1 thread: the same sweeps in slower code (the products by the zero initial guess are not skipped, 1x1 blocks on
    the k=0 levels): HArDCore3D 32^3 k=1 1.08 -> 1.45 s, voro-16 k=1 0.73 -> 0.93 s, 48^3 k=1 4.94 -> 5.50 s.
  - BiCGSTAB + V-cycle: the hybrid smoother varies from one application to the next (timing of the threads), which
    BiCGSTAB doesn't expect. 8 threads, 32^3 k=1: 26 -> 37-38 its (2.37 -> 1.78-1.83 s); k=2: 31 -> 49 its (8.03 ->
    6.51 s). Faster, but not as a default.

  Tried, no gain: hybrid on the levels with blocks, scalar sequential `GaussSeidel` on the k=0 levels of the p-then-h
  hierarchy (8 threads: 32^3 k=1 0.68-0.70 s, k=2 2.28-2.33 s, 48^3 k=1 2.54-2.86 s, voro-16 k=1 0.53-0.57 s: within
  the noise of the plain hybrid smoother).

  Second step, with the scalar hybrid kernels at k = 0, 8 threads (the new default, see the next entry):

  | Case | `bgs,rbgs` | `hbgs,hrbgs` |
  |---|---|---|
  | HArDCore3D 32^3 k=0 | 0.20 s (29 its) | 0.155-0.170 s (30-31 its) |
  | HArDCore3D 48^3 k=0 | 0.75-0.78 s (32 its) | 0.63-0.64 s (33 its) (block code: 0.86-0.94 s) |
  | HArDCore3D voro-16 k=0 | 0.090-0.095 s (21 its) | 0.074-0.077 s (21 its) |
  | fhhos4 Cube-tet k=0 n=32 | 0.59 s (28 its) | 0.59-0.60 s (33-34 its) |
  | fhhos4 Cube-cart-aniso100 n=64 | 0.42-0.43 s (9 its) | 0.44-0.46 s (11 its) |
  | fhhos4 Square-tri k=0 n=512 (mesh from the cache) | 2.03 s (26 its) | 1.71-1.75 s (29 its) |
  | HArDCore3D 32^3 k=1 | 1.06-1.10 s (19 its) | 0.61-0.65 s (19 its) (block code on the k=0 levels: 0.72-0.74 s) |
  | HArDCore3D 32^3 k=2 | 4.00-4.11 s (26 its) | 2.29-2.35 s (26 its) (2.44-2.75 s) |
  | HArDCore3D 48^3 k=1 | 4.19-4.59 s (20 its) | 2.29-2.32 s (20 its) (2.58 s) |
  | HArDCore3D voro-16 k=1 / k=2 | 0.71 / 2.71-2.76 s (16 / 20 its) | 0.43-0.47 / 1.73 s (16 / 21 its) (0.48 / 1.81 s) |

  Hence the default at k = 0 too: faster on HArDCore3D's meshes and on the 2D triangles, as fast on fhhos4's
  tetrahedral and anisotropic meshes. Still not chosen on 1 thread (the hybrid sweeps then skip fewer products and
  don't give the residual). L2 errors of HArDCore3D identical to the references and to its BiCGSTAB (k = 0..2, 1 and 8
  threads).

  Then whatever the Krylov method (the user's request: one default): with BiCGSTAB, which expects the same
  preconditioner at each iteration, the hybrid smoother takes more iterations, but it is faster with every method
  (HArDCore3D, 8 threads, `bgs,rbgs` -> `hbgs,hrbgs`): BiCGSTAB + V-cycle, 48^3 k=0 1.13 s (29 its) -> 1.04-1.11 s
  (39-40 its), 32^3 k=1 2.55 s (26 its) -> 1.91 s (38 its); the multigrid alone (`Krylov = "none"`, K-cycle), 48^3
  k=0 3.34 s (119 its) -> 2.18-2.23 s (124 its), 32^3 k=1 1.86 s (31 its) -> 1.02 s (32 its).

- **The solver on one thread per physical core by default** (2026-10-08, the user's decision): the solvers run on at
  most one thread per physical core (no hyper-threading), the rest of the program (mesh, assembly, post-processing)
  on all the logical cores, the OpenMP default. In the program, the solver section of each program (creation, setup,
  solve) is a `Parallelism::SolverThreads` scope; in the library, `Threads = 0` does the same during each call.
  `Parallelism::WithoutHyperThreads()`: no cap if `OMP_NUM_THREADS` is set, nor with OpenMP's binding
  (`OMP_PROC_BIND`, `OMP_PLACES`: libgomp then pins the main thread to its place at startup, so its affinity no longer
  gives the cores of the process: checked), nor if the cores are unknown; an explicit `-threads N` applies to the
  solver too. `Parallelism::PhysicalCores()`: the number of distinct `thread_siblings_list` among the CPUs of the
  affinity mask (`/sys`, Linux; elsewhere 0, no cap), so it follows `taskset`, Slurm and MPI bindings (checked: 3 cores
  for `taskset -c 0-5`, 4 for `taskset -c 0,2,4,6`). No portable API gives the physical cores (hwloc would, as a
  dependency). Results unchanged (the default solvers don't depend on the number of threads; `ctest` 130/130).
  Measured under WSL2 on this machine (on bare-metal Linux, the hyper-threading penalty of memory-bound code is often
  smaller), 16 -> 8 threads:
  - Solver, `bgs` (the program's default smoother): HArDCore3D 32^3 k=2, setup 1.8-2.1 -> 0.48-0.77 s, solve 4.8 ->
    4.0-4.1 s; 32^3 k=1, setup 0.51-0.86 -> 0.41-0.45 s, solve 1.33-1.43 -> 1.06-1.17 s (slower than on 1 thread,
    1.08 s, on 16 threads); fhhos4 Cube-tet k=0 n=32, solve 0.85-1.04 -> 0.59 s; Cube-tet k=1 n=16, solve 1.00-1.31 ->
    0.59-0.60 s; k=2 n=16, 2.01-2.10 -> 1.77-1.85 s.
  - Solver, `hbgs` (the library's default): HArDCore3D 32^3 k=1, setup 0.57-0.61 -> 0.43-0.48 s, solve 0.91 -> 0.68 s
    (20 -> 19 its); 32^3 k=2, setup 0.62-0.77 -> 0.55-0.61 s, solve 3.18-3.41 -> 2.54-3.14 s; 48^3 k=0, solve 1.40-1.54
    -> 0.72-0.91 s (setup 1.5-2.0 s both); 48^3 k=1, setup 1.96-2.83 -> 1.63 s, solve 2.99-3.18 -> 2.55 s.
  - The assembly prefers all the logical cores where it is compute-bound, hence the split: Cube-cart-aniso100 n=64
    (the quadrature of the right-hand side, see Current profile), 8 -> 16 threads, 26.9-29.2 -> 21.8-24.1 s in one
    series, 21.8 -> 13.9 s in another (the machine's speed varies: CPU time per run +50% from one series to the next);
    Cube-tet k=2 n=16, 44.7 s on 8 threads, 38.2 s on 16, 36.4 s by default (solve 1.92 s on 8, 2.31 s on 16, 1.85 s by
    default).
  `OMP_WAIT_POLICY=passive` (idea 1) was re-measured with these runs: slower.

- **Library: row-major matrices read in place** (2026-10-09). `Setup()` copied every input matrix into fhhos4's format
  (row-major, `int` indices, compressed), and kept the copy of `A` (the levels point to it). The matrices already in
  this format are now read in place, and the solver keeps a reference to the caller's `A` (it must outlive the solver;
  a temporary `A` doesn't compile); the others (column-major, `long`, not compressed) are still converted. Results
  unchanged (`ctest` 131/131, HArDCore3D quick check: same L2 errors and iterations). The program's `-s fcglibuamg`
  (fhhos4's matrices), Cube-cart k=1 n=32, 3 runs each: setup 0.348-0.365 -> 0.267-0.284 s, peak memory 941-943 ->
  875-879 MB, as `-s fcguamg` (0.295 s, 872 MB). Unchanged for HArDCore3D, whose matrices are column-major.

- **Library in Disk++** (2026-10-09/10, measurement only; Disk++ patch uncommitted, backup and scripts in
  `build/bench_lib/diskpp/`). Disk++'s `poisson_solver` and `poisson_tutorial` (u = exp(x) sin(pi x) sin(pi y)
  [sin(pi z)], K = Id; the tutorial: sin^3), tolerance 1e-10 (set by the clients), against its default direct solver
  (sequential MUMPS 5.8.2 + OpenBLAS; its time on 16 BLAS threads varies 2x from run to run: best of 16 threads / 1
  thread kept). Solver wall time (the client's: input conversion + setup + solve), fhhos4 on 8 threads, residual
  replacement every 20 iterations: 3D, tetrahedra 143k DoFs k=1 0.91 vs 1.73 s, 286k k=2 2.7 vs 6.3 s (60 its), 387k
  k=0 3.0 vs 5.0 s; 1.16M k=1 10.1 s, MUMPS out of memory (> 7.5 GB); Cartesian 286k k=1 1.37 vs 7.85 s, 774k k=0 6.2
  vs 20.5 s (1.8 vs 4.9 GB), 571k k=2 3.7 s, MUMPS out of memory. 2D: 0.8-1.2x on triangles (up to 1.57M DoFs),
  1.0-1.8x on quadrangles, 1.4-2.2x on hexagons (MUMPS is efficient in 2D). At k=0 the setup is 3-4x the solve (2D triangles 785k DoFs: setup 3.6 s, solve 1.0 s at 1e-8;
  Cartesian 3D 774k: 4.5 / 1.7 s). Iterations a bit above fhhos4's own meshes (Disk++ structured tetrahedra, 47k
  faces, 1e-8: 34/36/49 at k=0/1/2 vs 26/33/33 on the GMSH cube n=16), same time per iteration (k=1: 0.80 s / 36 its
  vs 0.83 s / 33 its in the program). With 1e-8: 3D 1.7-6.3x. The setup time printed at `Verbosity = 1` excludes the
  conversion of the inputs (column-major: ~0.07 s for 4.3M non-zeros).
  L2 errors vs MUMPS: <= 1e-6 relative everywhere (3D <= 3e-10), except 2D k=2 on fine meshes (L2 errors 3e-10 to
  3e-11): up to 1.2% (quadrangles 8 k=2), at any tolerance. Cause: Disk++'s condensed matrix is symmetric only up to
  rounding (|A - A^T|/|A| ~3e-16: local Schur complements) and fhhos4's FCG applies the lower triangle; MUMPS on the
  lower-symmetrized matrix gives fhhos4's L2 errors (quadrangles 7 k=2: 7e-8). Against it, 1e-8 leaves up to 2.7e-4,
  1e-10 1e-7..1e-6, 1e-12 no better (attainable true residual ~1e-11 in 2D, MUMPS 8e-12..3e-11). Logs `tol*/`.

- **Library: residual replacement in the FCG** (2026-10-10, the user's request). `FlexibleConjugateGradient::
  ResidualRecomputation` (0 in the program: its path unchanged; 20 in the library): the recursive residual is replaced
  by `b - Ax` every N iterations and when the stopping criteria are met (`IterativeSolver::StoppingCriteriaMet`, the
  criteria without the callback `OnIterationEnd`; `IterationResult::ReplaceResidualNorm`), and the loop condition
  evaluates them again on it: the iterations continue if they are no longer met. Near the attainable accuracy, the
  recurrence drifted from the true residual (Disk++ quadrangles 7 k=2, tolerance 1e-12: 8e-13 reported, 1.4e-11 true),
  so `Result::RelativeResidual` is now the true residual; a tolerance below the attainable accuracy runs
  `MaxIterations` (program's `-s fcglibuamg`, square cart n=64 k=2: 1e-13 met at 19 its, 1e-15 never, true residual
  ~2e-14). It did not change the L2 errors of the Disk++ runs (see above: the gap was the asymmetry). Cost: one
  matrix-vector product per 20 iterations and at convergence. `ctest` 132/132.
- **GCR and U-AMG for non-symmetric matrices** (2026-10-10, measurement only). GCR(10) (`-s gcr*`, library
  `Krylov = "gcr"`; its K-cycle iterates with GCR) on the symmetric matrices: 0-3 more iterations than FCG (Cube-tet
  n=8 k=1: 32 -> 35; square tri n=64 k=0: 20 -> 22). `SetupNonSymCondensed()` (as AGMG: prolongations from the
  symmetric part, Galerkin `P^T A P`, LU on the coarsest level) on HArDCore3D's convection-diffusion
  (`hho-diff-advec-reac --solver_type fhhos4`, uncommitted in the fork), 1 thread, tolerance 1e-12, L2 errors equal to
  BiCGSTAB's everywhere (logs `HArDCore3D-release/build/runs_advec/advec_{16,32}.txt`; "solve" = HHO3D's solving time, with the
  block assembly and the setup):

  | Case (`-c`) | k | 16^3: BiCGSTAB / U-AMG its | 32^3: BiCGSTAB / U-AMG its | 32^3 solve: BiCGSTAB / U-AMG |
  |---|---|---|---|---|
  | `1 2 3 0` (anisotropic diffusion, advection (yz,xz,xy)) | 0 | 79 / 24 | 181 / 30 | 0.38 / 0.91 s |
  | | 1 | 137 / 19 | 259 / 23 | 4.19 / 2.93 s |
  | `1 1 5 0` (advection (1e5,0,0): dominated) | 0 | 32 / 26 | 64 / 27 | 0.16 / 0.73 s |
  | | 1 | 32 / 10 | 64 / 19 | 1.16 / 2.44 s |

  U-AMG: GCR(10) preconditioned by one K-cycle (GCR on the coarse levels), tolerance 1e-12 on the true residual.
  BiCGSTAB: Eigen's, diagonal preconditioner, default tolerance (machine epsilon): not at equal tolerance, which favors
  U-AMG. 32^3 k=1 `1 2 3 0`: U-AMG's 2.93-3.11 s = block assembly in `HHO3D::solve()` (sequential, ~0.55 s) + setup
  1.09 s + solve 1.47 s; HArDCore3D's assembly: 11.8 s (1 thread). Symmetric reference (HHO_Diffusion `-c 1 2`, same
  diffusion, 32^3 k=1, FCG): 13 iterations. Dominated case: h-robust at k=0 (26 -> 27), not at k=1 (10 -> 19).
  **Diagnosis of the dominated case** (2026-10-10; systems exported from HArDCore3D, scratch driver
  `build/bench_nonsym/driver.cpp` building U-AMG as the library does, logs `build/bench_nonsym/exp*.txt`): the
  ordering of the faces for the Gauss-Seidel smoother. In HArDCore3D's numbering (|strict upper|/|strict lower| of the
  condensed matrix 0.36-0.55), a sweep carries the transport only a few cells downstream; numbered along the flow
  (sorted by x: nearly triangular, 3e-4, or 3300 decreasing: the backward post-smoothing sweep is then the downwind
  one), U-AMG converges in 3-4 iterations at k=0 and k=1, 16^3 and 32^3 (32^3 k=1 solve 1.15 -> 0.23 s; setup 0.96 s).
  Two levels (k=1 + exact solve of the p-level k=0): 7 -> 10 iterations in HArDCore3D's order, 4 -> 4 along x: the
  k=1 modes only rely on the fine smoother, whereas at k=0 the first level is an aggregation along the flow, which
  compensates (26-27, flat). Restarts don't matter (GCR without restart: 19 -> 17); more smoothing halves the
  iterations without removing the growth (nu=2: 5 -> 9). Only the K-cycle converges in this case (V, W: no
  convergence, with GCR or BiCGSTAB); the symmetric part alone (FCG) is harder than the system (50 -> 79: strongly
  anisotropic, the upwind stabilization only on the faces normal to x). The diffusion-dominated case behaves like the
  symmetric one (2 levels: 16 -> 17; V-cycle converges).
- **Non-symmetric U-AMG: the matrix itself, averaged couplings, downwind order** (2026-10-11, the user's requests).
  No symmetric part is formed: the same algorithm runs on the matrix (`UncondensedLevel::Symmetric` false, `A_F_T`
  carried through the coarsening), without the optimizations of the symmetric case (lower triangular parts, Cholesky;
  first with global Galerkin products, see the next entry): reconstruction `-A_TT^{-1} A_TF` (inverse of the static
  condensation, LU), prolongation smoothing and Galerkin products with the matrix; couplings of the aggregation from the
  averaged traces (tr A_TF(T,F) + tr A_FT(F,T))/2 (equal to the symmetric ones for a symmetric matrix); Gauss-Seidel
  sweeps in the downwind order of each level (`Solver/Multigrid/DownwindOrder.h`; `SweepOrder` of `GaussSeidel`,
  `BlockGaussSeidel`), pre- and post-smoothing. The non-symmetric path on a symmetric matrix gives exactly the
  iterations of the symmetric one. HArDCore3D systems, scratch driver, 1 thread, iterations 16^3 -> 32^3
  (`build/bench_nonsym/exp11_nosym.txt`, `exp13_avg.txt`):

  | Case | first version (symmetric part) | row couplings (Notay), no order / + order | averaged couplings, no order / + order |
  |---|---|---|---|
  | dominated k=0 | 26 -> 27 | 38 -> 39 / 3 -> 4 | 19 -> 30 / 4 -> 4 |
  | dominated k=1 | 10 -> 19 | 14 -> 20 / 3 -> 4 | 12 -> 14 / 3 -> 4 |
  | diffusion-dominated k=0 | 24 -> 30 | 26 -> 36 / 26 -> 36 | 24 -> 29 / 24 -> 29 |
  | diffusion-dominated k=1 | 19 -> 23 | 18 -> 23 / 18 -> 23 | 18 -> 23 / 18 -> 23 |

  The row couplings (as Notay's strong couplings, from A_TF(T1,F) and A_FT(F,T2)) cost 20% at 32^3 in the
  diffusion-dominated case at k=0 (asymmetry |A - A^T|/|A| = 0.14%), already with 2 levels (37 vs 30): the averaged
  ones were kept (the user's choice). Setup cheaper than the first version (32^3 k=1: ~0.6 s instead of 1.05-1.45).
  Cost of the order: an ordered sweep is slower (irregular accesses, no residual deduced from the sweep: one more
  product per smoothing): ~0.09 s per iteration instead of ~0.06 (32^3 k=1); the topological sorts are sequential.
  Hybrid smoother (chunks of the order per thread): 4 iterations on 4 and 8 threads (17 without the order). Next: a
  cheaper topological sort; permuting the levels' matrices in the downwind order (locality, and the sweep kernels that
  deduce the residual).
- **Non-symmetric U-AMG setup: local Galerkin products and cheaper downwind order** (2026-10-11, the user's request:
  "the setup is already costly enough"). (1) `LocalMatrices` for a non-symmetric operator: `Decompose()` reads the full
  rows, `GalerkinProduct()` computes the full local matrices (no mirroring); exact (`tests/LocalMatricesTest.cpp`: equal
  to the global `P^T S P` to 1e-12 on an operator with 50% asymmetry). (2) `DownwindOrder()`: couplings in CSR arrays
  (computed once, no vector per row), upstream lists filled per thread by contiguous ranges of rows; same rule (fewest
  unprocessed upstream faces, then smallest number), hence the same order. A breadth-first order (FIFO, 2-7x faster) was
  tried and rejected: it puts all the faces without upstream ones first, and the hybrid smoother (chunks of the order
  per thread) then took 31-40 iterations instead of 4 on 8 threads. Fine level of the 32^3 systems, 1 / 8 threads:
  convection-dominated k=1 51 -> 41 ms / 42 -> 32 ms, k=0 41 -> 26 / 33 -> 24 ms, diffusion-dominated (no one-sided
  coupling) 32 -> 24 / 14 -> 12 ms. Setup before (global products, previous order) -> after, minimum of 3 alternated
  runs, library default smoothers (`build/bench_nonsym/bench_setup.sh`, `exp16_setup_before_after.txt`):

  | 32^3 | 1 thread | 8 threads |
  |---|---|---|
  | diffusion-dominated k=0 | 0.579 -> 0.520 s (-10%) | 0.373 -> 0.323 s (-13%) |
  | diffusion-dominated k=1 | 0.727 -> 0.620 s (-15%) | 0.457 -> 0.394 s (-14%) |
  | convection-dominated k=0 | 0.466 -> 0.535 s (+15%) | 0.348 -> 0.376 s (+8%) |
  | convection-dominated k=1 | 0.610 -> 0.658 s (+8%) | 0.443 -> 0.458 s (+3%) |

  Iterations unchanged in the diffusion-dominated case; in the convection-dominated one, the aggregation changed
  (without the order: 6 -> 5 levels at k=1, 30 -> 22 iterations at k=0), 3-5 iterations with the order either way.
  Not the rounding of the products, as first thought, but a bug of this change, fixed on 2026-10-12 (see "Bug of the
  non-symmetric path"): the coarse `A_F_T` was empty. Same binary, local / global products, time of the coarsening passes
  (prolongation + products) and setup, 1 thread: diffusion-dominated k=1 218 / 336 ms, 0.62 / 0.86 s;
  convection-dominated k=1 221 / 217 ms, 0.66 / 0.62 s; k=0 221 / 204 ms, 0.51 / 0.43 s: in the convection-dominated
  case the local products gain nothing in the passes (its coarse cells have slightly more faces: 4.43 vs 4.20 per cell
  on the first coarse level), and the local path also assembles the operator of each level from the local matrices.
- **Downwind order across the Péclet numbers** (2026-10-11, measurement only). The order is computed for every
  non-symmetric matrix (never with `SetupSym...()`), on each level but the coarsest, and kept where some couplings
  are one-sided: nothing to set by the user. Diffusion-dominated: it finds nothing (natural order), at the cost of the
  couplings' pass, 24-25 ms on 1 thread / 12-13 ms on 8 threads on the fine level (32^3, k=1). Sweep without a new test
  case: HArDCore3D's blocks `1 1 0 0` (diffusion Id) + gamma (`1 1 5 0` - `1 1 0 0`), i.e. the convection
  gamma (1e5, 0, 0), recondensed by the scratch driver (`base=`, `gamma=`; `build/bench_nonsym/sweep_peclet.sh`,
  `exp18_peclet.txt`), right-hand side A*1, 1 thread. 32^3, cell Péclet number gamma 3125; iterations and solve time,
  order off / automatic (ordered levels):

  | cell Péclet | k=0 | k=1 |
  |---|---|---|
  | 0.03-0.09 | 25-26 its / same (no level ordered) | 17 its / same (no level ordered) |
  | 0.31 | 26 its 0.20 s / 28 its 0.25 s (3/3) | 19 its / same (0/4) |
  | 0.94 | 27 its 0.20 s / 25 its 0.32 s (3/3) | 22 its 1.48 s / 22 its 1.38 s (2/4) |
  | 3.1 | 26 its 0.17 s / 23 its 0.24 s | 19 its 1.30 s / 17 its 2.14 s (4/4) |
  | 9.4 | 23 its 0.14 s / 17 its 0.19 s | 17 its 1.05 s / 13 its 1.39 s |
  | 31 | 24 its 0.14 s / 10 its 0.10 s | 18 its 1.09 s / 8 its 0.83 s |
  | 3125 | 24 its 0.19 s / 4 its 0.05 s | 18 its 1.10 s / 4 its 0.42 s |

  In iterations the automatic order is right everywhere (equal or fewer from a cell Péclet number ~1, at most 2 more
  around 0.3-0.6); in time it only pays from ~15-30, because an ordered sweep costs 1.7-1.9x a natural one (irregular
  accesses; on the scalar levels, no residual deduced from the sweep: one more product per smoothing). See idea 7.

- **Deterministic hybrid Gauss-Seidel** (2026-10-12, idea 6, the user's request). The hybrid smoothers (`hbgs`,
  `hrbgs`: scalar and block, natural order and `SweepOrder`; the library's default on several threads) are now
  Gauss-Seidel in the chunk of rows of each thread and a true Jacobi between the chunks: a row reads the current values
  of its chunk, and those of the other chunks from the start of the sweep (`src/Solver/FixedPoint/HybridChunks.h`).
  Before, a thread read the other chunks while they were written: the results varied from run to run, which cost much
  with GCR as the outer iteration and in the K-cycle: HArDCore3D's diffusion-dominated convection-diffusion
  (`-c 1 2 3 0`), 48^3 k=1, 8 threads, 191 iterations instead of 26 (sequential); 48^3 k=0, 105 instead of 46 (only
  GCR/GCR was that sensitive; on the symmetric part, FCG/FCG 20 -> 20). A prototype (the other chunks read in a copy
  of x, a test per non-zero) had given 24 iterations in every run at 32^3 k=1 on 4 threads (racy: 26-36).
  - Implementation: the chunks are contiguous ranges of positions of the sweep sequence (with `SweepOrder`, the chunk
    of a column through the order). Only the boundary block rows (a non-zero in another chunk) need old values: their
    non-zeros are described by ranges of positions in the row (external; internal before and after the diagonal
    block: in the natural order, a chunk is a range of columns, so at most two external ranges and one internal range
    on each side), found once per matrix, number of threads and order, at the setup (again if the number of threads
    changes); in the natural order, a block row is interior if the first and last columns of its rows are in its
    chunk. Before a sweep from x != 0, the threads copy the values of x of the exported block rows (those read by
    another chunk; split evenly) into a vector with x's indexing, then a barrier; the boundary rows multiply their
    external non-zeros by these old values, their internal ones by x. The interior rows keep the kernels of the
    sequential sweeps. From x = 0: no copy, no barrier, and the boundary rows skip the products by the values not
    computed yet, as the interior ones. On 1 thread, the sequential smoothers, bit for bit (the scalar one then also
    deduces the residual from the sweep: the "1 thread" item of idea 6).
  - Fraction of boundary rows / of external non-zeros, 4 chunks (8, 16): HArDCore3D's 32^3 fine level 13% / 3.2%
    (31% / 7.3%, 65% / 15.7%); U-AMG's levels of ~17000 faces 31-34% / 7.5-8.4%, of ~3500 faces 70-78% / 19-21%;
    fhhos4's Cube-tet n=32 (GMSH numbering) fine level 83% / 32% (92% / 43%), level 1 32% / 7.4%, level 2 63% / 15%.
  - Poorly separated chunks: on Cube-tet, the Jacobi between the chunks diverges (FCG + U-AMG, `-smoothers
    hbgs,hrbgs -threads 4`: k=0 n=32 and k=1 n=16 never converge; racy: 30-31 / 37-38 iterations; `bgs`: 28 / 33).
    A level whose external non-zeros exceed 20% of its non-zeros (`HybridChunks::MaxExternalFraction`) runs the
    sequential sweeps (the user's choice among three options): Cube-tet 28 / 33 iterations, as `bgs`. On 4 threads, it
    applies to the levels of a few thousand faces (19-21%: HArDCore3D's convection-dominated k=0, 23 -> 22
    iterations), never to the large levels of HArDCore3D's meshes. Rejected: the l1 hybrid Gauss-Seidel (Baker,
    Falgout, Kolev, Yang, SIAM J. Sci. Comput. 33 (2011): the diagonal of each boundary row plus the sum of |a_ij| over
    its external non-zeros; convergent for any SPD matrix and chunks): Cube-tet 35 / 72 iterations, HArDCore3D
    diffusion-dominated +1, convection-dominated 15 -> 19 (natural order), 5 -> 10 (downwind order).
  - Development (micro-benchmark of one sweep, HArDCore3D's 32^3 fine level, 4 threads, racy -> deterministic): a first
    version summed the external products of each chunk's boundary rows before the barrier, row by row: backward sweep
    k=1 6.6-7.6 -> 8.8 ms (sums 0.5-0.9 ms, gathering far values of x; the chunks between two others have twice the
    boundary rows of those at the ends: 0.45 ms of waiting at the barrier), forward sweep from 0, k=0, 0.19 -> 0.25 ms
    (the boundary rows multiplied the zeros not computed yet). The copy of the exported values instead: copy 0.005 /
    0.015 ms (k=0 / k=1), barrier 0.003-0.01 ms, the sweep itself as fast as the racy one (k=0 0.31-0.32 vs 0.32-0.35
    ms, k=1 6.7-6.8 vs 6.6-7.1 ms). Finding the boundary rows at the first sweep cost 1.3-2 ms (k=0) / 7-13 ms (k=1)
    per smoother and fine level: moved to the setup.

  Scratch driver (U-AMG built as the library does, GCR + K-cycle with GCR, HArDCore3D's 32^3 systems, smoothers
  `hbgs,hrbgs`; `build/bench_det/bench_driver.sh`, `driver_runs_final2.txt`; prototype: `driver_runs_final.txt`),
  iterations and solve time, racy / prototype / deterministic, 3 runs each (the prototype in a previous series; 3
  threads in the logs):

  | Case | 1 thread (`bgs,rbgs`) | 2 threads | 4 threads |
  |---|---|---|---|
  | diffusion-dominated k=0 | 29, 0.23 s | 31 / 31 / 31, 0.18-0.19 / 0.23-0.25 / 0.19-0.21 s | 30-33 / 31 / 31, 0.17-0.19 / 0.19-0.20 / 0.17-0.19 s |
  | diffusion-dominated k=1 | 23, 1.40 s | 23-24 / 23 / 23, 0.96-1.02 / 1.32-1.35 / 0.94-1.01 s | 30-31 / 24 / 24, 0.98-1.04 / 1.02-1.12 / 0.81-0.86 s |
  | convection-dominated k=0, natural order | 22, 0.16 s | 22 / 22 / 22, 0.13-0.14 / 0.15-0.16 / 0.14-0.15 s | 23 / 23 / 22, 0.11-0.13 / 0.14-0.15 / 0.11-0.12 s |
  | convection-dominated k=1, natural order | 15, 0.90 s | 15 / 15 / 15, 0.59-0.63 / 0.83-0.94 / 0.54-0.61 s | 15 / 15 / 15, 0.47-0.50 / 0.57-0.65 / 0.45-0.56 s |
  | convection-dominated k=0, downwind order | 4, 0.044 s | 5 / 5 / 5, 0.043-0.052 / 0.041-0.045 / 0.037-0.041 s | 5 / 5 / 5, 0.029-0.033 / 0.027-0.034 / 0.028-0.034 s |
  | convection-dominated k=1, downwind order | 4, 0.37 s | 4 / 4 / 5, 0.22-0.25 / 0.23-0.24 / 0.28-0.31 s | 4 / 4 / 5, 0.16-0.18 / 0.16-0.18 / 0.20-0.21 s |

  On 1 thread, the hybrid smoothers give exactly the results of `bgs,rbgs` (same iterations and residuals, 8 cases).
  The deterministic ones give the same residual in every run; the racy ones varied. With the downwind order, k=1, one
  more iteration on 2-4 threads (see idea 6). BiCGSTAB + V-cycle (diffusion-dominated, 4 threads): k=0 21 iterations
  (sequential: 21; racy: 21-25), k=1 28 (sequential 27; racy 26-31). HArDCore3D's case at 48^3 k=1 (`-c 1 2 3 0`,
  4 threads): 27 iterations, the same residual in 2 runs, solve 3.3-3.5 s (1 thread: 26 iterations, 5.8 s), setup
  1.8-2.1 s, L2 error unchanged, peak 4.79 GB. Symmetric matrices, 4 threads, FCG: HArDCore3D's `hho-diffusion -c 1 2`
  32^3, k=0 / 1 / 2: 30 / 19 / 26 iterations, as the racy version (3 runs each, the same residual in every run);
  fhhos4 (`-smoothers hbgs,hrbgs -threads 4`), Cube-cart k=1 n=32: 10 iterations, solve 0.25-0.29 s (racy: 10,
  0.25-0.26 s); Cube-tet k=0 n=32: 28, 0.58-0.74 s (racy 30-31, 0.57-0.58 s); Cube-tet k=1 n=16: 33, 0.62-0.69 s (racy
  38, 0.46-0.51 s: the fine level is sequential). `ctest` 168/168 (the program's default `bgs,rbgs` is unchanged),
  `quick_check.sh` OK.

  Against HArDCore3D's own solver (`hho-diff-advec-reac --solver_type bicgstab|fhhos4`: Eigen's BiCGSTAB, diagonal
  preconditioner, sequential, tolerance 1e-12 in fact: the binary had been built with a `setTolerance(1e-12)` that
  its source no longer has, estimated errors 2e-13 to 6e-13, see the entry "Speedups in the client codes, recomputed";
  fhhos4 1e-12), HArDCore3D's solving time (wall: for fhhos4,
  the blocks A_TT, A_TF, A_FT assembled from triplets in `HHO3D::solve()`, sequential, the conversion of these
  column-major inputs, the setup and the solve), one series (`build/bench_det/bench_speedup_det.sh`,
  `speedup_table_det.py`), L2 errors equal everywhere:

  | Case | BiCGSTAB | fhhos4 1 thread (setup + solve + other) | fhhos4 4 threads | speedup 1 / 4 threads |
  |---|---|---|---|---|
  | 32^3 k=1 diffusion-dominated | 211 its, 3.60 s | 23 its, 2.64 s (0.71 + 1.39 + 0.54) | 24 its, 1.90 s (0.53 + 0.82 + 0.55) | 1.36 / 1.89 |
  | 48^3 k=1 diffusion-dominated | 289 its, 17.5 s | 26 its, 10.9 s (3.09 + 5.71 + 2.10) | 27 its, 8.23 s (2.06 + 3.42 + 2.75) | 1.61 / 2.13 |
  | 32^3 k=1 convection-dominated | 61 its, 1.22 s | 4 its, 1.64 s (0.76 + 0.35 + 0.53) | 5 its, 1.35 s (0.56 + 0.21 + 0.58) | 0.74 / 0.90 |
  | 48^3 k=1 convection-dominated | 87 its, 5.92 s | 5 its, 7.37 s (2.78 + 1.72 + 2.87) | 6 its, 5.50 s (1.99 + 1.09 + 2.42) | 0.80 / 1.08 |
  | 32^3 k=0 diffusion / convection-dominated | 135 / 59 its, 0.29 / 0.17 s | 0.85 / 0.73 s | 0.74 / 0.48 s | 0.34 / 0.39, 0.23 / 0.35 |
  | 48^3 k=0 diffusion / convection-dominated | 189 / 84 its, 1.79 / 0.90 s | 3.72 / 2.60 s | 2.65 / 2.02 s | 0.48 / 0.68, 0.35 / 0.45 |

  From 1 to 4 threads, fhhos4's solve gets 1.6-1.7x faster at k=1, its setup 1.3-1.5x; the "other" part (the client's
  sequential triplet assembly and the conversion of the inputs: 2.1-2.9 s at 48^3 k=1) doesn't, and is a third to half
  of the time on 4 threads. Assembling the blocks in HArDCore3D's parallel assembly loop would give an estimated ~3x
  against BiCGSTAB at 48^3 k=1 diffusion-dominated, ~1.9x convection-dominated. At k=0, BiCGSTAB is cheaper than the
  setup alone.

- **Coarsening passes on flat arrays** (2026-10-12, idea 2 extended to the whole pass, the user's request: "Can we
  significantly improve setup time?"). `src/Solver/Multigrid/UncondensedAMG/CoarseningPass.h`, used with the default
  options (`UncondensedLevel::FlatPassesApply()`: `-face-prolong 1`, `-coarsening-prolong 6`, `-prolong 2`, `-cs
  mpa|dpa`, interface collapsing, local Galerkin products, no coarse `A_F_F` nor chained `Q_F`, LU diagonal blocks);
  the other options keep `HybridAlgebraicMesh`. Bit-identical.
  - A pass: the faces of the cells (rows of A_T_F), the cells of the faces (its transpose) and the neighbours sorted by
    coupling in CSR arrays (`IndexLists.h`), instead of vectors per element, face and aggregate, `std::map`s and
    mutexes; the same sequential pairwise aggregation on them; the coarse faces numbered in parallel by their pair
    (first aggregate, neighbour), the order of the interface collapsing. Then one parallel loop over the aggregates
    computes A_T_Tc, row 0 of Theta, the rows of P_F on the removed faces (the row of the operator merged from the
    local matrices of the two cells, its block Jacobi row, `J Y` in the order of the columns of J: idea 4, in the
    exact order of the global products) and A_T_Fc = Q_T^T A_T_F P: no Q_T, Q_F, Pi, triplets, `block()`,
    `IterationMatrix()` nor global products, and P is written by rows. The decomposition of the operator and the local
    Galerkin products are those of `LocalMatrices` (flat versions, which the mesh versions call). The 1x1 blocks (all
    the passes of `p_h`) reproduce the arithmetic of Eigen's 1x1 solves, which multiply by the inverse of the
    diagonal: LLT `-((b * (1/sqrt(a))) * (1/sqrt(a)))`, PartialPivLU `-(b * (1/a))`, block Jacobi
    `(s * (1/d)) * -omega`; the larger blocks call Eigen's (LLT, PartialPivLU, FullPivLU, reused per thread, and
    `BlockDiagonalSolver::SolveLU()`).
  - Checks: `uamg_harness compare` (operators and prolongations of all the levels, bit for bit) on Cube-tet k=0 n=32,
    k=2 n=16 with `-hp-cs h` (blocks 10/6) and `p_h`, 1 and 4 threads; HArDCore3D's 32^3 and 16^3 systems (scratch
    driver), symmetric (32^3, k=0, 1) and non-symmetric (diffusion- and convection-dominated, k=0, 1, with the downwind
    order): the same iterations and residual to 17 digits; `amg_papers.sh`: identical iteration tables (30
    runs); `ctest` 181/181, of which `tests/CoarseningPassTest.cpp` (13 cases: the program on 10 problems, sequential,
    the same iterations and L2 error bit for bit with `UncondensedLevel::UseFlatPasses = false`; the levels of a
    symmetric, rescaled and non-symmetric system).
  - Setup, before -> after, best of 2 (`build/bench_setup/`: `harness_flat` and `driver_flat`, the same binary on both
    paths, `FHHOS4_OLD_PASSES=1` for the old one; 4 threads: the library's `hbgs,hrbgs` in the driver):

    | Case | 1 thread | 4 threads |
    |---|---|---|
    | Cube-tet k=0 n=32 (318k faces) | 3.03 -> 1.29 s (2.4x) | 1.81 -> 0.61 s (3.0x) |
    | Cube-tet k=2 n=16, `p_h` (default) | 0.39 -> 0.23 s | 0.33 -> 0.12 s |
    | Cube-tet k=2 n=16, `-hp-cs h` | 3.99 -> 2.78 s | 3.09 -> 1.56 s |
    | HArDCore3D 32^3 k=0, symmetric | 0.51 -> 0.19 s (2.7x) | 0.37 -> 0.12 s (3.2x) |
    | HArDCore3D 32^3 k=1, symmetric | 0.62 -> 0.28 s | 0.45 -> 0.19 s |
    | HArDCore3D 32^3 k=0, non-symmetric (diffusion-dominated) | 0.54 -> 0.20 s | 0.39 -> 0.13 s |
    | HArDCore3D 32^3 k=1, non-symmetric (diffusion-dominated) | 0.65 -> 0.36 s | 0.47 -> 0.24 s |

    The program, its default threads (all logical cores, one per physical core in the solver), best of 2, before
    (`bench_setup/fhhos4_head`) -> after (`bench_setup/program_bench.sh`, logs in `program/`; the same iterations, the
    solve unchanged):

    | Case | Setup | Solve |
    |---|---|---|
    | Cube-tet k=0 n=32 (28 its) | 1.90 -> 0.52 s (3.7x) | 0.70 s |
    | Cube-cart-aniso100 n=64 (9 its) | 2.60 -> 0.53 s (4.9x) | 0.49 s |
    | Square-tri k=0 n=256 (24 its) | 1.33 -> 0.28 s (4.8x) | 0.37-0.44 s |
    | Cube-tet k=1 n=16, `p_h` (33 its) | 0.24 -> 0.09 s (2.7x) | 0.69 s |
    | Cube-tet k=2 n=16, `-hp-cs h` (35 its) | 2.09 -> 1.35 s (1.5x) | 3.5 s |

    At k=0 the setup is now shorter than the solve (HArDCore3D 32^3: 0.19 vs 0.24 s on 1 thread). At k=1, the
    extraction of the p-level and the smoothers of the k=1 level (~0.1 s on 1 thread) are now a third of the setup.
    The papers' runs (`amg_papers.sh`, default threads, one run each): Fig. 4.4 Cube-tet n=32 1.94 -> 0.56 s,
    Cube-cart n=32 0.31 -> 0.08 s, Complex-tet n=4 0.56 -> 0.14 s, Heterog1e8 n=256 0.37 -> 0.07 s.
  - What remains (Cube-tet k=0 n=32, 1 / 4 threads, timers of the prototype): the loop over the aggregates 0.39 /
    0.11 s (latency of the accesses to the data of the fine level, in the numbering of the mesh: gathering the data of
    an aggregate 0.13 s, merging the rows of the local matrices 0.13 s on 1 thread), chaining of P
    (`Multiply(P, P_pass)`) 0.22 / 0.12 s, local Galerkin products 0.19 / 0.06 s, neighbours and couplings 0.11 /
    0.05 s, interface collapsing 0.10 / 0.04 s, decomposition 0.08 / 0.03 s, pairwise aggregation (sequential) 0.05 s,
    cells of the faces (sequential transposition) 0.03 s.
  - How it was developed: a prototype of the whole pass, bit-identical at the first try (1.9x on 1 thread), then
    without allocations in the loop over the aggregates (Eigen objects and buffers reused per thread, the rows merged
    instead of sorted: 2.1x), then the 1x1 blocks without Eigen's dynamic-size solves (each a call to its blocked
    triangular solve, with its blocking space: 2.4x).
- **Bug of the non-symmetric path, fixed** (2026-10-12, found by the flat passes). With the local Galerkin products
  (2026-10-11, `bbb8e073`), `UncondensedLevel::Coarsen()` only transposed P for the coarse `A_F_F` or the global
  products, so the coarse `A_F_T = P^T A_F_T Q_T` was computed with an empty `Pt` (0 x 0): an empty matrix in Release
  (an assertion in Debug). The passes after the first and the coarser levels then computed the couplings with the
  traces of A_F_T as 0, i.e. from A_T_F alone, halved: the same aggregates for a symmetric matrix (`-uamg-nonsym`),
  hence unnoticed by the tests. Fixed in both paths (`Pt` computed for a non-symmetric matrix). HArDCore3D's 32^3
  systems, 1 thread: the same iterations with the downwind order (diffusion-dominated k=0 29, k=1 23;
  convection-dominated k=0 4, k=1 4, with 6 levels instead of 5); without the order, convection-dominated k=0 22 -> 30
  iterations, k=1 15 -> 15 (5 -> 6 levels): the "6 -> 5 levels, 30 -> 22 iterations" of the entry "Non-symmetric
  U-AMG setup" were this bug. The averaged couplings, chosen by the user on 2026-10-11, had been measured before it.

- **Flat passes for the other options** (2026-10-13, the user's request: "start moving the other options"). The flat
  passes (`UncondensedLevel::FlatPassesApply()`) now run with the face prolongations 1, 2 (`-face-prolong`), the
  coarsening prolongations 3 to 6 (`-coarsening-prolong`: all those of the local Galerkin products), the aggregations
  `-cs mpa|dpa|n|mn` (with all the neighbours: `CoarseningPass::Aggregate(true)`), the multigrid prolongations other
  than 7 (`-prolong 1|3|4|5|6|8`, besides the default chained ones: the aggregation composed over the passes, then
  `BuildProlongation()` on the fine mesh of the level, as before), the coarse `A_F_F` (p-levels after h-levels), the
  chained `Q_F` (coarse operators `Q_F^T A Q_F`, not Galerkin) and `-diag-block-solve inv`. `BuildProlongation()` and
  its traces now take a `FaceAggregation` (the removed faces, their aggregate, the cells of the faces), built from
  `HybridAlgebraicMesh` or from the flat passes: one implementation for both. Bit-identical (`uamg_harness compare`,
  `build/bench_setup/variant.sh`: every variant above on Cube-tet k=0 n=32 and k=2 n=16 `-hp-cs h`, and 24 small
  dumps of `build/local-galerkin/dump/check/`: polygonal, biharmonic, k=1-3 meshes...). Setup, old -> flat, 4 threads,
  one run each (indicative):

  | Cube-tet k=0 n=32 | old -> flat | Cube-tet k=2 n=16, `-hp-cs h` | old -> flat |
  |---|---|---|---|
  | `-coarsening-prolong 3 / 4 / 5` | 1.86 / 1.81 / 1.87 -> 0.53 / 0.63 / 0.58 s | `-coarsening-prolong 3 / 4 / 5` | 1.53 / 2.87 / 1.97 -> 0.64 / 1.89 / 0.64 s |
  | `-face-prolong 2` with 3 / 4 / 5 / 6 | 1.57 / 1.87 / 1.94 / 2.00 -> 0.41 / 0.59 / 0.51 / 0.61 s | `-diag-block-solve inv` with 6 / 4 | 3.08 / 2.77 -> 1.90 / 1.64 s |
  | `-cs dpa / n / mn` | 2.04 / 1.65 / 1.56 -> 0.56 / 0.54 / 0.62 s | `-cs mn` | 2.93 -> 1.94 s |
  | `-prolong 4 / 5 / 6 / 8` | 3.12 / 3.00 / 3.03 / 3.42 -> 1.37 / 1.30 / 1.25 / 2.08 s | `-prolong 6` | 5.84 -> 4.36 s |
  | coarse operators `Q_F^T A Q_F` | 2.61 -> 1.05 s | `-hp-cs h_p -num-meshes 2` (coarse `A_F_F`) | 7.38 -> 6.12 s |

  `amg_papers.sh`: identical iteration tables (30 runs); its runs of the variants of Fig. 4.5 (`-coarsening-prolong
  3|4|5`, Cube-tet n=16 and Cube-cart-aniso100 n=32, default threads): setup 0.20-0.33 -> 0.05-0.07 s. `ctest` 196/196
  (`CoarseningPassTest.cpp`: 28 cases).
  The non-chained prolongations and the coarse `A_F_F` keep their global products (`P^T A P` of the level, `P^T A_F_F
  P`): most of what remains of their setup. Still on `HybridAlgebraicMesh` only: the coarsening prolongations 1, 7, 8
  (global Galerkin products in the passes), `-prolong 7`, the agglomeration of the removed faces (`-fcs i`) and
  `-face-prolong 3`.
  Found in the old path while comparing (both paths now behave the same): `-prolong 3` crashed (`free(): invalid
  pointer`: `BuildProlongation()` returns the level's own `Q_F`, which was then moved into P and deleted; now copied,
  `SetProlongation()`); `-prolong 9` returned an uninitialized pointer (its body is commented out; now an error).
  `-prolong 1` makes the coarse blocks dense: a coarse face then belongs to more than two coarse cells, which the
  interface collapsing doesn't handle (the old path crashed on the second level: faces left without coarse face, and a
  data race on `CoarseElements` in its loop over the removed faces); the flat passes now stop with an error there. It
  was already impractical: 431 s of setup on Cube-tet k=0 n=32 (2 levels). `-face-prolong 3` segfaults in the old path
  (Cube-tet n=8), unchanged.

- **Default options: the rest of the setup** (2026-10-13, the user's request: "improve the performance of the default
  options"). Profile first (instrumented copies in `build/bench_setup2|3/`): after the flat passes, the setup of
  Cube-tet k=0 n=32 on 8 threads was spread over ~15 steps of 0.01-0.09 s, of which 0.21 s sequential (Eigen's
  transpose `R = P^T`, the pairwise aggregation, the cells of the faces); at k=1 (`p_h`, HArDCore3D 32^3, 8 threads,
  0.17 s), the level k=1 took half of it: the setups of its two smoothers (0.063 s: each factorized the same diagonal
  blocks and found the same hybrid chunks) and the extraction of the p-level (0.035 s, triplets). All bit-identical
  (levels compared with `uamg_harness compare`, solves with the scratch driver's residuals to 17 digits, 1 and 8
  threads, hybrid smoothers included):
  - `SparseMatrixOps::Transpose()` in parallel (from 20000 non-zeros: each thread counts, then copies, a contiguous range
    of rows: Eigen's result), used for `R = P^T` (`UncondensedLevel::SetupRestriction()`) and all the transposes of the
    setup. `R = P^T` on 8 threads: 0.083 -> 0.014 s.
  - The post-smoother reuses the setup of the pre-smoother when they are of the same kind on the same matrix
    (`Smoother::Setup(A, preSmoother)`, `IterativeSolver::SetupFrom()`: `BlockGaussSeidel` copies the factorized
    diagonal blocks, their positions and, with the same order, the hybrid chunks; `GaussSeidel` its diagonal and
    chunks). k=1 level, 8 threads: post-smoother 0.03 -> 0.003 s.
  - The p-level blocks extracted by rows (`ExtractCoarseMatrix()`: `BuildByRows`, no triplets): 0.035 -> 0.008 s.
  - The cells of the faces in parallel (atomic counts, then the cells of each face sorted: 2 at most): 0.025 -> 0.011 s
    on 8 threads (+0.005 s on 1 thread).
  - The pairwise aggregation (sequential: its order defines the aggregates) with the data of each cell packed together
    and prefetched a few cells ahead along the aggregation order: 0.053 -> 0.042 s (1 thread), 0.071 -> 0.053 s (8).
  - `Multiply()`: a row of A made of a single 1 (the injections of the prolongations) copies the row of B. Chaining of
    P on 8 threads: 0.092 -> 0.072 s.

  Setup, before (`0831fb25`) -> after, plugged in, medians of 5 interleaved runs (`harness_flat`, `driver_flat`; the
  step timings above were measured on battery, ~35% slower):

  | Case | 1 thread | 8 threads |
  |---|---|---|
  | Cube-tet k=0 n=32 | 1.17 -> 1.15 s (-2%) | 0.47 -> 0.38 s (-20%) |
  | HArDCore3D 32^3 k=0 | 0.173 -> 0.170 s (-2%) | 0.094 -> 0.081 s (-14%) |
  | HArDCore3D 32^3 k=1 | 0.27 -> 0.23 s (-14%) | 0.17 -> 0.11 s (-36%) |

  The program at its default threads, medians of 3, the same iterations (since `27ea0d44`, before the flat passes, in
  parentheses): Cube-tet k=0 n=32 0.47 -> 0.39 s (1.90 s), Cube-tet k=1 n=16 0.089 -> 0.061 s (0.24 s), Square-tri k=0
  n=256 0.24 -> 0.19 s (1.33 s), Cube-cart-aniso100 n=64 0.51 -> 0.46 s (2.60 s). `ctest` 198/198, `amg_papers.sh`:
  identical iteration tables.

  Sequential steps run slower when 8 threads are in use (Eigen's transpose alone: 0.046 s on 1 thread, 0.092 s on 8):
  after a parallel region the other threads spin a while (libgomp), and, on battery, the clock of the cores drops
  with their number. What remains (Cube-tet k=0 n=32, 8 threads): the loop over the aggregates 0.08 s, chaining of P
  0.07 s, interface collapsing, decomposition, local Galerkin products, neighbours and couplings 0.05-0.06 s each,
  the aggregation 0.05 s; on HArDCore3D's hexahedra, no step above 15% of the setup.

- **Speedups in the client codes, recomputed; parallel conversion of the column-major inputs** (2026-10-13, the user's
  requests: "Recompute the speedups on hardcore3D and disk++", then "improve the assembly on hardcore3D, and use 8
  threads instead of 4"). Plugged in, 8 threads (the solvers' default) and 1, one run each, the reference solver run in
  the same session (`build/bench_speedup/`: scripts, logs, `table_h3d_v2.py`, `table_diskpp.py`).
  - Library: `InputMatrix` converts a compressed column-major input (HArDCore3D's and Disk++'s matrices) with the
    parallel `SparseMatrixOps::Transpose()` of its arrays read as row-major (`Eigen::Map`: its transpose), instead of
    Eigen's sequential conversion; the same matrix (test `TransposeOfColumnMajorArraysGivesEigenConversion`). `Transpose()`
    takes any row-major sparse matrix. `ctest` 199/199.
  - HArDCore3D (uncommitted in the fork, the four schemes): A_TT, A_TF (and A_FT) are written directly in the compressed
    column-major format of A, in parallel with HArDCore3D's `parallel_for` (columns of the cells for A_TT and A_FT, of
    the faces for A_TF), instead of sequential triplets and `setFromTriplets()`. The same results (iterations and
    residuals of `hho-diff-advec-reac` 16^3 k=0..2 on 1 and 8 threads, `quick_check.sh`).
  - HArDCore3D's BiCGSTAB: the source runs it to machine epsilon (Eigen's default), but the `hho-diff-advec-reac` of the
    previous measurements (built 2026-10-11) stopped at 1e-12; `hho-diffusion`'s ran to machine epsilon. Both are
    given below; the comparison at the same tolerance (1e-12, as fhhos4) is the fair one (L2 errors equal everywhere).
  - Convection-diffusion (`hho-diff-advec-reac`, wall "solving time" = setup + solve + other: the blocks, the
    conversion and HArDCore3D's own part of the solve), fhhos4 on 8 threads (OMP_NUM_THREADS=8, HArDCore3D on its 16)
    and 1 (all sequential, `-u 0`), speedups against BiCGSTAB at 1e-12 (against machine epsilon); before: this entry's
    first series (old client and library, 1 / 4 threads), then the entry "deterministic hybrid" (2026-10-12):

    | Case | BiCGSTAB 1e-12 | fhhos4 8 threads | speedup 1 / 8 threads | before, 1 / 4 threads | 2026-10-12 |
    |---|---|---|---|---|---|
    | 32^3 k=0 diffusion-dom. | 135 its, 0.32 s | 32 its, 0.35 s | 0.57 / 0.91 (0.80 / 1.29) | 0.52 / 0.94 | 0.34 / 0.39 |
    | 32^3 k=0 convection-dom. | 59 its, 0.13 s | 6 its, 0.24 s | 0.33 / 0.54 (0.38 / 0.62) | 0.42 / 0.33 | 0.23 / 0.35 |
    | 32^3 k=1 diffusion-dom. | 211 its, 3.51 s | 24 its, 1.28 s | 1.51 / 2.74 (2.25 / 4.10) | 1.57 / 2.20 | 1.36 / 1.89 |
    | 32^3 k=1 convection-dom. | 61 its, 1.13 s | 5 its, 0.77 s | 0.98 / 1.47 (1.01 / 1.51) | 0.85 / 1.07 | 0.74 / 0.90 |
    | 48^3 k=0 diffusion-dom. | 189 its, 1.86 s | 44 its, 1.51 s | 0.76 / 1.23 (1.16 / 1.89) | 0.84 / 1.22 | 0.48 / 0.68 |
    | 48^3 k=0 convection-dom. | 84 its, 0.88 s | 6 its, 0.88 s | 0.62 / 1.00 (0.65 / 1.06) | 0.67 / 0.92 | 0.35 / 0.45 |
    | 48^3 k=1 diffusion-dom. | 289 its, 17.65 s | 27 its, 5.00 s | 1.87 / 3.53 (2.75 / 5.20) | 1.83 / 2.92 | 1.61 / 2.13 |
    | 48^3 k=1 convection-dom. | 87 its, 5.66 s | 6 its, 2.67 s | 0.85 / 2.12 (0.90 / 2.23) | 0.95 / 1.36 | 0.80 / 1.08 |

    Attribution on 8 threads (setup + solve + other): 32^3 k=1 diffusion-dominated, old client and library 1.86 s
    (0.25 + 0.87 + 0.73), new client 1.44 s (other 0.42), new library 1.28 s (other 0.28); convection-dominated 0.99 ->
    0.78 -> 0.77 s; 48^3 k=1 convection-dominated, new client with the old library 4.96 s (other 2.76) -> 2.67 s (other
    0.91): the conversion of A (~32M non-zeros) was most of it (old client: killed by the watchdog, 4.8 GB). On 1 thread
    the client's blocks cost about the triplets (16^3 k=2: 0.62-0.66 vs 0.66-0.69 s).
  - Diffusion (`hho-diffusion -c 1 2`, 1 thread: its "solving time" is CPU time), against BiCGSTAB at 1e-12 (machine
    epsilon): 32^3 k=0 0.51 s vs 0.36 s, 0.71x (0.82x); k=1 1.71 vs 3.22 s, 1.88x (2.64x); k=2 6.57 vs 14.25 s, 2.17x
    (2.67x); 48^3 k=0 1.90 vs 2.15 s, 1.13x (1.35x); k=1 killed by the watchdog (4.85 GB; the first series: 6.70 s vs
    19.97 s at 1e-12, 3.0x).
  - Diffusion on 8 threads (2026-10-14, the user's question to choose the symmetric scheme of the integration; library
    17e12386). Temporary build of `hho-diffusion` whose "solving time" is the wall time and whose BiCGSTAB stops at
    1e-12 (`build/bench_speedup/bench_wall.sh`, logs `wall/`, one run each, ON BATTERY: the whole runs ~25% slower than
    on 10-13, HArDCore3D's assembly included, and noisy). fhhos4 on 1 thread: everything sequential; on 8:
    OMP_NUM_THREADS=8 and HArDCore3D's threads. BiCGSTAB is sequential (Eigen's column-major product): the 8-thread
    speedup is against the faster of its two runs. L2 errors equal everywhere.

    | Case | BiCGSTAB 1e-12, 1 / 8 threads | fhhos4 1 thread | fhhos4 8 threads | speedup 1 / 8 threads |
    |---|---|---|---|---|
    | 32^3 k=0 | 128 its, 0.37 / 0.32 s | 29 its, 0.56 s | 30 its, 0.39 s | 0.66x / 0.82x |
    | 32^3 k=1 | 190 its, 3.60 / 3.64 s | 19 its, 2.06 s | 20 its, 1.26 s | 1.75x / 2.86x |
    | 32^3 k=2 | 230 its, 19.19 / 15.44 s | 26 its, 7.85 s | 26 its, 3.99 s | 2.44x / 3.87x |
    | 48^3 k=0 | 199 its, 2.44 (rerun 2.09) / 2.04 s | 32 its, 3.07 s (reruns 2.17, 2.33) | 33 its, 1.43 s | 0.79-0.96x / 1.43x |
    | 48^3 k=1 | 324 its, 21.48 / 21.11 s | 20 its, 8.95 s | 20 its, 4.79 s | 2.40x / 4.41x |

    32^3 k=2 and 48^3 k=1 (4.3-4.6 GB peak, in HArDCore3D: its BiCGSTAB runs too) with the watchdog at 3 GB
    (`MINAVAIL_KB`), killed at 4 GB. Better than the diffusion-dominated convection-diffusion at k=1 (32^3: 1.51x /
    2.74x, 48^3: 1.87x / 3.53x).
  - Disk++ (`run_all_1013.sh`, logs `~/code/diskpp/build/bench/logs_1013/`; client unchanged, not rebuilt), fhhos4 on 8
    threads against MUMPS (best of 8 threads / 1 thread), before -> after (2026-10-10: fhhos4 on 8 threads, MUMPS best of
    16 / 1): k=0, the setup 2-5x faster: triangles 0.8-0.9x -> 1.8-2.5x, quadrangles 1.0x -> 2.3-2.7x, hexagons 1.4x ->
    2.9-3.2x, tetrahedra 1.0-1.7x -> 1.7-2.2x, Cartesian 2.2x -> 3.7x; k >= 1: triangles 0.8-1.2x -> 0.7-1.2x,
    quadrangles 1.2-1.5x -> 1.2-1.7x, hexagons 1.8-2.2x -> 2.0-3.2x, tetrahedra 1.9-2.3x -> 1.1-1.5x, Cartesian k=1
    5.7x -> 4.4x. On 1 thread, fhhos4 against MUMPS 1.1-1.5x (triangles), 1.5-2.0x (quadrangles), 1.9-3.1x (hexagons),
    1.8-4.0x (tetrahedra), 2.9-7.9x (Cartesian). MUMPS was not run where it took more than ~5 GB (tetrahedra 5 k=1,
    hexahedra 5 k=2, 6 k=0) and was killed on quadrangles 8 k=2.
  - Disk++ at k >= 1: the solve on 8 threads is no faster than on 1 thread (same iterations), about 2x slower than with
    the racy hybrid smoother of 2026-10-10 (hexahedra 5 k=1: 1.06-1.20 s against 0.61-0.66 s with the library of then,
    16 iterations both). Disk++'s face numbering has little locality: on the two finest levels, 25% (tetrahedra), 40%
    (triangles) and 57% / 67% (Cartesian, 4 / 8 chunks) of the non-zeros are external to the chunks of the threads, above
    `HybridChunks::MaxExternalFraction` (20%): these levels sweep sequentially (since `27ea0d44`). 2D, 4 -> 8 threads:
    slower (quadrangles 8 k=2 solve 5.95 -> 6.83 s). See Next ideas.

- **Condensed matrix from the blocks, in the clients** (2026-10-14, measurement only; the user's question: "can we not
  assemble the Schur complement in the case fhhos4 is used?"). No gain: HArDCore3D's schemes condense cell by cell in
  their assembly loop, and must still factorize A_TT and compute A_TT^{-1} A_TF per cell (the right-hand side, the
  recovery of the cell unknowns): skipping the Schur complement only skips one small dense product per cell, and the
  assembled A_FF has the pattern of A (32^3 k=1: 9,158,400 non-zeros both). The library then computes A with global
  sparse products (`CondensedMatrix()`): `SetupNonSym()` against `SetupNonSymCondensed()`, HArDCore3D's
  32^3 k=1 diffusion-dominated system (`build/bench_nonsym/diff_n32_k1`, column-major inputs as the clients give them,
  `build/bench_schur/fromblocks.cpp`, 3 interleaved repetitions, on battery): setup 1 thread 0.46-0.57 -> 1.18-1.22 s,
  8 threads 0.17-0.28 -> 0.60-0.69 s; the same iterations (23 / 24), solve unchanged. A cell-wise computation in the
  library would at best equal the clients' local products (done the same day: +0.34 s / +0.1 s, next entry).

- **Static condensation by cells in the library; the uncondensed interface** (2026-10-14, the user's requests: "do steps
  1 and 2", the library condensing the system and computing the cell unknowns, the interface of choice; the clients
  keep the condensed one). `src/Solver/StaticCondensation.h`, used by `Setup...FromBlocks()` and for `A_FF` from `A`:
  - The constructor inverts the blocks of `A_TT` (`DenseMatrix::inverse()`) and computes `W = A_TT^{-1} A_TF` by cells
    (the rows of a cell dense on the union of their columns), in parallel; the rows of `A = A_FF - A_FT W` are then
    computed in two parallel passes (sizes, then values) in the pattern of `A_FF` read in full (the symmetric lower part
    completed from its transpose, without forming the full `A_FF`), completed (and sorted) only in the rows where `A_FT W`
    has other columns; the products of a cell use the positions of its columns once. Replaces
    `InvertBlockDiagMatrix()`, two `Multiply()`, `FullFromLower(A_FF)` and Eigen's sequential subtraction.
  - Bit for bit the global products with the inverses in full (`compare.cpp`, `tests/StaticCondensationTest.cpp`).
    `Utils::InvertBlockDiagMatrix()`, used before, drops the coefficients of the inverses of absolute value <= 1e-15
    (`NonZeroCoefficients::ZeroThreshold`): identical results on HArDCore3D's blocks, 1e-8 relative differences in `A`
    on their symmetric part (smaller inverse coefficients). The drop is no longer used (the other calls are commented
    out).
  - The program's `A_FF` lacks some couplings of the faces of a cell (its assembly drops the coefficients <= 1e-15):
    3 of 8 cases (Square-tri k=1, Cube-tet k=1, Cube-cart k=2, default bases) complete rows, hence the completion
    instead of a fallback to the global products (first version, 2-5x slower).
  - The condensation, HArDCore3D's 32^3 k=1 system (285,696 face DoFs, 9.2M non-zeros; `build/bench_schur/compare.cpp`,
    best of 3, on battery), before -> after, 1 thread / 8 threads: non-symmetric 0.63-0.72 -> 0.26-0.30 s / 0.33 ->
    0.05-0.07 s; symmetric part, lower `A_TT`, `A_FF`: 0.76-0.80 -> 0.33-0.34 s / 0.24-0.31 -> 0.07 s; full symmetric
    blocks 0.87 -> 0.41-0.43 s / 0.24-0.28 -> 0.09-0.12 s; all the rows completed (diagonal `A_FF`): 0.53-0.61 ->
    0.40 s / 0.21-0.23 -> 0.12 s.
  - Setup of the library, from the blocks against from `A` (`fromblocks.cpp`, 3 alternated runs): 1 thread 1.18-1.22 s
    -> 0.75-0.84 s against 0.41-0.49 s; 8 threads 0.60-0.69 s -> 0.26-0.31 s against 0.16-0.33 s. The same iterations;
    `Solve(b_T, b_F, x_T, x_F)` gives the `x_F` of the condensed solve exactly (b_T = 0), `|A_TT x_T + A_TF x_F| / |A_TF
    x_F|` 2e-16, `CondensedMatrix()` HArDCore3D's `A` to 6e-17.
  - The program (`-s fcglibuamg`, uncondensed by default; `-libuamg-condensed`: the program condenses), Cube-cart
    inhouse n=24 k=1, 8 threads: setup 0.117 s against 0.040 s, solve 0.22 s against 0.18 s (the right-hand side and
    the cell unknowns inside), the assembly the same (3.7-3.96 s: the program's condensation is small there), total
    the same (7.3-7.5 s); peak memory 413 MB against 389 MB (the library keeps `W`, `A_FT` and the inverses); the same L2
    error.

- **Chebyshev smoothers** (2026-10-15, opt-in: `-smoothers bcheb4|bcheb|cheb4|cheb`, `BlockChebyshev.h`; the defaults
  of the program and of the library are unchanged). A polynomial in `D^-1 A` (`D`: the block diagonal, one block per
  face; the scalar diagonal for `cheb`, `cheb4`), whose degree is the number of smoothing iterations: the first kind on
  `[lambdaMax/ratio, lambdaMax]` (`-cheb-ratio`, default 10), or the fourth kind (Lottes 2023: no lower bound).
  `lambdaMax`: 10 Lanczos iterations (CG preconditioned by `D`) at the setup, times 1.1, shared by the pre- and
  post-smoothers. Each iteration is one pass over the block rows (product by `A`, recurrence residual, block solve,
  updates of the direction and of x), the rows independent: the results don't depend on the number of threads (bit
  for bit, `ChebyshevSmootherTest`) nor on the numbering. Symmetric positive definite matrices only (the library
  refuses it for a non-symmetric one). `fcguamg`, best of 2 (the iterations identical in both runs), plugged in;
  the program (assembly on 16 threads, the solver on 1 or 8):

  | Case | `bgs,rbgs` K(1,1) | `hbgs,hrbgs` K(1,1) | `bcheb4` K(2,2) | `bcheb` (ratio 10) K(2,2) |
  |---|---|---|---|---|
  | Cube-tet k=0 n=32, 1 / 8 threads | 0.76 / 0.65 s (28 its) | 0.75 / 0.60 s (28 / 27 its) | 1.04 / 0.46 s (24 its) | 0.97 / 0.44 s (22 its) |
  | Cube-tet k=1 n=16 | 0.61 / 0.66 s (33) | 0.64 / 0.62 s (33) | 0.75 / 0.31 s (26) | 0.65 / 0.29 s (22) |
  | Cube-tet k=2 n=16 | 2.04 / 1.86 s (33) | 2.04 / 1.84 s (33) | 2.39 / 1.01 s (32) | 2.12 / 0.88 s (28) |
  | Cube-cart-aniso100 n=64 | 0.47 / 0.44 s (9) | 0.47 / 0.50 s (9 / 11) | 0.49 / 0.34 s (7) | 0.66 / 0.46 s (9) |
  | Cube-cart (in-house) k=1 n=32 | 0.37 / 0.40 s (10) | 0.38 / 0.29 s (10) | 0.49 / 0.27 s (9) | 0.53 / 0.28 s (9) |

  - On 8 threads, the degree 2 is the fastest smoother of the 5 cases: against `hbgs`, -25% at k=0 on the tetrahedra,
    2x at k=1 and 1.8-2.1x at k=2, -30% on the anisotropic case (`bcheb4`), the same on the Cartesian k=1 mesh. On the
    GMSH tetrahedra at k >= 1, `hbgs` runs the sequential sweeps (more than 20% of the non-zeros between the chunks
    of the threads: 33 iterations, as fast on 8 threads as on 1); Chebyshev doesn't depend on the numbering.
  - On 1 thread, 1.0-1.4x slower than `bgs` (two products by `A` per smoothing at degree 2, where a Gauss-Seidel
    sweep reads the matrix once, with fewer iterations not enough to compensate).
  - Setup: +0.05-0.15 s (the Lanczos iterations, 10 products by `A` per level): 1 thread, k=2 0.17 -> 0.30 s,
    aniso100 1.11 -> 1.24 s.
  - Degree 1 (4th kind: Jacobi with omega = 4/(3 lambdaMax)): 41-52 iterations on the tetrahedra, never the fastest;
    degree 3: fewer iterations (19-24 on the tetrahedra, 7 on aniso100) but no faster than degree 2 (1 run each).
  - First kind, ratio: 30 (Adams et al. 2003) loses on the Cartesian meshes (aniso100 14 iterations, Cartesian k=1
    13, against 9 with 10), 3 on the tetrahedra (k=2: 34 against 28); 10 (PETSc's interval, `[0.1, 1.1]` x the
    estimate) is the default. The 4th kind, without parameter, is the best on aniso100 (7 iterations), the first kind
    (ratio 10) on the tetrahedra at k >= 1.

  Logs and scripts: `build/bench_cheb/` (`bench.sh`: all the variants, 1 run; `bench2.sh`: the table, second run).

  Then the library's default for a symmetric matrix (the user's decision, 2026-10-15): `bcheb4`, of degree 2
  (`Pre/PostSmoothingIterations` now default to -1, the smoother's own number: 2 for Chebyshev, 1 otherwise), on any
  number of threads: the same results whatever the number of threads, at the cost of the 1-thread solve (1.0-1.4x
  slower than `bgs` in the table). For a non-symmetric matrix (Chebyshev requires a symmetric one), `hbgs` on several
  threads and `bgs` on 1, as before. The program is unchanged (`-smoothers bgs,rbgs`, and `-s libuamg` passes the
  program's smoothers).

  In the client codes (2026-10-15, the user's request: the speedups on 8 threads), plugged in, one run each, the
  reference solvers in the same session; the old default (`hbgs`) by preloading the library of HEAD (`LD_PRELOAD`:
  the clients' RPATH precedes `LD_LIBRARY_PATH`), the new one (`bcheb4`, degree 2) the current library; checked: the
  preloaded library is the one loaded (`LD_DEBUG`), and a variant logging its setup showed `bcheb4` of degree 2 on all
  the levels in Disk++. Scripts, logs and tables: `build/bench_cheb/clients/`; Disk++'s logs in
  `~/code/diskpp/build/bench/logs_1015{,_hbgs}/` (its solver timer added for the run, then removed). L2 errors equal to
  the reference solvers' everywhere (HArDCore3D: identical digits; Disk++: as before, 1e-11 to 1e-6, 1e-4 on triangles
  8 k=2, the limit of FCG on its matrix symmetric up to rounding).
  - HArDCore3D `hho-diffusion -c 1 2` (wall "solving time": the blocks, the conversion, setup and solve), 8 threads,
    against BiCGSTAB at 1e-12 (best of 1 / 8 threads; it is sequential); polyhedral meshes: Voronoi `voro-16`
    (Voro-small-0, 4913 cells), prismatic duals `gdual_25x25x25` (Prysmatic-Cells-1, 9464 cells):

    | Case | BiCGSTAB | `hbgs` | `bcheb4` | speedup, `hbgs` / `bcheb4` | `bcheb4` vs `hbgs` |
    |---|---|---|---|---|---|
    | cubes 32^3 k=0 | 0.27 s (128 its) | 0.30 s (30) | 0.31 s (26) | 0.90x / 0.87x | 0.97x |
    | cubes 32^3 k=1 | 3.31 s (190) | 1.16 s (20) | 1.11 s (17) | 2.85x / 2.98x | 1.05x |
    | cubes 32^3 k=2 | 14.17 s (230) | 3.76 s (26) | 3.85 s (24) | 3.77x / 3.68x | 0.98x |
    | cubes 48^3 k=0 | 1.83 s (199) | 1.30 s (33) | 1.32 s (28) | 1.41x / 1.39x | 0.98x |
    | cubes 48^3 k=1 | 20.06 s (324) | 4.30 s (20) | 4.18 s (18) | 4.67x / 4.80x | 1.03x |
    | voro-16 k=0 | 0.15 s (84) | 0.20 s (22) | 0.15 s (19) | 0.75x / 1.00x | 1.33x |
    | voro-16 k=1 | 1.67 s (109) | 0.80 s (16) | 0.74 s (15) | 2.09x / 2.26x | 1.08x |
    | voro-16 k=2 | 7.70 s (137) | 2.80 s (21) | 2.36 s (19) | 2.75x / 3.26x | 1.19x |
    | gdual_25 k=0 | 0.10 s (129) | 0.18 s (33) | 0.14 s (35) | 0.56x / 0.71x | 1.29x |
    | gdual_25 k=1 | 1.47 s (173) | 0.78 s (31) | 0.79 s (32) | 1.88x / 1.86x | 0.99x |
    | gdual_25 k=2 | 6.26 s (206) | 2.17 s (35) | 2.25 s (37) | 2.88x / 2.78x | 0.96x |

    A tie on the cubes and the prismatic duals (within the noise; `hbgs` stays parallel on these numberings),
    -15% at k=2 on the Voronoi mesh; the gains at k=0 are on runs of 0.1-0.2 s (the client prints 2 digits).
  - Disk++ `poisson_solver` (the client's solver call: conversion, setup, solve; tolerance 1e-10), 8 threads, against
    MUMPS (best of 8 / 1 threads); not the Cartesian meshes (`poisson_tutorial`, which no longer has fhhos4):

    | Mesh | DoFs | MUMPS | `hbgs` | `bcheb4` | speedup, `hbgs` -> `bcheb4` | `bcheb4` vs `hbgs` |
    |---|---|---|---|---|---|---|
    | triangles 7 k=0 / 1 / 2 | 49k / 98k / 147k | 0.23 / 0.47 / 0.77 s | 0.11 / 0.47 / 0.79 s | 0.13 / 0.39 / 0.51 s | 1.97 / 0.99 / 0.98x -> 1.75 / 1.22 / 1.51x | 0.89 / 1.22 / 1.54x |
    | triangles 8 k=0 / 1 / 2 | 196k / 392k / 588k | 0.92 / 2.06 / 3.15 s | 0.48 / 1.68 / 3.19 s | 0.51 / 1.44 / 2.36 s | 1.90 / 1.23 / 0.99x -> 1.79 / 1.43 / 1.34x | 0.94 / 1.17 / 1.35x |
    | triangles 9 k=0 / 1 | 785k / 1.57M | 4.69 / 10.68 s | 2.23 / 7.42 s | 2.15 / 6.47 s | 2.10 / 1.44x -> 2.18 / 1.65x | 1.04 / 1.15x |
    | quadrangles 7 k=0 / 1 / 2 | 131k / 261k / 392k | 0.75 / 1.65 / 2.42 s | 0.33 / 0.96 / 1.78 s | 0.29 / 0.72 / 1.20 s | 2.30 / 1.73 / 1.36x -> 2.60 / 2.31 / 2.02x | 1.13 / 1.34 / 1.49x |
    | quadrangles 8 k=0 / 1 / 2 | 523k / 1.05M / 1.57M | 3.26 / 7.77 s / OOM | 1.35 / 3.97 / 7.32 s | 1.16 / 3.46 / 5.13 s | 2.41 / 1.96x -> 2.81 / 2.25x | 1.16 / 1.15 / 1.43x |
    | hexagons 6 k=0 / 1 / 2 | 49k / 98k / 147k | 0.34 / 0.80 / 1.46 s | 0.12 / 0.28 / 0.47 s | 0.08 / 0.30 / 0.43 s | 2.82 / 2.84 / 3.13x -> 4.36 / 2.66 / 3.37x | 1.54 / 0.94 / 1.08x |
    | hexagons 7 k=0 / 1 / 2 | 196k / 393k / 589k | 1.42 / 3.46 / 6.11 s | 0.56 / 1.01 / 2.28 s | 0.48 / 1.13 / 1.85 s | 2.55 / 3.42 / 2.68x -> 2.93 / 3.06 / 3.30x | 1.15 / 0.90 / 1.23x |
    | tetrahedra 3 k=0 / 1 / 2 | 6k / 17k / 35k | 0.03 / 0.08 / 0.31 s | 0.02 / 0.12 / 0.41 s | 0.02 / 0.10 / 0.20 s | 1.62 / 0.70 / 0.77x -> 1.30 / 0.84 / 1.56x | 0.80 / 1.21 / 2.02x |
    | tetrahedra 4 k=0 / 1 / 2 | 48k / 143k / 286k | 0.39 / 1.66 / 7.31 s | 0.29 / 1.31 / 3.61 s | 0.18 / 0.79 / 2.21 s | 1.35 / 1.27 / 2.03x -> 2.17 / 2.11 / 3.30x | 1.60 / 1.66 / 1.63x |
    | tetrahedra 5 k=0 / 1 | 387k / 1.16M | 5.14 s / not run | 1.79 / 11.78 s | 1.71 / 7.96 s | 2.88x -> 3.01x | 1.05 / 1.48x |

    `bcheb4` faster than `hbgs` in 23 of 28 cases: at k >= 1, 1.08-2.0x except the hexagons at k=1 (0.90-0.94x);
    at k=0, 0.80-1.6x (slower on triangles 7-8 and the 6k-DoF tetrahedra). The largest gains where `hbgs` runs the
    sequential sweeps (Disk++'s face numbering, see idea 6): tetrahedra 1.5-2.0x, quadrangles and triangles k=2
    1.35-1.5x. The tetrahedra 3 and 4 have the same iteration counts with both smoothers (34 / 44 / 38 / 52): checked,
    a coincidence (`bcheb4` logged on every level).

- **The inputs of the library read in place** (2026-10-19, the interface redesign: `CSRView`, `BorrowedSparseMatrix`,
  the copying helpers; see `README_library.md`). NGSolve's HDG through the Python module (`build-python/bench/`:
  `run_iface.sh`, `summary_iface.py`, `profile_extraction.py`; on AC power), U-AMG only, best of 2, old = HEAD (SciPy's
  slicing of `a.mat.CSR()` into the blocks, then the module's conversion to Eigen in the setup) vs new
  (`ExtractBlocksSym()` on NGSolve's arrays read in place: uint64 row pointers, int32 columns), interleaved.
  Same iterations, solutions bitwise identical (`test_ngsolve.py`). Extraction + setup, and U-AMG's total (extraction
  + setup + solve), 8 threads (1 thread):

  | Case | cells / face DoFs | extraction + setup | total |
  |---|---|---|---|
  | Square-tri k=1 | 92k / 276k | 0.44 -> 0.37 s (0.84 -> 0.69) | 0.78 -> 0.73 s (1.55 -> 1.39) |
  | Square-tri k=1 | 370k / 1.1M | 2.28 -> 1.79 s (4.02 -> 3.44) | 4.05 -> 3.59 s (7.51 -> 6.97) |
  | Square-tri k=2 | 92k / 415k | 1.22 -> 0.71 s (1.77 -> 1.39) | 1.87 -> 1.38 s (3.05 -> 2.68) |
  | Square-tri k=2 | 189k / 848k | 2.44 -> 1.50 s (4.53 -> 3.16) | 3.86 -> 3.05 s (7.43 -> 6.13) |
  | Cube-tet k=1 | 25k / 147k | 0.31 -> 0.19 s (0.50 -> 0.41) | 0.72 -> 0.62 s (1.29 -> 1.22) |
  | Cube-tet k=1 | 69k / 400k | 1.16 -> 0.61 s (1.74 -> 1.41) | 2.33 -> 1.82 s (4.24 -> 3.99) |
  | Cube-tet k=2 | 9k / 103k | 0.43 -> 0.21 s (0.65 -> 0.47) | 0.92 -> 0.75 s (1.74 -> 1.60) |
  | Cube-tet k=2 | 27k / 313k | 1.46 -> 0.70 s (2.21 -> 1.92) | 3.04 -> 2.30 s (5.55 -> 5.20) |

  The total, the solves included: -6 to -26% (8 threads), -5 to -17% (1 thread). The cost of the interface in it:
  26-43% -> 11-21% on 8 threads, 15-31% -> 8-16% on 1 thread, of which the script's conversion of NGSolve's
  `FreeDofs()` to NumPy (an element by element copy, 0.09-0.31 s, in both versions) and the library's
  `ExtractBlocksSym()`, 0.17-0.32 s on 8 threads, 0.42-0.64 s on 1, for 28-40M non-zeros (vs SciPy's slicing
  0.5-0.9 s and the conversion to Eigen 0.25-0.6 s). The first runs of each case, old before new, gave the new solves
  2-10% slower: the order of the runs (new first: the same times).

- **Coarsening prolongation without cell values, `HarmonicExtensionOrInject`** (2026-10-22, the user's question: remove
  the interpolations of 1 with a prolongation that converts no cell value into face values; `-coarsening-prolong 10`,
  `Prolongation::HarmonicExtension` in the library, its default since the same day (the user's decision); the program
  keeps P_F, the papers'). On the removed faces of an
  aggregate, the local solve of their rows of S, the kept faces injected: the paper's Q_F^smooth (or P_F) with
  omega = 1 (one removed face per pairwise aggregate: its block Jacobi row with omega = 1 is the exact local solve;
  several removed faces, e.g. polygons sharing several faces: a dense LU). It skips Theta per aggregate (A_TcFc with the
  averages, the factorization of A_TcTc, its solves), the coarse A_TT (not computed nor kept for the next pass), the
  rescaling of A_TT and its extraction on the p-levels. The cells' interpolation of 1 still rescales A_TF for the
  couplings: the same aggregates as P_F. Logs and scripts: `build/bench_harmonic/` (`table_program.py`,
  `table_clients.py`); the clients through the library, recompiled (the new member of `fhhos4::Solver`), with a
  temporary switch (backed up and restored, `backup/`). Plugged in.
  - The program (FCG + U-AMG, best of 3, iterations P_F -> new, setup 1 / 8 threads): Cube-tet k=0 n=32 28 -> 28,
    -5% / -1% (orthonormal bases: -2% / -8%); Cube-tet k=1 n=16 33 -> 33, -3% / -7%; k=2 n=16 33 -> 33, 0% / -3%; k=2
    `-hp-cs h` 35 -> 34, 2.32 -> 2.24 s / 0.76 -> 0.72 s (-4% / -5%); Square-tri k=0 n=256 24 -> 23, -7% / +1%;
    Cube-tet-aniso20 n=16 62 -> 59, -7% / -4%; Kellogg graded n=16 k=0, 1 (default and orthonormal bases) 19 -> 18,
    14 -> 15, 21 -> 21, 17 -> 17; but Cube-cart-aniso100 n=32 9 -> 11 (total +1% / +4%) and Heterog1e8 n=256 22 -> 28
    (total +8% / +15%). Iterations only (8 threads): Heterog n=128 1e2 / 1e4 / 1e8 19 -> 20, 23 -> 21, 24 -> 21;
    n=256 1e2 / 1e4 / 1e6 22 -> 22, 22 -> 23, 22 -> 26; k=1 n=128 1e8 17 -> 19; Cube-cart k=0 aniso 100 n=16 9 -> 10,
    aniso 10 / 1000 n=32 11 -> 11, 12 -> 11; k=1 aniso 100 n=16 16 -> 16.
  - HArDCore3D 32^3 (orthonormal bases), setup 1 / 8 threads: hho-diffusion k=0 26 -> 26 its, -10% / -5%; k=1
    17 -> 17, -1% / +6%; hho-diff-advec-reac diffusion-dominated k=0 29 -> 29 (8 threads 32 -> 31), -3% / -8%, k=1
    23 -> 22, -6% / -1%; convection-dominated k=0 4 -> 3, k=1 4 -> 4.
  - Disk++ (phi_0 = 1), setup 1 / 8 threads: triangles level 8 k=0 26 -> 30, -11% / -13%; k=1, 2 22, 25 its unchanged,
    -2..-8%; quadrangles level 7 19 -> 20, 14 -> 15, 17 -> 17; hexagons level 6 15, 12, 15 unchanged; tetrahedra
    level 3 27, 34, 44 unchanged, level 4 k=0 38 -> 35, k=1 40 -> 40. Setup between -28% and +9% (mostly -2..-13%),
    setup + solve between -18% and +16%, mostly within 5%.
  - The cells' interpolation of 1 replaced by ones (HArDCore3D, its orthonormal cell bases; P_F -> the new one, true c
    in parentheses): on its uniform cubes, P_F 26 -> 59 (k=0), 17 -> 33 (k=1), advection 29 -> 60, 23 -> 39 (its trace
    Pi needs c_F/c_T), the new one unchanged (one size of cell: the couplings are only scaled). On cells of different
    sizes (1 thread): Voronoi voro-16 k=0 32 (19) vs 22 (19), k=1 18 (15) vs 15 (15); Tetgen cube.6 k=0 49 (43) vs 45
    (41), k=1 55 (49) vs 49 (49); random hexahedra gcube.3 k=0 61 (48) vs 46 (44). The toy system of the Python test
    (n=64) with random cell factors 10^U(-a, a), a = 0.5 / 1 / 2: P_F 59 / 108 / 153 (24), the new one 24 / 26 / 31
    (24). The new prolongation doesn't need the cells' interpolation of 1; the aggregation does a little (the couplings
    read A_TF, scaled by the cell bases): 0-4 more iterations at k=0, none at k >= 1 here.
  Setup: -0..-16% in most cases (Theta was a small part of the flat passes: 1x1 blocks at degree 0); iterations: the
  same within 1-2 in most cases, up to +6 (heterogeneous, n=256) or -3 in others.
  - Then the rows of S on the removed faces added directly into the local system, from the local matrices of their
    cells (rounding-level differences allowed: no merge of the rows of S, which sorts the faces of the two cells for
    the sums of P_F in the order of the global products). The setup profile (instrumented copy of `src/` and the
    harness `build/bench_mf/harness` on the dumps of `build/local-galerkin/dump`, 1 thread; P_F -> the new one): Cube-tet
    k=0 n=32 1.16 -> 0.99 s (the per-aggregate loop 0.36 -> 0.23 s); k=2 n=16 `p_h` 0.204 -> 0.162 s; k=2 `-hp-cs h`
    2.50 -> 2.25 s. Without Theta, the per-aggregate loop is dominated by Q_T^T A_T_F, A_T_Fc and the gathering of
    the aggregates' data. The program (best of 3, `build/bench_harmonic/program2`), setup 1 / 8 threads, the same
    iterations as above: Cube-tet k=0 n=32 1.050 -> 0.939 s (-11%) / -6%; k=1 n=16 -10% / -9%; k=2 n=16 (8) -5%;
    `-hp-cs h` -3% / -7%; Square-tri k=0 n=256 -17% / -8%; Cube-cart-aniso100 -11% / -5%; Heterog1e8 -13% / -2%;
    Kellogg graded k=1 orthonormal -21% (1 thread).

- **Transfers by the prolongations of the passes, P not chained** (2026-10-22, the user's request: "Let's do it now";
  `UncondensedLevel::KeepPassProlongations`, `PassProlongationsMinFaceBlockSize`). The levels built by the flat passes
  on one process keep the prolongations of their passes, P_1 ... P_n, instead of their product P (a
  `SparseMatrixOps::Multiply()` per pass), and apply them one after the other: P_1 (P_2 (... P_n e)) for the
  prolongation, R_n (... (R_1 r)) for the restriction, with R_i = P_i^T stored (the parallel transpose; the scatter
  P_i^T r was measured slower) and the intermediate vectors kept by the level. The Galerkin products are unchanged (the
  same operators, bit for bit), the transfers equal to rounding (`CoarseningPassTest`), the papers' iteration counts
  unchanged. The harness on the dumps (`build/bench_mf/run_transfers.sh`, `table_transfers.py`; best of 2; P / the
  passes; the multigrid alone as the solver, to 1e-8, so many transfers):

  | System | Threads | Setup (s) | 100 transfers (s) | Solve (s) | Peak memory (GB) |
  |---|---|---|---|---|---|
  | Cube-tet k=0 n=32, P_F | 1 | 1.135 / 1.017 (-10%) | 0.636 / 0.809 (+27%) | 2.40 / 2.70 (+13%) | 0.23 / 0.20 |
  | Cube-tet k=0 n=32, P_F | 8 | 0.376 / 0.350 (-7%) | 0.202 / 0.326 (+62%) | 1.90 / 2.00 (+5%) | 0.25 / 0.23 |
  | Cube-tet k=0 n=32, new prolongation | 1 | 1.045 / 0.922 (-12%) | 0.611 / 0.854 (+40%) | 2.30 / 2.50 (+9%) | 0.23 / 0.20 |
  | Cube-tet k=0 n=32, new prolongation | 8 | 0.370 / 0.357 (-3%) | 0.190 / 0.319 (+68%) | 1.80 / 2.00 (+11%) | 0.24 / 0.23 |
  | Cube-tet k=2 n=16 `p_h`, new prolongation | 1 | 0.175 / 0.151 (-14%) | 0.080 / 0.104 (+30%) | 8.20 / 8.20 | 0.40 / 0.40 |
  | Cube-tet k=2 n=16 `p_h`, new prolongation | 8 | 0.073 / 0.071 (-3%) | 0.038 / 0.059 (+55%) | 7.10 / 7.30 (+3%) | 0.40 / 0.40 |
  | Cube-tet k=2 n=16 `-hp-cs h`, P_F | 1 | 2.563 / 1.730 (-32%) | 1.592 / 1.153 (-28%) | 15.9 / 15.0 (-6%) | 0.95 / 0.81 |
  | Cube-tet k=2 n=16 `-hp-cs h`, P_F | 8 | 0.862 / 0.540 (-37%) | 0.706 / 0.500 (-29%) | 13.2 / 12.7 (-4%) | 1.06 / 0.88 |
  | Cube-tet k=2 n=16 `-hp-cs h`, new prolongation | 1 | 2.232 / 1.460 (-35%) | 1.618 / 1.198 (-26%) | 16.0 / 15.3 (-4%) | 0.93 / 0.82 |
  | Cube-tet k=2 n=16 `-hp-cs h`, new prolongation | 8 | 0.848 / 0.487 (-43%) | 0.710 / 0.508 (-28%) | 13.5 / 13.1 (-3%) | 1.07 / 0.85 |

  With blocks (6 DoFs per face), P has 78% more non-zeros than the factors (9.6M vs 5.4M) and its product costs a third
  of the setup: everything gains. At degree 0, P has only 29% more (2.11M vs 1.64M), and the factors have 570k rows,
  many of one non-zero, against 318k for P (the restriction: 327k against 57k): the transfers lose more than the setup
  gains, in an iterative solve. Hence the factors from blocks of 2 DoFs only (`PassProlongationsMinFaceBlockSize`): at
  degree 0, all the h-levels of the default p-then-h coarsening, P as before (next idea 0).
  The program, Cube-tet k=2 n=16 `-hp-cs h` (`build/bench_harmonic/program3` against `program2`, the same day), setup
  1 / 8 threads, P_F: 2.28 -> 1.57 s (-31%) / 0.75 -> 0.51 s (-33%); the new prolongation: 2.20 -> 1.47 s (-33%) /
  0.70 -> 0.46 s (-34%); the solve -1..-4%; the same iterations (35, 34).

- **Block CSR kernels for the faces of Q^k in 3D** (2026-10-23, with the polynomial space Q, `PolynomialSpace::Q`):
  `DispatchBlockSize()` instances for blocks of 9 and 16 DoFs (Q^2 and Q^3 on quadrilateral faces; 4, Q^1, existed).
  NGSolve's HDG on mapped hexahedra through the adapter (`~/code/fhhos4-ngsolve/bench/bench_q_dispatch.py`), the
  library's defaults (mixed precision, block CSR), 8 threads, best of 3 interleaved, against the run-time sizes: 16^3
  cells k=2 (11520 faces, 26 iterations) 13.65 -> 12.42 ms per iteration (-9%), 10^3 cells k=3 (2700 faces, 20
  iterations) 9.81 -> 8.99 ms (-8%); the same iterations, the setup unchanged. The whole iteration: the passes of the
  fine level gain more (the coarse levels and FCG's product in double are unchanged).

- **The clients on the uncondensed interface** (2026-10-24, the user's request before dropping the condensed setups:
  "not build the condensed matrix, nor recompute the cell unknowns"; the client code uncommitted there). HArDCore3D
  (`hho-diffusion`, `hho-diff-advec-reac`): no local condensation (LU, Schur complement, triplets of `GlobMat` and
  `ScBeMat`) in the assembly, which builds `A_TT`, `A_TF` (`A_FT`) and `A_FF` in full (the library's condensation
  completes the rows of a lower-only `A_FF`, slower) in parallel, by blocks of rows; the Dirichlet lifting on the
  uncondensed right-hand side; the cell unknowns from `Solve(b_T, b_F, x_T, x_F)`. Disk++ (`poisson_solver`): `A_FF`
  and `b_F` in its `LHS` and `RHS`, no `static_condensation()` per cell, and no expansion loop (which recomputed every
  element contribution to decondense). The same iterations (Disk++ tetrahedra 4 k=1: 40 -> 41), the same errors (to
  the tolerance), also with non-homogeneous Dirichlet data. `build/bench_iface1/` (`before/`: the clients on the
  condensed interface, the same library), plugged in, one run each:

  | Case | Wall 1 thread (s) | Wall 8 threads (s) | Peak memory (GB) |
  |---|---|---|---|
  | HArDCore3D diffusion 32^3 k=1 | 19.4 / 19.4 | 6.15 / 5.32 (-13%) | 1.31 / 0.98 |
  | HArDCore3D diffusion 32^3 k=2 | 109 / 105 (-4%) | 27.2 / 24.2 (-11%) | 4.36 / 2.86 |
  | HArDCore3D advection 32^3 k=1 | 17.9 / 16.0 (-11%) | 7.62 / 6.60 (-13%) | 1.22 / 1.01 |
  | HArDCore3D advection 32^3 k=2 | 75.9 / 68.3 (-10%) | 32.1 / 27.0 (-16%) | 3.63 / 2.69 |
  | Disk++ quadrangles 7 k=2 | 13.0 / 11.0 (-15%) | 12.8 / 10.3 (-19%) | 0.81 / 0.88 |
  | Disk++ hexagons 7 k=2 | 36.5 / 28.8 (-21%) | 32.4 / 29.2 (-10%) | 2.02 / 1.80 |
  | Disk++ tetrahedra 4 k=1 | 6.36 / 4.94 (-22%) | 5.88 / 4.86 (-17%) | 0.33 / 0.32 |
  | Disk++ tetrahedra 4 k=2 | 15.6 / 13.2 (-16%) | 14.1 / 11.6 (-18%) | 0.87 / 1.07 |

  HArDCore3D at k=0: unchanged. Disk++, all 10 cases (2D levels 7-8, tetrahedra 4-5, k=0-2): -13..-22% (1 thread),
  -10..-22% (8 threads); its solve + expansion 2-5x faster (tetrahedra 4 k=2 8 threads: 4.00 -> 1.62 s). Memory: the
  clients' condensed matrices (and HArDCore3D's copies of them) are gone, but the library now holds `A` next to the
  client's `A_FF` during the setup: Disk++ +4..+22% where the face matrices dominate (tetrahedra k=2), -10% on
  hexagons. The condensation is now in the library's setup, slower than the clients' local condensation: 1 thread,
  Disk++ k=2 +0.7..+1.2 s (tetrahedra 4: 0.35 -> 1.26 s), HArDCore3D 32^3 +0.4 s (k=1) / +2 s (k=2); 8 threads +0.1..
  +0.35 s (Disk++); profiled and reduced the same day (next entry).
  HArDCore3D rewritten the same day (the user: "too involved"; reuse the local blocks): the uncondensed blocks in place
  of the condensed ones in upstream's own assembly (`MatF`, `invATT_ATF`, `cell_source`, `ScRHS` -> `GlobMat`, `ScBeMat`,
  `GlobRHS`, `ScRHS` by its triplets), `A_TT` and `A_FT` by triplets in `solve()`: 75 / 71 lines instead of 170 / 213,
  the same results. 32^3, against the condensed integration (`build/bench_iface1/bench3`, with the next entry):
  diffusion k=1 / k=2 wall 1 thread 19.8 / 110 -> 19.9 / 112 s, 8 threads 7.06 / 29.5 -> 6.41 / 29.3 s; advection
  18.3 / 77.5 -> 18.5 / 80.5 s, 7.80 / 33.2 -> 8.21 / 36.4 s; peak memory +11..+23% (diffusion k=2 4.36 -> 4.81 GB):
  the client keeps its triplet assembly, `GlobMat`, its copy `A` and `ScBeMat`, the library adds its `A` and `W`. The
  gains of the table above came from the parallel builders of the blocks, without `GlobMat`, `ScBeMat`, triplets.
  2026-10-25, the final client code (the user: dedicated block matrices, not the condensed system's variables; the
  clients' macros only around what needs the library): HArDCore3D assembles `A_TT`, `A_TF` (`A_FT`), `A_FF` directly
  on the unknowns, the columns of the Dirichlet faces in `A_TD`, `A_FD` (moved to the right-hand sides in `solve()`),
  its triplets from the stored local matrices in its sequential loop (reserved; diffusion: released once merged);
  Disk++ assembles `ATT`, `ATF`, `AFF`, `RHS_T`, `RHS_F` in its assembler. The same iterations and errors. Re-measured
  against the condensed integration of 2026-10-24 rebuilt with the current library (`build/bench_condensed/`:
  `bench_h3d.sh`, `bench_diskpp.sh`, `summary.py`; one run each, wall time end to end, condensed / uncondensed):

  | Case | Wall 1 thread (s) | Wall 8 threads (s) | Peak memory (GB) |
  |---|---|---|---|
  | HArDCore3D diffusion 32^3 k=1 | 20.1 / 19.5 (-3%) | 6.57 / 6.38 (-3%) | 1.25 / 0.94 |
  | HArDCore3D diffusion 32^3 k=2 | 115 / 107 (-7%) | 28.5 / 26.4 (-7%) | 4.16 / 2.71 |
  | HArDCore3D advection 32^3 k=1 | 18.2 / 17.0 (-6%) | 8.09 / 8.16 (+1%) | 1.16 / 1.07 |
  | HArDCore3D advection 32^3 k=2 | 78.2 / 72.5 (-7%) | 35.2 / 33.1 (-6%) | 3.46 / 3.25 |
  | Disk++ quadrangles 7 k=2 | 13.7 / 11.4 (-17%) | 13.0 / 10.4 (-20%) | 0.79 / 0.85 |
  | Disk++ hexagons 7 k=2 | 34.0 / 29.4 (-13%) | 33.0 / 27.7 (-16%) | 1.86 / 1.74 |
  | Disk++ tetrahedra 4 k=1 | 6.22 / 5.03 (-19%) | 5.83 / 4.71 (-19%) | 0.32 / 0.31 |
  | Disk++ tetrahedra 4 k=2 | 15.4 / 13.1 (-15%) | 14.3 / 11.7 (-18%) | 0.84 / 0.99 |

  HArDCore3D k=0: -1..+8% (2.4-4.9 s runs, noise). Disk++, all 10 cases: -13..-33% (1 thread), -16..-24% (8 threads).
  A first version of this client code (the blocks on all the faces, restricted by Eigen slices in `solve()`, the
  triplets per cell then merged, not reserved) exceeded 4.5 GB on diffusion k=2 (stopped by the watchdog): the
  triplets held twice, vectors grown without `reserve()`, the full and restricted matrices together.

- **Static condensation by cells: the products of a cell gathered** (2026-10-24, the user: "it's not normal that our
  condensation costs more than the clients'"). `StaticCondensation::AddProduct()`, which computes the rows of
  `A = A_FF - A_FT W`: the products of a row accumulated one coefficient at a time in a scattered vector
  (`p[cellPos[j]] += w[j] * a`: 3 ns per multiply-add) -> per cell of the row, its columns gathered into a dense
  vector, its rows of `W` added there, then scattered back: the same sums in the same order, bit for bit
  (`StaticCondensationTest`, and against the former code in `build/bench_cond/cond.cpp`). `A_FF` read from its lower
  part: only its strictly lower part transposed (`SparseMatrixOps::TransposeIf()`), instead of all of it (the clients
  give it in full). The harness `build/bench_cond/cond` (HArDCore3D's structure: Cartesian hexahedra, 6 faces per cell,
  random SPD local matrices), 24^3 k=2 (238,464 rows, 15.1M non-zeros), `CondensedMatrix()`, 1 / 8 threads: `A_FF`
  in full 0.55 -> 0.24 s / 0.080 -> 0.048 s; lower part 0.78-0.86 -> 0.41-0.44 s / 0.165 -> 0.112 s; a client's
  local Schur complements 0.15-0.21 s / 0.02-0.045 s. Disk++, the library's setup from the blocks, 1 / 8 threads:
  tetrahedra 4 k=2 1.26 -> 0.87 s / 0.40 -> 0.33 s, quadrangles 7 k=2 1.11 -> 0.92 s / 0.39 -> 0.35 s (from `A`:
  0.28 / 0.13 s and 0.47 / 0.19 s). Breakdown after (Disk++ tetrahedra 4 k=2, 1 thread): transpose of `A_TF` 0.05 s,
  factorizations and `W` 0.12 s, strictly lower transpose 0.09 s, sizes 0.035 s, values 0.27 s, against 0.33 s saved
  by Disk++ without its local condensation. Tried, no gain (within the noise, 3 interleaved runs): the merge of the
  sorted columns instead of the position array, no integer division per coefficient, the sums in registers by blocks
  of 4 columns, the rows ordered by their first cell (`W` reused across faces), software prefetch of `W`. What
  remains is memory traffic (~1 GB at 24^3 k=2: `A_FF` read, `A` written as a new matrix, `W` read once per face of
  each cell). Further steps would change the interface: read a full symmetric `A_FF` as such (no transpose, -0.1 s),
  or let the library overwrite `A_FF` with `A` (no second face matrix: also the peak memory).

- **The discretization inferred from the blocks** (2026-11-14, ADR-0023; Release, on AC power): its cost, the analysis
  of the stored entries of `A_TT` and `A_TF` (`DiscretizationInference.h`) when `Dimension` or a degree is not set.
  HArDCore3D's `hho-diffusion`, gcube 32^3, k = l = 1, 2, 8 threads, patched for the measurement (reverted; scripts in
  `build/bench_inference/`, PETSc's in `build-python-petsc/bench_inference/`): `SetupSym()` with `Dimension` and the
  degrees set (the space from the sizes) against only `VectorComponents` set, interleaved, best of 3; the analysis alone
  timed in the client on its blocks (best of 5 in each run). The analysis alone, by version (in parentheses, of the
  setup: 0.30 s at k=1, 0.78-0.89 s at k=2):

  | Version | k=1 | k=2 |
  |---|---|---|
  | `std::gcd()` at each boundary of the runs, sequential | 3.6 ms (1.2%) | 4.4-9.8 ms (0.5-1.1%) |
  | a boundary that is a multiple of the GCD so far: a remainder, no `gcd()` | 0.72-0.83 ms (0.25%) | 3.5-5.9 ms (0.4-0.7%) |
  | the cells in parallel (OpenMP, 8 threads): the final version | 0.08-0.27 ms (0.05%) | 0.17-0.64 ms (0.05%) |

  The first version spent ~13 `gcd()` of ~100 cycles per cell; the second is bound by the latency of the strided reads
  at k=2 (one first row per cell, every 1440 bytes of `A_TF`'s 47 MB), which the threads overlap. End to end, the setups
  with and without the inference are within the noise: k=1 0.318 / 0.307 s, k=2 0.780 / 0.750 s (set / inferred, best
  of 3). Several processes, the PETSc preconditioner (its copy of the header compiled without OpenMP: sequential on each
  process), `examples/petsc_preconditioner.cpp`'s HHO (2D, 512 x 512 squares, k = l = 2), 3 processes x 2 threads:
  `KSPSetUp()` 2.34 / 2.44 s (the options given / only `-pc_fhhos4_vector_components 1`, best of 3: within the noise,
  2.34-2.76 s), the analysis alone as the preconditioner does it (the diagonal parts, the gather; the slowest process,
  best of 5) 6.8-7.3 ms (0.3%).

- **The vectors of the solve allocated at the setup** (2026-11-21, the user's request: "allocate the vectors once in
  the setup", "think large size"; see `docs/uamg.md`, "Vectors of the solve"). The cycle allocated, at each visit of a
  level, its residual, restriction, coarse correction, the K-cycle's vectors and P e; FCG z, A z and its new direction;
  the smoothers their residual and A x. Below 32 MB, glibc reuses the freed blocks (no page fault after the second
  iteration); above, each allocation is fresh memory (`mmap`), its page faults at each use: more than 4M unknowns per
  process in double. Emulated on Cube-tet k=0 n=32 (318k faces) with `MALLOC_MMAP_THRESHOLD_=131072` (every vector
  above 128 KB fresh), `-s fcglibuamg`, 8 threads, plugged in, medians of 5 interleaved runs, the same 24 iterations:

  | | setup before / after | solve before / after | page faults of the run |
  |---|---|---|---|
  | as it is (vectors < 32 MB) | 0.554 / 0.574 s | 0.533 / 0.535 s | 263k / 266k |
  | every vector fresh (a large problem) | 0.836 / 0.811 s | 0.864 / 0.558 s (x0.65) | 522k / 432k |

  Page faults per FCG iteration after: 5.1k, 1.2k (the first writes of the vectors and of the directions), then 0
  (vectors < 32 MB) or 12-48 (every vector fresh: the coarse solver's solution and temporaries, on the coarsest level).
  A first version allocated the vectors at their first use and passed them between owners by Eigen's swaps (the
  smoother's residual to the level, the multigrid's A x to FCG...): more distinct vectors, hence +36 ms of first writes
  in the first 5 iterations (+3.6% of the solve as it is, the same 18.0 ms per iteration after). The setup's own
  allocations: see "The setup's arrays" below (the -37% of the setup measured here with every block above 128 KB fresh
  overstated it: +26% on a problem 30x larger, half of it the setup's results).

- **The setup's arrays** (2026-11-21, the user's request: "Do the setup's own arrays. Which ones can you reuse?").
  The allocations of the library's setup logged by an `LD_PRELOAD` wrapper of malloc (blocks >= 128 KB, their stacks
  resolved on a copy of the library built with `-g`), Cube-tet k=0 n=32, `-s fcglibuamg`, 8 threads. In blocks of at
  least 1 MB (those above glibc's 32 MB, fresh at each allocation, on a problem 30x larger), the setup allocates
  465 MB: 168 MB kept (P, R = P^T, the operators, the condensed matrix, the solve's vectors, the smoothers' data) and
  297 MB of temporaries: the arrays of the coarsening passes (~110 MB: neighbours and couplings, cells of the faces,
  traces, aggregation, coarse faces, removed rows of P, the per-thread positions of `ComputeProlongation()`), the
  local matrices (50 MB, already allocated once for the setup), the chained products of the passes' prolongations
  (33 MB), the passes' P and coarse blocks (29 MB), per-thread position arrays (~40 MB), the Lanczos vectors (10 MB).
  Below 1 MB, ~140 MB of chunks of `SparseMatrixOps::BuildByRows()` (vectors grown by doubling, then copied into the
  matrix). The chained products cannot reuse an earlier storage: they grow at each pass (8.5, 12.5, 16.9 MB of values
  on the first level).

  The cost of fresh memory on a problem 30x larger, emulated by glibc's thresholds scaled by 1/30
  (`MALLOC_MMAP_THRESHOLD_=1048576 MALLOC_TRIM_THRESHOLD_=2097152`: 32 MB -> 1 MB, its trim 64 MB -> 2 MB), medians of
  5 interleaved runs, 8 threads, plugged in: setup 0.756 s against 0.598 s with glibc keeping its memory (+26%), 372k
  against 225k page faults; about half the extra faults are the first writes of the kept results (unavoidable).

  Tried, not kept: one `CoarseningPass` for all the passes, the work arrays of its steps as members (`Restart()`),
  first for the whole setup, then per level: on a large problem 372k -> 359k faults (-3.6%), setup 0.756 -> 0.751 s
  (noise); peak memory +4.5% as is (950 -> 992 MB) and +7% on a large problem (907 -> 974 MB). On a problem really
  3.4x larger (n=48, the thresholds scaled to the same size, 3 interleaved runs): setup 2.254 -> 2.216 s (-1.7%),
  faults 1.17M -> 1.14M, peak memory 2.85 -> 3.04 GB (+6.6%); fresh memory costs the setup +18% there (1.912 s with
  glibc keeping its memory). Why the peak: the resident memory at each large allocation (`/proc/self/statm` in the
  wrapper) shows the setup's peak at its end without the reuse (941 MB, when the local matrices are freed), but ~50 MB
  more during the fine level's passes 2-4 with it: each pass writes in the arrays of the first one, whose pages stay
  resident although it uses a part of them (before, each pass freed its arrays and the next allocated smaller ones);
  the fine level's last pass, where the chained products are the largest, became the peak (1001 MB). Again with the
  chaining from the coarse side (below, which removes those products from the passes): peak memory still +3% at n=48
  (2787 -> 2871 MB), setup -1.5% (2.196 -> 2.163 s). Giving back the pages beyond the arrays' sizes (`madvise`) was
  ruled out by the user: low-level code for that gain. Not tried:
  reusing the storage of P and of the coarse blocks of the passes (~10% of the temporaries, and the levels keep the
  last ones: a larger reused storage would hold its memory for the solver's lifetime).

  Kept: (1) `ThreadLocal`'s values constructed by their threads, in parallel (`Parallelism.h`). The per-thread
  position arrays of the size of a matrix (`SparseMatrixOps::Multiply()`, `LocalMatrices::Decompose()`,
  `StaticCondensation`), filled with -1, were written by the calling thread for all the threads (nThreads x n): their
  10 constructions of the setup take 19.8 -> 1.3 ms on 8 threads (19.1 -> 4.1 ms on a large problem), 3.6 -> 0.7 ms on
  4 threads, 0.2 ms on 1 (a timer around the constructor, removed). The cost grew with the threads, and the pages now
  land on the NUMA node of the thread that uses them. (2) The Chebyshev smoothers estimate lambda_max in their work
  vectors (3 vectors fewer per smoother). Bit-identical results. The whole setup on 8 threads, before / after (medians
  of 5 interleaved runs): 0.600 / 0.614 s as is, 0.723 / 0.697 s on a large problem, 0.583 / 0.556 s with glibc
  keeping its memory: the noise (~30 ms) hides the 15-18 ms, which grow with the threads (the cluster's 32 cores: not
  measured). Peak memory +0.4% as is (949 -> 953 MB), +0.7% on a large problem (907 -> 914 MB): the threads' arrays
  in their own malloc arenas.

- **The prolongations of the passes chained from the coarse side** (2026-11-21, `UncondensedLevel::
  ChainFromCoarseSide()`): at degree 0 the level's P was chained from the fine side, ((P_1 P_2) P_3) P_4, each product
  with the rows of the fine faces and growing (8.5, 12.5, 16.9 MB of values on the first level of k=0 n=32); now
  P_1 (P_2 (P_3 P_4)): one product with the fine rows, the others with those of the coarser passes. Also on several
  processes and in the mesh passes (the reference of `CoarseningPassTest`, bit-identical to the flat passes again).
  Cube-tet k=0, `-s fcglibuamg`, plugged in, medians of interleaved runs, the chaining timed alone (a timer around it,
  removed):

  | | chaining, before / after | setup, before / after |
  |---|---|---|
  | n=32, 8 threads (5 runs) | 85.7 / 42.0 ms (x0.49) | 0.623 / 0.550 s |
  | n=32, 8 threads, large problem (glibc's thresholds / 30) | 88.6 / 59.9 ms (x0.68) | 0.688 / 0.704 s |
  | n=32, 1 thread (3 runs) | 136.5 / 103.1 ms (x0.76) | 1.281 / 1.254 s |
  | n=48, 8 threads, large problem (3 runs) | 305.6 / 168.9 ms (x0.55) | 2.251 / 2.196 s |

  The setups' differences are within their noise, except the chaining's share (-7% of the setup at n=32 on 8 threads,
  -6% at n=48). The same iterations (24 at n=32, 25 at n=48), peak memory unchanged; `solutions.sh` 50 `DIFF` (the
  rounding), 28 `OK`, no `ITERATIONS-DIFF`; `ctest` 402/402.

- **OpenMP scaling of the library's setup and solve** (2026-11-21, the user's request: "make the setup and the solve of
  the library's path scale with threads"; why: on the cluster, 1 process x 32 threads 6.4 times faster than 1 x 1
  against 18 for 32 x 1, see "Distributed memory"). Measured on Cube-tet k=0 n=48 (1.07M faces, 527k cells, 25
  iterations), `-s fcglibuamg`, glibc's thresholds of a problem ~30x n=32 (`MALLOC_MMAP_THRESHOLD_=3774873
  MALLOC_TRIM_THRESHOLD_=7549747`: every block above 3.6 MB fresh memory, as the blocks above 32 MB of a large
  problem), plugged in: at n=32 a vector is 2.5 MB and FCG's fit in the 16 MB L3, which hides the cost of the vector
  operations. Timers of `Prof.h` in a copy of the sources (`build/prof_omp2/`, the variants by `LD_PRELOAD` of their
  library, `runs/ab.sh`, `runs/summary.py`), with the page faults of the calling thread beside the process's
  (`getrusage(RUSAGE_THREAD)`): a step whose faults are all the calling thread's writes its fresh memory sequentially.
  The laptop's limits (`build/prof_omp2/micro/`, 1 / 8 threads): first writes of fresh memory 1.68 / 7.53 GB/s (x4.5
  faster on 8 threads), then 9.6 / 18.8 GB/s; streaming read 10.1 / 36.9 GB/s (x3.65); random gather over 512 MB
  95 / 333 M/s (x3.5): a step bound by the memory gains at most ~3.5x on 8 threads here.

  Changed (the results: the dot products reordered, nothing else; independent of the number of threads, as before):
  1. **The setup's large arrays first written by the threads together** (`UninitializedVector`, `ParallelAssign()`,
     `Parallelism.h`): `vector<T>(n)`, `assign()` and `resize()` zero-fill on the calling thread, i.e. take all the
     page faults of a fresh array there. Converted: the arrays of `CoarseningPass` (`Build()`, `Aggregate()`,
     `CollapseInterfaces()`, `ComputeProlongation()`), `IndexLists` (the sizes computed in parallel too),
     `LocalMatrices::Allocate()`, the condensation's factors. The calling thread's faults in the setup, 8 threads
     (medians): 133k (521 MB) -> 42k (166 MB), of which those beyond its share of the parallel loops (its faults minus
     1/8 of the process's: the sequential first writes) 361 -> 18 MB; the process's 329k -> 304k (item 2).
  2. **The prolongations of the passes in deques** (`chainedPassP`, `_passP`): Eigen's `SparseMatrix` move constructor
     is not `noexcept`, so `vector<SparseMatrix>::push_back()` copied the earlier passes' P at each reallocation
     (sequentially, into fresh memory): ~75 ms of the setup on 8 threads (the passes' untimed rest, 99 -> 23 ms).
  3. **`TransposeIf()`'s positions in parallel over the columns** (`SparseMatrixOps.h`): the loop columns x chunks was
     sequential, O(nCols x threads) (8.5M steps for R = P^T at n=48 on 8 threads, 4 times more on 32). Bit-identical;
     no measurable gain on 8 threads (`R = P^T` 60 / 63 ms), for the larger thread counts.
  4. **The vector operations of FCG, GCR, the K-cycle and the Lanczos of the Chebyshev smoothers by blocks of rows in
     parallel, fused into passes** (`Parallel::RowBlocks`, `SumsOverRowBlocks()`, `ForEachRowBlock()`; `docs/uamg.md`,
     "Krylov methods"): blocks of 4096 rows, each block's dot products summed in the order of the blocks (the results
     depend on the number of rows, not of threads; one block: Eigen's whole-vector dot, bit for bit); each block
     updated then reduced while in cache. FCG 9 vector operations per iteration -> 3 passes, GCR 2j + 4 -> j + 3.
     Checked: the fused passes bit for bit the separate operations with the same blocked dots (a variant with the old
     FCG, GCR, K-cycle and Chebyshev, `build/omp_check/`), 1 thread = 8 threads bit for bit, on 9 library cases
     (`fcglibuamg`, `gcrlibuamg`, `-uamg-mixed`: CSR and block CSR in single precision; k = 0-2, 2D and 3D).

  By step, instrumented builds, medians of 5 interleaved runs, 1 / 8 threads (s), before -> after (time ratio: x0.70 =
  30% less time):

  | Step | 1 thread | 8 threads |
  |---|---|---|
  | setup (the program's table) | 6.324 -> 6.320 (x1.00) | 2.275 -> 1.978 (x0.87) |
  | the passes, whole | 4.298 -> 4.262 | 1.491 -> 1.247 (x0.84) |
  | `Build()` | 0.753 -> 0.780 | 0.278 -> 0.193 (x0.69) |
  | `CollapseInterfaces()` | 0.559 -> 0.560 | 0.206 -> 0.133 (x0.65) |
  | `Aggregate()` | 0.166 -> 0.165 | 0.199 -> 0.186 |
  | the smoothers' setup (Lanczos) | 0.383 -> 0.400 | 0.164 -> 0.140 (x0.85) |
  | the condensation | 0.145 -> 0.143 | 0.097 -> 0.084 (x0.87) |
  | `ComputeProlongation()`, `GalerkinProduct()`, decomposition, chaining, condensed matrix, `R = P^T` | unchanged | unchanged |
  | solve (the program's table) | 6.417 -> 6.546 (noise: 6.13-7.46 / 6.21-6.73) | 2.151 -> 2.149 (noise: 2.06-2.25 / 1.99-2.40) |
  | FCG's vector operations | 0.198 -> 0.166 (x0.84) | 0.217 -> 0.095 (x0.44) |
  | the K-cycle's vector operations | 0.022 -> 0.023 | 0.029 -> 0.014 (x0.48) |

  The setup gains on 8 threads only (the first writes, the copies of item 2 are ~2% of it on 1 thread). In these
  instrumented runs the solve's 0.14 s on 8 threads is within the noise of its cycle (+-10% from run to run in both
  versions); the uninstrumented runs below separate it (every run after faster than every run before). The
  uninstrumented builds (`build/before-omp` against `build/bin`, `runs/final.sh`), medians
  of 5 interleaved runs, before -> after:

  | | 1 thread | 8 threads | speedup 1 -> 8 threads, before / after |
  |---|---|---|---|
  | setup | 6.265 -> 6.247 s (x1.00) | 2.306 -> 1.920 s (x0.83; runs 2.25-2.32 / 1.90-1.94) | 2.72 / 3.25 |
  | solve | 6.740 -> 6.759 s (x1.00) | 2.216 -> 2.071 s (x0.93; runs 2.17-2.32 / 2.05-2.11) | 3.04 / 3.26 |

  The same 25 iterations, peak memory unchanged (2.85 / 2.84 GB). Validation: `solutions.sh` 44 `DIFF` (the
  rounding of the reordered dot products), 34 `OK`, no `ITERATIONS-DIFF`; `ctest -E HPConfig` 405/405 (with 3 new
  tests, `ParallelReductionsTest`); `build-mpi-lib` 5/5, `build-mpi` `ProgramMPI` 18/18. The clients (`clients` skill):
  the same iterations on every run; HArDCore3D (50 runs) and Disk++'s vector Laplacian (17) the same errors, Disk++'s
  Poisson (34) too but 3 errors in their 11th digit; the final residuals moved by the rounding (`DIFF` against the
  references, not updated: the user's decision); NGSolve 33/33 and 9-10/10 on 1-4 processes, PETSc 7/7.

  Tried and dropped:
  - **The greedy pairwise aggregation in parallel, with the same aggregates**: its read-after-write dependencies are
    short (critical path 589 steps for the 265k aggregates of the first pass, 651-1082 for the next ones), but an
    exact parallel execution can't see them in advance: deterministic reservations (Blelloch, Fineman, Gibbons, Shun,
    PPoPP 2012), simulated on the real passes from the sequential results, need 3373-11244 rounds per pass (3-11 times
    the critical path) and redo each step 4-30 times (windows of 256: 3.9, 10.8, 17.2, 29.4 attempts per step on the
    4 passes of level 0; windows of 4096: 25-418): the aggregation order (a breadth-first order) puts neighbouring
    cells at neighbouring positions, and a window's steps conflict. ~36k rounds on level 0 with 2 barriers each,
    ~0.2 s of synchronization alone, against 0.11 s for the whole sequential greedy. The random orders that make it
    parallel (the same paper) change the aggregates.
  - The ordering (its breadth-first order, 0.065 s on 8 threads) can be parallel with the same order (below, Next
    ideas): done on 2026-11-23, "The aggregation order in parallel" below.

- **The aggregation order in parallel** (2026-11-23, the user's request: "Parallelize the aggregation of U-AMG's
  coarsening: on many threads, the setup's largest sequential step"; Next ideas, "The aggregation in parallel").
  `CoarseningPass::ParallelAggregationOrder()`: the same breadth-first order, a level of the search at a time. Each
  cell of the next level is claimed by the first cell of the current level that has it as a neighbour (an atomic
  minimum of its position by compare-and-swap: the neighbour lists are not guaranteed symmetric); each thread then
  collects the cells claimed by its chunk of the level, sorts those of each cell as the sequential order (the same
  `std::sort` on the same sequence: the same order of the equal counts) and copies them at its position (a prefix sum
  over the threads); a new seed per disconnected part, as the sequential order. The levels of fewer than
  `ParallelOrderMinLevelSize` = 1024 cells run on the calling thread (by the same claims); on one thread (each MPI
  process, usually) the sequential order is unchanged. Bit-identical.

  Cube-tet k=0 n=48, `-s fcglibuamg`, the conditions of "OpenMP scaling of the library's setup and solve" above
  (glibc's thresholds of a large problem, plugged in); timers of `Prof.h` in two worktrees of HEAD instrumented by
  `build/prof_omp2/scripts/instrument.py` (`build/prof_order/`: the program of the "before" tree, the two libraries by
  `LD_PRELOAD`, `runs/ab.sh`); medians of 5 interleaved runs, before -> after (s; time ratio: x0.79 = 21% less time):

  | | 1 thread | 8 threads |
  |---|---|---|
  | setup (the program's table) | 6.411 -> 6.429 | 1.784 -> 1.768 |
  | the order (all the passes) | 0.047 -> 0.047 | 0.058 -> 0.046 (x0.79) |
  | the greedy | 0.103 -> 0.097 | 0.106 -> 0.107 |

  The same 25 iterations; the setup's difference is within the noise. Why only 1.26 times faster on 8 threads (a
  diagnostic, 3 runs): over all the passes, 291 levels of at least 1024 cells (970k cells; level 0's first pass, 527k
  cells: 130 levels with 507k cells, 58 smaller with 19k) take 0.040 s, the smaller levels (89k cells, on one thread)
  0.009 s. The parallel levels cost ~41 ns per cell on 8 threads, the sequential order ~44 ns per cell on one: each
  cell makes ~9 random accesses (its entries of `Neighbours.Start` and `NNeighbours`, its list, the claims of its ~4.5
  neighbours, the count of each cell it claims), ~26 ms at the laptop's 333 M random accesses/s on 8 threads, where
  the sequential order makes ~6, prefetched, in its 40-byte `CellData`. Not the fence of the compare-and-swap: a plain
  store instead (the races unresolved, for the time only) gives the same 0.039 s. The gain is for many cores (a random
  gather 2850 M/s on the cluster's 32 cores, 166 on one, 2026-11-22): estimated 0.11 -> ~0.02-0.03 s at k=0 n=64, to
  measure in the next cluster round.

  Validation: `solutions.sh` 78/78 `OK`; `ctest -E HPConfig` 406/406, with a new test
  (`CoarseningPass.AggregationOnThreads`: every level on 4 threads, also on two halves without a face between
  them; it fails with the parallel sort removed); Cube-tet n=48 on 8 threads and n=32 on 16 (levels above the
  threshold, which the cases of `solutions.sh` don't reach) bit for bit; `build-mpi-lib` 5/5, `build-mpi`
  `ProgramMPI` 18/18.

- **The greedy aggregation on the cells renumbered in its order** (2026-11-25, the user's choice among the options of
  Next ideas, "The aggregation in parallel": "Go with the faster sequential greedy first", then, after the prototype
  below, "Port the renumbering"). On several threads, `Aggregate()` renumbers the cells in the aggregation order
  before the greedy (parallel loops: each cell's data and its strong neighbours, all its neighbours with
  `allNeighbours`, in the new numbers, in an `IndexLists`): a cell's neighbours are then within a few levels of the
  breadth-first search (~10k cells, ~1 MB at n=48), mostly in the cache, instead of anywhere in the 21 MB of the cells'
  data (level 0's first pass). The same decisions in the same order: bit-identical. On one thread unchanged: the
  renumbering's random accesses, at one core's rate, would cost what it saves.

  Tried first and dropped: prefetching the probable partner (the free strong neighbour of the smallest count, as seen
  a few cells ahead), its neighbour list, then its strong neighbours' data. Slower on 8 threads: the greedy 0.120 ->
  0.135 / 0.142 / 0.140 s (the partner's stages 4 and 2 cells ahead; 6 and 3; 6 and 3 with the existing prefetching 12
  cells ahead instead of 8; 3 runs each). The estimate of Next ideas (two memory latencies per aggregate, the greedy
  1.5-2.5 times faster) did not hold.

  Measured as "The aggregation order in parallel" above (the same workspace, `build/prof_order/`; that day's runs about
  10% slower than those of 2026-11-23, before and after alike: compare within the table), before (the parallel order)
  -> after, medians of 5 interleaved runs (s):

  | | 1 thread | 8 threads |
  |---|---|---|
  | setup (the program's table) | 6.534 -> 6.552 | 2.040 -> 1.997 |
  | the greedy | 0.102 -> 0.101 | 0.120 -> 0.063 |
  | the renumbering | - | 0.032 |
  | `Aggregate()` (all the passes) | 0.175 -> 0.173 | 0.180 -> 0.155 (x0.86) |

  The same 25 iterations; the setup's difference within the noise. On 8 threads the greedy itself 1.9 times faster,
  and the renumbering costs more than half of that gain: `Aggregate()` -0.025 s. The renumbering is bound by its random
  accesses (~6 per cell over the ~1.06M cells of the passes); on the cluster's 32 cores (random gathers 17 times one
  core's), estimated ~0.005-0.01 s and the greedy 0.17 -> ~0.09-0.11 s at k=0 n=64: to measure in the next cluster
  round. `build/prof_omp2/scripts/instrument.py` times the renumbering apart ("aggr: renumbering").

  Validation: `solutions.sh` 78/78 `OK` against the parallel order; `ctest -E HPConfig` 406/406 (the test
  `CoarseningPass.AggregationOnThreads` also with all the neighbours (`-cs mn`), comparing `CellAggregate` too); n=48
  on 8 threads and n=32 on 16 bit for bit; `build-mpi-lib` 5/5, `build-mpi` `ProgramMPI` 18/18.

- **HArDCore3D's Voronoi meshes at k = 3, fhhos4 v1.5.0** (2026-11-30, the user's question: the speedup a HArDCore3D
  user can expect on `hho-diffusion -k 3 -l 3 -m voro-16`, default test case 1 1, against its BiCGSTAB at machine
  epsilon). Upstream's client (8107dc3) on v1.5.0 (`build/v1.5.0_check/`, plus a temporary print of the solve's wall
  time), one run each, `build/bench_speedup/voro16_k3/`. voro-16 k=3 itself was killed by the watchdog in HArDCore3D's
  assembly (5.3 GB, before the solve, both solvers): measured voro-12 k=3 and voro-16 k=2 instead. Solve wall time:

  | Case | BiCGSTAB (sequential) | fhhos4 1 thread | fhhos4 8 threads (its CPU time) | speedup 1 / 8 threads |
  |---|---|---|---|---|
  | voro-12 k=3 (2197 cells) | 113 its, 7.96 s, 3.8 GB | 9 its, 3.44 s, 2.6 GB | 1.34 s (8.56 s) | 2.3x / 5.9x |
  | voro-16 k=2 (4913 cells) | 135 its, 7.64 s, 3.1 GB | 18 its, 3.82 s, 2.2 GB | 1.62 s (11.08 s) | 2.0x / 4.7x |

  The same L2 errors. HArDCore3D prints the CPU time (user + system, all the threads): on 8 threads fhhos4 shows as
  slower than BiCGSTAB there (8.56 vs 7.96 s). Its assembly (17.7 s wall at voro-12 k=3) outweighs either solve.

- **The levels of a non-symmetric matrix permuted in their downwind order** (2026-11-30, the finest level, the user's
  request: Next ideas 7, "do it on the fine level first and measure"; 2026-12-05, the coarse levels, and the default
  true, the user's decision; `Solver::PermuteInDownwindOrder`). In mixed precision on one process, the float copy of the
  operator of the finest level and of the p-levels is made permuted (the same copy, now made by the level: CSR at k=0,
  block CSR at k >= 1), the h-levels' operator permuted in place; the transfers permuted on both sides; the cycle's
  residual and correction permuted in the loops that cast them. The Gauss-Seidel smoothers sweep forward in their
  natural order (the same row sequence as `SweepOrder`) with the natural kernels. HArDCore3D's 32^3
  convection-dominated systems (`build/bench_nonsym/dom_n32_k*`; 6 levels at k=1: k=1, a p-level k=0, h-levels, all
  but the coarsest with a downwind order), the library's defaults (mixed precision, `L1HybridBlockGaussSeidel`), plugged
  in (`build/bench_permute/driver.cpp`).
  2026-11-30, the finest level only, off and on alternated in one process, 3 runs each (`dom_n32_k*_t*.txt`), solve
  wall time:

  | 32^3, convection-dominated | iterations | solve off | solve on | time ratio |
  |---|---|---|---|---|
  | k=1, 8 threads | 5 / 5 | 0.127-0.133 s | 0.097-0.107 s | x0.79 |
  | k=1, 1 thread | 3 / 3 | 0.139-0.153 s | 0.101-0.102 s | x0.70 |
  | k=0, 8 threads | 7 / 7 | 0.032-0.034 s | 0.026-0.031 s | x0.86 |
  | k=0, 1 thread | 2 / 2 | 0.015-0.017 s | 0.0126-0.0134 s | x0.80 |

  2026-12-05, the three modes: off, the finest level only (the library of 11-30 by `LD_PRELOAD`), all the levels; each
  process alternates off and on, 3 processes per library, 15 solves per setup (`FHHOS4_SOLVES=15`, `run_ab.sh`,
  `all_levels_15solves.txt`); one solve alone was too noisy (`all_levels.txt`). Median of the medians of the 15
  solves, time ratios against off:

  | 32^3, convection-dominated | iterations | solve off | finest only | all the levels | all / finest |
  |---|---|---|---|---|---|
  | k=1, 8 threads | 5 | 0.112 s | 0.089 s, x0.79 | 0.086 s, x0.77 | x0.97 |
  | k=1, 1 thread | 3 | 0.140 s | 0.100 s, x0.72 | 0.096 s, x0.68 | x0.95 |
  | k=0, 8 threads | 7 | 0.033 s | 0.029 s, x0.87 | 0.028 s, x0.85 | x0.98 |
  | k=0, 1 thread | 2 | 0.017 s | 0.012 s, x0.71 | 0.012 s, x0.72 | x1.01 |

  The coarse levels are a small part of the cycle (most of it on the finest level): x0.95-1.01 more (by the minima of
  the 15 solves, x0.92-0.97). Setup unchanged within the noise. The same iterations, the residuals the same to 5-6
  digits. Validation: `ctest` (the tests of the change) 195/195, among them `BlockSparseMatrixTest.Permuted` and
  `UAMGLibrary.PermuteInDownwindOrder` (the finest and the coarse levels permuted, CSR and block CSR, a p-level).

- **Disk++ against its previous solver, the integration proposed upstream** (2026-12-06, the user's question: the
  speedups against the linear solver that was in Disk++). The PR tree (`poisson_solver`, `vector_laplacian`,
  `linear_elasticity -s fhhos4`, translations only; fhhos4 2072c5ba, the library's defaults, the client's tolerance
  1e-10) against `disk::solvers::sparse_lu()`: sequential MUMPS (LU) on the condensed system. One run each, on AC,
  `~/code/diskpp/build/bench/run_pr_1206*.sh`, logs `build/bench/logs_pr_1206*/`, `build/bench_vector/logs_pr_1206/`.
  fhhos4 on the default threads; MUMPS the best of the default threads and 1 (`poisson_solver`; the default only for
  the other two). The same L2 errors (to 5-7 digits; triangles 8 k=2 2.977e-10 vs 2.983e-10, the attainable accuracy).
  Speedups (above 1: fhhos4 faster). Solver: MUMPS's factorization and solve (a temporary timer in `poisson_solver`,
  removed) against the client's whole call of fhhos4 (setup, solve, the cell unknowns). End to end: the assembly, the
  solve and the recovery of the cell unknowns; with MUMPS, `poisson_solver` recomputes the local matrices of every cell
  for it (about one more assembly), skipped with fhhos4 (its `x_T`), hence ~2x end to end whatever the solver's gain.

  | `poisson_solver` | MUMPS | fhhos4 (its) | solver | end to end | peak RSS MUMPS / fhhos4 |
  |---|---|---|---|---|---|
  | triangles 8 k=0 / 1 / 2 | 1.26 / 2.76 / 4.06 s | 0.55 (32) / 1.00 (22) / 1.62 s (26) | 2.3 / 2.8 / 2.5x | 1.9 / 2.0 / 1.7x | 0.26 / 0.65 / 1.29 GB, 0.28 / 0.58 / 1.24 GB |
  | quadrangles 8 k=0 / 1 | 4.21 / 8.50 s | 0.93 (20) / 2.29 s (15) | 4.5 / 3.7x | 2.3 / 2.2x | 0.76 / 2.27 GB, 0.73 / 1.66 GB |
  | hexagons 7 k=0 / 1 / 2 | 1.83 / 4.29 / 6.99 s | 0.48 (20) / 0.83 (11) / 1.49 s (15) | 3.8 / 5.2 / 4.7x | 2.2 / 2.3 / 2.2x | 0.48 / 1.42 / 3.01 GB, 0.49 / 1.02 / 1.86 GB |
  | tetrahedra 4 k=0 / 1 / 2 | 0.44 / 2.66 / 10.51 s | 0.13 (36) / 0.52 (40) / 1.63 s (52) | 3.5 / 5.1 / 6.4x | 2.3 / 2.7 / 2.6x | 0.13 / 0.76 / 2.77 GB, 0.11 / 0.33 / 1.03 GB |
  | tetrahedra 5 k=0 | 8.25 s | 1.20 s (43) | 6.9x | 2.6x | 1.43 GB, 0.85 GB |

  | `vector_laplacian` / `linear_elasticity` ("Solver time"; end to end: "Time to solve the problem") | MUMPS | fhhos4 (its) | solver | end to end | peak RSS MUMPS / fhhos4 |
  |---|---|---|---|---|---|
  | vector Laplacian, triangles n=128 k=1 / 2 | 0.78 / 1.87 s | 0.50 (18) / 1.03 s (20) | 1.6 / 1.8x | 1.1 / 1.1x | 0.78 / 1.18 GB, 0.46 / 1.06 GB |
  | vector Laplacian, tetrahedra n=8 k=1 / 2 | 0.88 / 5.16 s | 0.27 (26) / 1.04 s (33) | 3.2 / 5.0x | 2.0 / 2.5x | 0.78 / 2.08 GB, 0.27 / 1.02 GB |
  | vector Laplacian, tetrahedra n=12 k=1 | 6.61 s | 0.96 s (27) | 6.9x | 3.4x | 2.44 GB, 0.87 GB |
  | elasticity, triangles n=128 k=1 / 2 | 0.92 / 1.95 s | 1.15 (36) / 1.82 s (38) | 0.8 / 1.1x | 0.9 / 0.9x | 0.78 / 1.18 GB, 0.48 / 1.08 GB |
  | elasticity, tetrahedra n=8 k=1 / 2 | 0.75 / 5.49 s | 0.42 (35) / 1.36 s (40) | 1.8 / 4.0x | 1.3 / 1.6x | 0.78 / 2.09 GB, 0.27 / 1.03 GB |
  | elasticity, tetrahedra n=12 k=1 | 6.21 s | 1.43 s (36) | 4.4x | 2.1x | 2.44 GB, 0.90 GB |
  | elasticity, tetrahedra n=16 k=1 | not run (killed on 11-15) | 3.50 s (38) | | | 2.12 GB (fhhos4) |

  Since 10-15 (the condensed interface, the same meshes, MUMPS's call alone): `poisson_solver`'s solver speedups
  1.3-3.3x -> 2.3-6.9x. 2D elasticity is the only loss (x0.8-1.1, as on 11-15). One noisy run redone (triangles 8 k=1,
  fhhos4: an assembly of 5.8 s instead of 2.9 s, kept as `.noisy`). 2026-12-07, `-r` out of the PR: the translations
  of `linear_elasticity` set as `vector_laplacian`'s (1 on the first function of each component) instead of projected,
  the same L2 errors, the same iterations within 1 (triangles n=128 k=1 36, tetrahedra n=8 k=1 35 -> 34, k=2 40).

- **The source term on Cartesian cells with k+2 points per direction** (2026-12-18, the user's decision, ADR-0025;
  Current profile, "The assembly"): the Gauss rule exact for degree 2k+2 instead of 20 points per direction (8000 per
  cell in 3D). A change of the right-hand side at the level of the quadrature error. Measured on 2026-12-17 with an
  environment variable choosing the degree (`9183c250` + an experimental patch, not kept), checked 2026-12-18 on the
  change (370 tests; `solutions.sh`: 18 DIFF, all on Cartesian meshes, no ITERATIONS-DIFF, the 58 other runs OK):
  - Assembly, sequential, best of 2, 20 points -> 2k+2: Cube n=16 k=1 7.83 -> 0.94 s (8.3x), k=2 25.09 -> 6.44 s
    (3.9x); Square n=64 k=1 0.34 -> 0.17 s (2.1x), k=2 0.90 -> 0.55 s (1.6x). The source term is then negligible:
    2k gives the same times.
  - L2 errors (direct solver, sine): within 0.01% at k >= 1 from n=8; at k=0 -0.55% (2D n=8) to -0.005% (n=64), 3D
    n=4 -11% (the sine not resolved). With the papers' `mg`, the 3 printed digits unchanged everywhere. Convergence
    orders unchanged (2D n=8..64: k=0 1.83, 1.96, 1.99; k=1 3.08, 3.22, 3.12; k=2 4.02, 4.02, 4.01; k=3 5.14,
    5.05, 5.01; 3D n=8 -> 16: k=0 1.74, k=1 2.93, k=2 4.03).
  - Iterations: the 369 tests pass; the 2020 paper's Cartesian runs (2D V(1,1) and V(0,3), k=0..3, n=32..256; 3D V(1,1)
    k=0,1 n=16, k=2,3 n=8,16) and the heterogeneous ones (square4quadrants 1e8, n=64, k=0..3): the 42 counts the same.
  - Rejected, 2k (k+1 points, the degree of the cell mass matrix): the midpoint rule at k=0, L2 error +23% (2D) to +38%
    (3D n=16) at every h; at k=1 -0.5..+0.6%, the 3 printed digits change; `FullNeumannTest` cart k=0 fails (its L2
    error at n=32, within 1%). The iteration counts of the tests unchanged.
- **The coarse solve on fewer MUMPS processes** (2026-12-26, the user's decision; ADR-0021 amended): MUMPS on
  `ceil(N_c / CoarseSolverMaxRowsPerProcess)` processes (default 20000: one process up to 20000 rows; 0: all), each the
  root of a group of consecutive processes whose rows it gathers. On 4 nodes (job 3236770, "Distributed memory (MPI)"),
  against MUMPS on all: the solve x0.40 on 128 processes at k=0 n=64 and k=2 n=32, x0.50 / x0.62 on 64, x0.81 / x0.89
  on 32; the setup x0.69 at k=0 on 128. On one process nothing changes.

## Distributed memory (MPI)

U-AMG on several processes (`ENABLE_MPI`, see CLAUDE.md "MPI"). Measure with `scripts/perf/scaling_mpi.sh` (from
`build-mpi/`): processes x threads, bound to cores (`mpiexec -bind-to core:<threads>`), best of 2. Each process builds
its part of the mesh (GMSH's partition, kept in the cache) and assembles its cells and the other cells of its faces: the
memory per process falls with the number of processes (2026-10-28 below). On one process, the code is the sequential
one: `solutions.sh` against the commit before MPI, 68 OK (2026-10-20).

2026-10-20, through the library (`-s fcglibuamg -smoothers bcheb4,bcheb4`: the library's default smoother), plugged in,
elapsed setup / solve (s), iterations:

| Case | 1 x 1 | 1 x 8 (OpenMP) | 2 x 1 | 2 x 4 | 4 x 1 | 4 x 2 | 8 x 1 |
|---|---|---|---|---|---|---|---|
| Cube-tet k=0 n=32 | 1.27 / 1.39, 41 it | 0.50 / 0.68 | 0.81 / 0.91 | 0.58 / 0.63 | 0.48 / 0.66, 43 it | 0.49 / 0.63 | - |
| Cube-tet k=2 n=12 | 0.44 / 0.94, 52 it | 0.15 / 0.49 | 0.29 / 0.64 | 0.21 / 0.46 | 0.17 / 0.52 | 0.18 / 0.50 | 0.14 / 0.49 |

- The solve: MPI as fast as OpenMP on the 8 cores (about 2x on 4 or 8 of them): the memory bandwidth of the laptop. The
  per-process aggregation costs 0-2 iterations here.
- The setup at k=2 on 2 processes was slower than on 1 (0.48 vs 0.42 s): the distributed condensation, 0.31 s, of
  which 0.08 s of condensation and four copies of the matrix (each ~0.05 s, mostly the page faults of fresh memory):
  the extension of `A_FF` to the ghost rows, the global columns, the sum of the rows of the ghosts on their owners
  (triplets, sequential), the split into `Diag` and `Offd`. Now: `StaticCondensation` takes `A_FF` without the ghost
  rows, and `DistributedMatrix::AssembleFromLocalRows()` builds `Diag` and `Offd` from the local rows and the received
  ones (only the rows of the ghosts converted and sent): 0.17 s, setup 0.48 -> 0.29 s (2 processes), 0.26 -> 0.17 s (4),
  0.21 -> 0.14 s (8). The coarsening passes take a few ms (k=2 n=12: their h-levels are small).

2026-10-26, non-symmetric (`SetupNonSym()`, GCR, block Gauss-Seidel in the downwind order of each process, Jacobi
between them; `DistributedLibrary.NonsymmetricUncondensedSystem`: Cartesian 60x60, k=0, partitioned in blocks),
iterations on 2 / 3 / 4 processes (one process, the same renumbered system): asymmetry 0.3: 16-17 (16); 0.9
(convection-dominated): 10 / 6 / 6 (10 / 9 / 9). The Jacobi coupling between the processes costs nothing here.

2026-10-27, the coarsest level by MUMPS, distributed (ADR-0021), against the commit before (the whole coarsest matrix
gathered on every process, each one factorizing it with Eigen), plugged in; MUMPS 5.8.2 of conda-forge (`mumps-mpi`,
mpich build, BLIS 2.0 (pthreads) and netlib's LAPACK: see `docs/mpi.md`); `scaling_mpi.sh` (`-s fcglibuamg -smoothers
bcheb4,bcheb4`, best of 2), elapsed setup / solve (s), gathered -> MUMPS (`build/bench_mumps_mpi/`):

| Case | 2 x 1 | 4 x 1 | 4 x 2 |
|---|---|---|---|
| Cube-tet k=0 n=32 (41 / 43 / 43 it) | 0.81 / 0.87 -> 0.87 / 1.08 | 0.50 / 0.70 -> 0.52 / 0.84 | 0.49 / 0.65 -> 0.48 / 1.26 |
| Cube-tet k=2 n=12 (52 it) | 0.24 / 0.58 -> 0.25 / 0.72 | 0.14 / 0.47 -> 0.15 / 0.68 | 0.17 / 0.46 -> 0.19 / 1.75 |

- The same iterations and L2 errors; the setup within the noise; the solve slower: on a few processes of one node, the
  replicated solve of a small coarsest matrix (<= 1000 rows) takes ~30 us, MUMPS's distributed one ~1 ms (Square-tri
  k=1 n=64, 4 x 1, V-cycle: 31 iterations, solve 0.032 -> 0.067-0.075 s). On one process (`-coarse-solver mumpsch`
  against `ch`, K-cycle, 15 iterations): 0.049 -> 0.072 s, ~0.2 ms more per solve.
- 4 x 2: BLIS takes `OMP_NUM_THREADS` and creates its threads at each call, for MUMPS's small dense blocks.
  `BLIS_NUM_THREADS=1`: Cube-tet k=2 n=12 solve 1.74 -> 0.78 s; k=2 n=8 0.76 -> 0.39 s (gathered: 0.145 s). MUMPS's
  own threads (ICNTL(16)=1, one thread): 0.39 -> 0.36 s, not kept. conda-forge's MUMPS builds all require the OpenMP
  build of OpenBLAS, which brings LLVM's OpenMP: not in the env (it would change fhhos4's own OpenMP).
- What MUMPS changes is the growth with the number of processes, not measurable here: the coarsest level keeps the faces
  between processes, so its size grows with their number, and the gathered matrix, its factorization and the
  all-gathers of its right-hand side were on every process.

2026-10-28, the smoothers on several processes (`OMP_NUM_THREADS=2`, the distributed mesh of the program), Cube-tet,
iterations on 1 / 2 / 4 processes (`-s fcglibuamg`):

| Case | `bgs` | `bcheb4`, degree 1 | l1-`bgs` theta = 1/2 (prototype) |
|---|---|---|---|
| k=2 n=8 | 32 / 200 / 200 | 50 / 50 / 50 | 32 / 61 / 62 |
| k=1 n=8 | 32 / 32 / 58 | 42 / 43 / 42 | 32 / - / 37 |
| k=0 n=8 | 24 / 24 / 30 | - | - |

- `bgs` on several processes: Gauss-Seidel in each process, Jacobi between them. At k=2 its forward then backward
  sweep (power iteration) multiplies the energy norm of the error by 0.991 on 1 process, 1.207 on 2, 1.420 on 4 (the
  point Gauss-Seidel of the k=0 levels: 0.968): the symmetric cycle is not positive definite, FCG stagnates and U-AMG
  alone diverges (rate 1.08 on 2 processes, 0.89 on 1). The operators (A_c = R A P, R = P^T), the coarse solve and the
  cycle's repeatability are exact. 2D (square tri n=32, k=1, 2): 14-18 iterations on 1-4 processes.
- l1-Gauss-Seidel (Baker et al. 2011; the diagonal of the rows coupled to other processes shifted by theta times the
  sum of their off-process |a_ij|; positive definite M + M^T - A from theta = 1/2): converges, theta = 1 (hypre's)
  84 / 86 at k=2; 2D k=2 17 -> 19 on 4 processes. Not kept: the default became block Chebyshev, the same iterations on
  any number of processes (ADR-0017).
- The new default (`bcheb4`, degree 2, K(2,2)), `fcglibuamg` and `fcguamg`: k=2 n=4 26 iterations on 1, 2, 3, 4
  processes (`bgs`: 26 / 47 / 200 / 119); k=2 n=8 30 on 1-4 (`bgs`: 32 / 200 / 200 / 200). The same L2 errors.

2026-10-28, the memory per process with the distributed mesh (each process its part of the mesh, its cells and the
other cells of its faces), Cube-tet, `-s fcguamg` (block Chebyshev), the default threads (unbound: the processes share
the 16 logical cores), `scripts/perf/Mem.h` at the steps of the program, under a watchdog at 4.8 GB in total
(`build-mpi/mem_mpi/`). Peak per process (sum over the processes), MB:

| Case | 1 process | 2 processes | 4 processes |
|---|---|---|---|
| k=0 n=16 (22.9k cells) | 202 | 152 (303) | 118 (467) |
| k=1 n=16 | 531 | 362 (722) | 225 (894) |
| k=0 n=32 (163k cells, 318k faces) | 1041 | 644 (1284) | 362 (1442) |
| k=1 n=32 (955k face unknowns; 26 / 27 / 27 it) | 3376 | 2092 (4177) | 1112 (4428) |
| k=0 n=48 (527k cells, 1.04M faces; 25 / 26 / 26 it) | 3149 | 1798 (3591) | 963 (3829) |

What each step adds to a process (MB; rank 1 on several processes; +: the peak of the step above the memory before it,
partly freed after; a step can reuse the memory freed by the previous ones, e.g. the setup at k=1 on 4 processes):

| Case, processes | Mesh | Local matrices | Assembly, condensation | Distributed system, operator | U-AMG setup | Peak in |
|---|---|---|---|---|---|---|
| k=0 n=48, 1 | 1295 | 1242 | +261 | - | +452 | the setup |
| k=0 n=48, 2 | 680 | 627 | +142 | +220 | +191 | the setup |
| k=0 n=48, 4 | 373 | 303 | +67 | +116 | +88 | the setup |
| k=1 n=32, 1 | 402 | 2262 | +655 | - | +175 | the condensation |
| k=1 n=32, 2 | 224 | 1060 | +457 | +624 | +84 | the distributed operator |
| k=1 n=32, 4 | 122 | 518 | +240 | +334 | +11 | the distributed operator |

- The peak per process at 2 / 4 processes: 57% / 31% of one process's at k=0 n=48, 62% / 33% at k=1 n=32. The sum grows
  (x1.15-1.31): the binary and libraries (56-60 MB per process), the ghost cells (n=48 on 4: 136k cells per process for
  132k own) and the copies of `SolveDistributed()`.
- The mesh: ~2.5 KB per cell (on one process, with GMSH's model, freed but kept by the heap); `Mesh storage` prints
  about half. The local matrices: 2.4 KB per cell at k=0, 13.9 KB at k=1 (67% of the peak of one process), with the
  per-thread lists of the non-zeros of the global blocks (k=1 n=32: 368 MB) and the heap's fragmentation (16 threads).
  The dense matrices of a cell at k=1: `A`, `Acons`, `Astab` (2 KB each) and `P` (1.25 KB); `Acons` and `Astab` are
  freed after the assembly.
- The heap (valgrind's massif, k=1 n=16, one process, `-threads 1`; `build-mpi/mem_mpi/massif.k1n16`): its peak, 399 MB
  (resident: 531 MB with 16 threads, of which 57 MB of binary and libraries), is in the static condensation: the sparse
  blocks and their copies (`A_F_F`'s block of the non-Dirichlet faces, the conversions between row- and column-major)
  35%, the product of the Schur complement 12%, `A` and `P` of the cells 19%, the mesh 16% (~800 B per face, ~820 B per
  cell), the orthogonalized bases of the faces 3%. The assembly of the global blocks peaks at 391 MB, almost as high
  (the aggregated list of the non-zeros 13%, the blocks being filled, a conversion): lowering only one of the two
  transients barely lowers the peak.
- On several processes at k=1, the peak is in `SolveDistributed()`: the distributed system and the operator of U-AMG
  (`FullFromLower()` of A_FF and of A, `Rows()`, `FromGlobalColumns()`): +624 MB per process on 2 processes, of which
  360 MB stay (the distributed copies, beside the program's blocks).
- GMSH on rank 0, first run on P processes (the whole mesh loaded from the cache and partitioned): peak +100 MB at
  n=32, +309 MB at n=48 (0.6 KB per cell); the generation (first run of a mesh, on one process): +94 / +279 MB. Below
  the later peak of rank 0, and its memory reused by the mesh (rank 0's peak within 10 MB of the others'). The next runs
  (the partition read from the cache): +3 MB. It would set rank 0's peak beyond ~10 processes at k=0.
- The largest cases under 5 GB in total: k=0 n=48 (1, 2, 4 processes: 3.1-3.8 GB), k=1 n=32 (3.4-4.4 GB). The memory
  is proportional to the cells (n=32 -> 48: x3.14 for x3.23 cells): k=1 n=48 would take ~11 GB on one process, ~14 GB
  on 2 or 4, beyond the machine. On one process, by extrapolation: under 5 GB up to k=0 n ~ 55, k=1 n ~ 36; in the
  ~8 GB available (the rest: the IDE, the sessions) up to k=0 n ~ 60, k=1 n ~ 40.

2026-10-29, `Acons` and `Astab` deleted cell by cell in `InitHHO_Elements()` (since then in the loop of the assembly,
below; unless the assembly terms are exported),
instead of in a loop after all the cells: the next cells of a thread reuse their memory, whereas deleted after all the
cells they left holes in the heap (~4 KB per cell at k=1), resident until the end. Peak per process (sum over the
processes), MB, before -> after; the same iterations and L2 errors:

| Case | 1 process | 2 processes | 4 processes |
|---|---|---|---|
| k=1 n=32 | 3376 -> 2684 (-20%) | 2092 (4177) -> 1735 (3454) (-17%) | 1112 (4428) -> 942 (3730) (-15%) |
| k=0 n=48 | 3149 -> 2991 (-5%) | - | 963 (3829) -> 942 (3719) (-2%) |

- k=1 n=32, one process: every step from the local matrices on is ~700 MB lower. By extrapolation, under 5 GB on one
  process k=1 up to n ~ 38 (36 before), in the ~8 GB available n ~ 44 (40); k=1 n=48 would take ~8.5 GB.

2026-10-29, the local matrices of each cell computed in the loop of the assembly (`Diff_HHOElement::AssembleLocalMatrices()`
in `Diffusion_HHO::Assemble()`), where `A` of the cell is deleted too when nothing reads it after (`KeepCellOperators`:
false with U-AMG, unless the normal derivative; `SolveCellUnknownsMatrix()` reads it: the geometric multigrid, the normal
derivative, the biharmonic problem). Peak per process (sum over the processes), MB, before -> after (`/usr/bin/time`);
the same iterations and L2 errors, the same assembly times (k=1 n=32 29.0 / 30.4 s, k=0 n=48 6.1 / 5.8 s):

| Case | 1 process | 2 processes | 4 processes |
|---|---|---|---|
| k=1 n=32 | 2684 -> 2485 (-7%) | 1735 (3454) -> 1595 (3179) (-8%) | 942 (3730) -> 858 (3416) (-9%) |
| k=0 n=48 | 2991 -> 2910 (-3%) | - | 942 (3719) -> 900 (3576) (-4%) |

- k=1 n=32, one process: 200 of the 333 MB of the cells' `A`; the rest stays as holes between the `P` kept. Since
  2026-10-28: 3376 -> 2485 MB (-26%). By extrapolation, k=1 under 5 GB on one process up to n ~ 40, in the ~8 GB
  available n ~ 46; k=1 n=48 would take ~7.7 GB.

2026-11-01, the block CSR storage and the mixed precision on several processes (`.scratch/mpi/issues/10`: `Diag` in
block CSR, `Offd` in CSR; `b05b0ac5`): NGSolve's HDG systems (`~/code/fhhos4-ngsolve/mpi/ngsolve_mpi`, its cells by
recursive coordinate bisection; the library's defaults but `MIXED`/`BCSR`, tolerance 1e-12), double CSR / double block
CSR / mixed precision (block CSR) interleaved, bound to the cores, `BLIS_NUM_THREADS=1`, plugged in, best of 2; setup /
solve (s), solve per iteration (ms) and its ratio to double CSR (of the time: below 1, faster;
`build-mpi/bench_bcsr_mpi/`):

| Case, processes x threads | Double CSR | Double block CSR | Mixed precision |
|---|---|---|---|
| Cube-tet k=2 11.4k cells (blocks of 6, 88 it), 1 x 8 | 0.13 / 1.29, 14.7 | 0.18 / 0.97, 11.0 (x0.75) | 0.12 / 0.91, 10.3 (x0.70) |
| 2 x 4 | 0.21 / 1.36, 15.4 | 0.21 / 1.15, 13.0 (x0.84) | 0.21 / 1.08, 12.3 (x0.79) |
| 4 x 2 | 0.18 / 1.50, 17.0 | 0.18 / 1.19, 13.5 (x0.79) | 0.18 / 1.11, 12.6 (x0.74) |
| 4 x 1 | 0.17 / 1.45, 16.5 | 0.18 / 1.15, 13.0 (x0.79) | 0.15 / 1.07, 12.2 (x0.74) |
| Cube-tet k=1 (blocks of 3, 55 it), 1 x 8 | 0.05 / 0.30, 5.4 | 0.06 / 0.28, 5.1 (x0.96) | 0.05 / 0.24, 4.3 (x0.80) |
| 2 x 4 | 0.08 / 0.53, 9.7 | 0.08 / 0.41, 7.5 (x0.77) | 0.08 / 0.44, 8.0 (x0.83) |
| 4 x 2 | 0.07 / 0.51, 9.2 | 0.07 / 0.45, 8.2 (x0.89) | 0.07 / 0.45, 8.3 (x0.90) |
| 4 x 1 | 0.06 / 0.45, 8.3 | 0.06 / 0.41, 7.4 (x0.90) | 0.05 / 0.40, 7.3 (x0.89) |

- The same iterations and accuracy in all the modes and on any number of processes (|x - x_NGSolve| / |x_NGSolve| =
  4.2-4.4e-13 at k=1, 8.5-8.7e-13 at k=2).
- k=2, solve per iteration: mixed precision x0.74-0.79 on 2 and 4 processes, x0.70 on one; double block CSR
  x0.79-0.84 (x0.75). A little less than on one process: `Offd`, the halo exchanges and MUMPS's coarsest solve don't
  shrink. Setup: mixed precision within the noise, double block CSR +0.00-0.05 s (the copy).
- k=1 (4-10 ms per iteration, noisier): x0.77-0.90 on several processes, the coarsest solve a larger part (on one
  process, 1 x 8: 5.4 ms per iteration; on 2 x 4: 9.7).
- Without `BLIS_NUM_THREADS=1`, the same runs with several threads per process (`results_blis_default_threads.txt`):
  2 x 4 solve 16-17 s at k=2 (x12) and 19-21 s at k=1 (x38), 4 x 2 1.8-2.2 s at k=2 (x1.5) and 1.1-1.2 s at k=1
  (x2.4), in all the modes. Why (k=1, 2 x 4, an `LD_PRELOAD` shim counting `pthread_create`, `dmumps_c` and MUMPS's
  `dgemm_`/`dtrsm_`, `bench_bcsr_mpi/diag/`): 99% of the solve in MUMPS's solves, 124 of them for 55 iterations (the
  K-cycle reaches the coarsest level ~2.3 times per iteration), 159 ms each instead of 1.6 ms. Each makes ~54 level-3
  BLAS calls on small fronts, 5 us each on one thread; BLIS (pthreads) starts its threads at every call: alone
  (`OMP_NUM_THREADS=1 BLIS_NUM_THREADS=4`) 0.19 ms per call, 12 ms per solve (x7). And MUMPS (OpenMP) makes 22-36% of
  these calls inside its parallel regions, up to 3 at once, each starting 3 BLIS threads that wait actively at their
  barriers on the 4 cores of the process: ~5 ms per call. `OMP_WAIT_POLICY=passive` doesn't help (145 ms per solve),
  unbound processes do partly (51 ms). The rest of the iteration is unchanged: the ratio is larger where it is cheap
  (k=1).
- Then MUMPS on one OpenMP thread (`ICNTL(16) = 1`, `Solver/Direct/MUMPS.h`), against before, interleaved, best of 2
  (`bench_bcsr_mpi/icntl16/`), solve (s), the same iterations and accuracy: with BLIS's default threads, 2 x 4 k=2
  16.4 -> 3.16 (5.2x faster), k=1 20.6 -> 2.44 (8.4x); 4 x 2 k=2 1.84 -> 1.87, k=1 1.24 -> 1.31 (the nesting mattered
  little on 2 threads). With `BLIS_NUM_THREADS=1`: 1.11 -> 1.10, 0.45 -> 0.44, 1.16 -> 1.16, 0.51 -> 0.45. What stays
  with BLIS's threads (1.6-5.6x slower than with one) is its threads started at each call: `BLIS_NUM_THREADS=1` in
  `README_library.md` and `README_program.md`.

2026-11-03, the Gauss-Seidel smoothers in block CSR and in mixed precision on several processes (`e06adaaa`): the
program (`build-mpi/gs_mixed_mpi/bench.sh`), Cube-tet n=16, double CSR / double block CSR (`-uamg-bcsr`) / mixed
precision (`-uamg-mixed`) interleaved, bound to the cores, `BLIS_NUM_THREADS=1`, plugged in, best of 2; solve (s) and its
time ratio to double CSR (below 1: faster). The same iterations in the three modes everywhere:

| Case, processes x threads | Iterations | Double CSR | Double block CSR | Mixed precision |
|---|---|---|---|---|
| k=2 `gcruamg -uamg-nonsym` (l1 hybrid block Gauss-Seidel), 1 x 8 | 35 | 1.652 | 1.631 (x0.99) | 1.195 (x0.72) |
| 2 x 4 | 64 | 2.342 | 2.188 (x0.93) | 1.688 (x0.72) |
| 4 x 2 | 90 | 2.559 | 2.267 (x0.89) | 1.800 (x0.70) |
| 4 x 1 | 66 | 1.812 | 1.610 (x0.89) | 1.261 (x0.70) |
| k=1 `gcruamg -uamg-nonsym`, 1 x 8 | 34 | 0.660 | 0.686 (x1.04) | 0.460 (x0.70) |
| 2 x 4 | 38 | 0.595 | 0.632 (x1.06) | 0.482 (x0.81) |
| 4 x 2 | 49 | 0.614 | 0.611 (x1.00) | 0.523 (x0.85) |
| 4 x 1 | 43 | 0.511 | 0.512 (x1.00) | 0.395 (x0.77) |
| k=2 `fcguamg -smoothers bgs`, 1 x 8 | 33 | 1.704 | 1.543 (x0.91) | 1.276 (x0.75) |
| 2 x 4, 4 x 2, 4 x 1 | 200 (not converged) | 7.320, 5.754, 5.321 | x0.96, x0.90, x0.91 | x0.65, x0.62, x0.65 |
| k=0 `gcruamg -uamg-nonsym` (scalar hybrid Gauss-Seidel), 1 x 8 | 28 | 0.635 | - | 0.567 (x0.89) |
| 2 x 4, 4 x 2, 4 x 1 | 200 (not converged) | 3.839, 4.003, 3.095 | - | x0.87, x0.86, x0.84 |

- The mixed precision gains as on one process (k=2 x0.70-0.72, k=1 x0.70-0.85): `Offd` and the halo exchanges stay in
  CSR, the coarsest solve in double. The block CSR alone x0.89-1.06.
- Not converged in 200 iterations, in all the modes: the plain block Gauss-Seidel (`bgs`) at k=2 between processes (as
  in `.scratch/uamg/issues/08`, the reason of l1), and the k=0 non-symmetric path (`-uamg-nonsym` on this symmetric
  matrix: the scalar hybrid Gauss-Seidel, which has no l1 terms) on 2 and 4 processes: GCR stagnates at a relative
  residual of 3.7e-2 (28 iterations on one process); the same with `base-mpi/bin/fhhos4` of 2026-10-27 (its plain
  Gauss-Seidel): not a regression. The l1 hybrid block Gauss-Seidel's iterations grow with the processes at k=2
  (35 -> 64-90).
- Then the scalar sweeps in l1 Gauss-Seidel too (`GaussSeidel` with `l1`, `l1hbgs` at k=0): Cube-tet n=32 k=0
  `-uamg-nonsym` 200 (stagnated) -> 29 / 30 / 29 iterations on 2 x 4 / 4 x 2 / 4 x 1 (28 on 1 x 8, unchanged); n=16
  2 x 4 117 -> 26. k=1 and k=2 on several processes: the same iterations (k=2 65 / 90 / 66, k=1 38 / 50 / 43): their
  k=0 levels below the p-coarsening were not the cause of their growth.

2026-11-01, the block Gauss-Seidel with Jacobi between the parts (threads of the hybrid sweeps, processes) diverges at
k=2 in 3D; in l1 Gauss-Seidel (`-gs-l1`, `BlockGaussSeidel::L1Theta`, opt-in that day; since 2026-11-02 the smoother
`l1hbgs`, the default for a non-symmetric matrix, also in the library: `docs/uamg.md`, Smoothers), same binary, theta
0 -> 1/2, iterations (200: the maximum), Cube-tet (GMSH), `OMP_NUM_THREADS=2` on several processes
(`build-mpi/nonsym_stagnation/`):

| Case | 1 process, 1 thread | theta 0 | theta 1/2 |
|---|---|---|---|
| n=8 k=2 `fcguamg -smoothers hbgs,hrbgs`, 2 threads | 32 | 200 | 78 |
| n=8 k=2 `gcruamg -uamg-nonsym -smoothers hbgs,hrbgs`, 2 threads | 34 | 200 | 94 |
| the same, 4 and 8 threads (the sweeps sequential: > 20% between chunks) | 34 | 34 | 34 |
| n=8 k=2 `fcguamg -smoothers bgs`, 2 / 4 processes | 32 | 200 / 200 | 61 / 62 |
| n=8 k=2 `gcruamg -uamg-nonsym`, 2 / 4 processes | 34 | 176 / 200 | 67 / 68 |
| n=4 k=2 `gcruamg -uamg-nonsym`, 4 processes / 2 threads | - | 160 / 200 | 56 / 61 |
| n=8 k=1 `fcguamg -smoothers bgs` / `gcruamg -uamg-nonsym`, 4 processes | 35 | 58 / 59 | 37 / 38 |
| Square-tri n=32 k=2 `gcruamg -uamg-nonsym -smoothers hbgs,hrbgs`, 4 processes / 2 threads | 17 | 19 / 19 | 21 / 20 |
| Square-tri n=32 k=1 `gcruamg -uamg-nonsym`, 3 processes | - | 15 | 15 |

GCR doesn't save the theta 0 runs (`gcruamg` 176 / 200 on 2 / 4 processes): the cycle itself diverges. Through the
library (`gcrlibuamg`), theta has no effect: its own copy of `L1Theta` (`-fvisibility=hidden`). The library's
non-symmetric path with theta (its sources compiled into a scratch driver, `build/bench_l1/driver`), HArDCore3D's
Cartesian k=1 systems (`build/bench_nonsym/`), its default smoothers (`hbgs` on several threads), tolerance 1e-12,
plugged in, iterations and solve time (s), theta 0 -> 1/2 (a time ratio above 1: slower):

| System | 1 thread | 2 threads | 4 threads | 8 threads |
|---|---|---|---|---|
| 16^3 convection-dominated | 3 | 4 -> 6 | 4 -> 7 | 5 -> 7 |
| 32^3 convection-dominated | 4 | 5 -> 7 (0.24 -> 0.39 s, x1.62) | 5 -> 7 (0.19 -> 0.28 s, x1.53) | 5 -> 7 (0.17 -> 0.27 s, x1.53) |
| 32^3 diffusion-dominated | 22 | 22 -> 23 (0.88 -> 0.92 s) | 23 -> 23 | 23 -> 24 (0.87 -> 0.91 s) |

Where the hybrid sweeps converge (k <= 1, Cartesian numbering), the shift costs iterations: convection-dominated 5 -> 7.

2026-11-02, l1 Gauss-Seidel (theta = 1/2) in HArDCore3D (its harness `build/bench_iface1/compare_h3d_after.sh`, the three
sections: 50 runs, 4 threads, gcube16 / tet4 / voro10, k = 0-2), against theta 0 (a copy of the library that sets it
to 0, preloaded: `build/bench_l1/theta0/`), the same executables: all converge, the L2 errors identical in all 50, the
iterations identical in 40 (the symmetric runs: Chebyshev; k = 0: the scalar Gauss-Seidel, no shift); more in the 10
non-symmetric runs at k >= 1, none of which diverged without it: convection-dominated gcube16 k=1 4 -> 7 (3 runs), k=2
8 -> 11 and 7 -> 11, tet4 k=1 9 -> 14; diffusion-dominated 25 -> 26, 16 -> 17, 15 -> 17, 14 -> 16.

2026-11-04, the global numbers in 64 bits (ADR-0022: `IndexMap`, the rows with global columns of the setup) against
`1a000870`, plugged in; `scaling_mpi.sh` (`-s fcglibuamg -smoothers bcheb4,bcheb4`) run twice, the two binaries in turn,
best of the 4 runs, elapsed setup / solve (s), before -> after (`build/bench_globalnumber/`):

| Case | 2 x 1 | 4 x 1 |
|---|---|---|
| Cube-tet k=0 n=32 (41 / 42 it) | 0.944 / 1.061 -> 0.944 / 1.119 | 0.553 / 0.873 -> 0.566 / 0.870 |
| Cube-tet k=2 n=12 (52 it) | 0.221 / 0.687 -> 0.259 / 0.722 | 0.182 / 0.686 -> 0.182 / 0.678 |

- The same iterations and L2 errors. Within the noise: the two rounds of the same binary differ as much (k=2 n=12,
  2 x 1, before: setup 0.221 and 0.289 s); the solve's code is unchanged (local 32-bit indices).

2026-11-20, one node of a cluster (`scripts/cluster/`, PBS job 3108878; `~/code/fhhos4-cluster/results/3108878`):
2x AMD EPYC 9454 (48 cores per socket, no SMT, AVX-512, 8 NUMA nodes of 12 cores, 4 per socket), 1.5 TB, RHEL 9.6. The
job's 32 cores (the cgroup of PBS): CPUs 48-79, NUMA nodes 4, 5 and 6 (12 + 12 + 8, all on the second socket), the node
shared with another job (~33 busy cores, other CPUs). The env of `pack.sh` (gcc 14.3, MPICH 5.0.1, MUMPS 5.8.2), commit
64ba4431; Cube-tet, `-s fcglibuamg` (the defaults), each process bound to its cores (`-bind-to user:`), best of 2,
elapsed setup / solve (s). Laptop: the same code (`build-mpi`), plugged in, 2026-11-21.

| Case (unknowns), iterations | Laptop 1 x 1 | Laptop 1 x 8 | 1 x 1 | 1 x 8 | 8 x 1 | 1 x 32 | 32 x 1 | Best on 32 |
|---|---|---|---|---|---|---|---|---|
| k=0 n=32 (481k), 24 | 1.30 / 1.13 | 0.50 / 0.48 | 0.87 / 0.73 | 0.28 / 0.25 | 0.17 / 0.21 | 0.25 / 0.20 | 0.09 / 0.19 | 16 x 2: 0.08 / 0.12 |
| k=2 n=12 (209k), 31-32 | 0.31 / 0.78 | 0.12 / 0.39 | 0.20 / 0.62 | 0.06 / 0.16 | 0.07 / 0.20 | 0.06 / 0.11 | 0.06 / 0.21 | 4 x 8: 0.05 / 0.11 |
| k=0 n=64 (3.64M), 26 | - | - | 9.43 / 10.24 | 2.50 / 2.36 | 1.53 / 2.00 | 1.67 / 1.41 | 0.41 / 0.67 | 32 x 1 |
| k=2 n=32 (3.54M), 33 | - | - | 2 x 1: 2.85 / 8.23 | 1.05 / 3.91 | 0.93 / 3.56 | 0.69 / 1.87 | 0.29 / 1.22 | 32 x 1 |

- The same iterations as the laptop; `ctest` 432 / 432 (540 s). The iterations vary by at most one with the number of
  processes.
- One core: 1.3-1.5 times faster than the laptop's (k=0 n=32: 1.60 against 2.44 s of setup + solve). 8 cores: 2.3-2.6
  times faster than the laptop's 8 (k=0 n=32 8 x 1: 0.38 against 0.98 s): a NUMA node's 3 DDR5 channels against 2.
- OpenMP stops gaining beyond 4-8 threads (k=0 n=64, solve on 1 / 2 / 4 / 8 / 16 / 32 threads: 10.24 / 5.32 / 3.10 /
  2.36 / 1.53 / 1.41 s; the setup 5.6 times faster on 32 threads), MPI keeps scaling (the setup 23 times faster on 32
  processes, the solve 15): at 3.6M unknowns, 32 x 1 takes 0.35 of the time of 1 x 32, 0.59 of 4 x 8 (about one process
  per NUMA node: not only NUMA). Why, in part (the laptop, 2026-11-21, Done "OpenMP scaling of the library's setup and
  solve"): sequential parts that processes don't have, fixed since (the first writes of the setup's fresh arrays by
  the calling thread, copies of the passes' P, a transpose's loop O(columns x threads), FCG's and the K-cycle's vector
  operations); left, the aggregation (9% of the setup on 8 threads); the other steps bound by the laptop's memory
  (~3.5x on 8 threads at most). On the cluster after these changes: 2026-11-22 below (another node type). A
  client calling the library from one process with threads got ~6x on 32 cores before these changes.
- Below ~10k unknowns per process, no gain from more processes (k=0 n=32 solve on 8 / 16 / 32 processes: 0.21 / 0.18 /
  0.19 s; k=2 n=12, 32 x 1 slower than 16 x 1): threads per process help there (16 x 2, 4 x 8); see Next ideas 3 below.
- Weak scaling, k=1, n = 16 P^(1/3) (~4.1k cells per process), one thread per process, setup / solve (s), iterations:
  P = 1: 0.21 / 0.51, 26; 2: 0.26 / 0.54, 26; 4: 0.28 / 0.67, 26; 8: 0.35 / 0.99, 26; 16: 0.40 / 1.17, 27; 32: 0.45 /
  1.35, 27. The iterations stay flat; the time grows 2.5x, much of it the bandwidth per core within the node (up to 12
  processes share a NUMA node's: on node 4 alone, 1 -> 8 processes already 1.9x for the solve). Telling it from the
  communications needs several nodes.
- `-march=native` (AVX-512, a second build, against conda's default `-march=nocona`): within 5%, either way, but one
  run 9% slower (k=0 n=64 32 x 1: 0.41 / 0.67 -> 0.41 / 0.66 s; k=2 n=12 1 x 1, solve 0.62 -> 0.68 s): no gain, even on
  one core: the kernels are bound by the memory accesses, not the arithmetic.
- Memory (GNU time): at most 0.9 GB per process; in total 18.8 GB (weak, k=1 n=51 on 32 processes), 17.1 GB (k=2 n=32,
  32 x 1), 14.6 GB (k=0 n=64, 32 x 1).
- The job (3 h 57 of its 4 h): the program's assembly 1.9 h (k=2: ~8 ms of CPU per cell, as on the laptop: n=32, 163k
  cells, 11 min on 2 threads), 4 timeouts of 20 min (k=2 n=32 on 1 x 1: the assembly alone takes longer), the setups
  and solves of U-AMG a few minutes.

2026-11-22, the same cluster, another node type (PBS jobs 3113388 and 3113389, `~/code/fhhos4-cluster/results/
3113388-3113389`, plots in `~/code/fhhos4-cluster/plots/3113388-3113389`): queue `smallq`, node type `par`
(be-par131), 2x AMD EPYC 9534 (64 cores per socket, no SMT, 8 NUMA nodes of 16 cores, each 2 CCDs of 8 cores), 768
GB. The job's 32 cores: CPUs 0-31, NUMA nodes 0 and 1 (4 CCDs); the rest of the node idle at the start. Not comparable
with the node of 2026-11-20 (`lml`: 12 cores per NUMA node, 3 NUMA nodes in that job). Two source trees in one job, step
by step on the same node: before (`88cd276a`) and after (`8f57486b`) Done "OpenMP scaling of the library's setup and
solve", both with the timers of `build/prof_omp2/` (rank 0's table). Cube-tet, `-s fcglibuamg`, best of 2, elapsed
setup / solve (s); `p x t` on CPUs 0 to p t - 1, each process on its own.

| Case, iterations | | 1 x 8 | 1 x 16 | 16 x 1 | 1 x 32 | 32 x 1 | 2 x 16 | 4 x 8 |
|---|---|---|---|---|---|---|---|---|
| k=0 n=64 (3.64M), 26 | before | 2.13 / 2.33 | 1.75 / 1.66 | 0.88 / 1.44 | 1.49 / 1.25 | 0.44 / 0.76 | 1.32 / 0.90 | 0.81 / 0.74 |
| | after | 1.94 / 2.24 | 1.45 / 1.55 | 0.87 / 1.44 | 1.09 / 1.07 | 0.44 / 0.76 | 1.19 / 0.83 | 0.78 / 0.71 |
| k=2 n=32 (3.54M), 33 | before | 1.03 / 4.69 | 0.86 / 2.89 | 0.62 / 2.61 | 0.68 / 2.03 | 0.33 / 1.45 | 0.80 / 1.58 | 0.63 / 1.41 |
| | after | 0.97 / 4.56 | 0.73 / 2.78 | 0.61 / 2.61 | 0.51 / 1.82 | 0.33 / 1.45 | 0.83 / 1.51 | 0.58 / 1.38 |

- The change: on 1 x 32 the setup 1.37 / 1.34 times faster (k=0 n=64 / k=2 n=32), the solve 1.18 / 1.12; one thread
  and the processes unchanged (k=0 n=32 1 x 1: 0.86 / 0.76 s before and after); the same iterations.
- The node's memory (`scripts/perf/memory_bandwidth.cpp`, 512 MB, GB/s of a streaming read): one core 9.8; one CCD (8
  threads bound `close`) 48, the same 8 threads unbound (spread by the OS over the job's 4 CCDs) 77; one NUMA node (16
  cores) 92; the job's 2 NUMA nodes 142 (random gather 2850 M/s). The pages first written by one thread (all on its
  NUMA node): 87 GB/s and 1570 M/s on 32 threads. So the strong scaling follows the CCDs: k=0 n=64 solve on 4 / 8 / 16 /
  32 processes 3.27 / 2.46 / 1.44 / 0.76 s (from 4 to 8 cores, the same CCD: 1.33 times faster; then 1.7 and 1.9 for
  each doubling of the CCDs).
- The solve, threads against processes: the same within one NUMA node (1 x 16 against 16 x 1, the cycle: 1.34 / 1.30 s
  at k=0 n=64, 2.53 / 2.47 at k=2 n=32); across the two, the threads 1.34 / 1.17 times slower (cycle 0.90 / 0.67,
  1.60 / 1.36), the gap in the smoothing of level 0 (k=0: pre-smoothing 0.25 / 0.15 s, post-smoothing 0.33 / 0.25).
  One process per NUMA node recovers most of it (2 x 16: cycle 0.75 at k=0, 1.42 at k=2); one per CCD beats 32 x 1 (4 x
  8: solve 0.71 against 0.76 at k=0). Binding the threads (`OMP_PLACES=cores OMP_PROC_BIND=close`) changes nothing
  beyond the noise, before and after the change (after, 1 x 32 k=0 n=64: 1.09 / 1.07 -> 1.05 / 1.04 s): the cause is
  not the threads moving but arrays read from the other NUMA node than the one of the thread that first wrote them
  (written by one thread, or read with another split of the rows: Eigen's sparse x dense product is `schedule(dynamic)`,
  the Chebyshev passes static). Which arrays: Next ideas.
- The setup, threads against processes: 1 x 32 2.5 / 1.5 times slower than 32 x 1 (k=0 n=64 / k=2 n=32), already 1.7 /
  1.2 within one NUMA node. By step at k=0 n=64, 1 x 32 / 32 x 1 (rank 0), s: setup 1.08 / 0.43, of which the
  aggregation 0.28 / 0.007 (sequential: 26% of the setup on 32 threads; its order 0.11, its greedy 0.17), the passes'
  other steps 0.50 / 0.31, the smoothers 0.12 / 0.026 (1 x 4: 0.17: they barely scale), the library's setup outside the
  multigrid (condensation, condensed matrix) 0.14 / 0.04. At k=2 n=32 the aggregation is small (0.03 s: it runs on the
  k=0 level, ~8 times fewer faces) and the smoothers lead (0.14 / 0.08).
- Two nodes (job 3113389, `select=2`, `place=scatter:excl`, nodes `par`): MPICH runs across the nodes (hydra through
  PBS's node file) over OFI's TCP provider. The probe over UCX (MPICH's default netmod) was killed by its 600 s timeout
  during the setup of the coarse solver, but it ran 32 threads per process (64 x 32 on 64 cores: a bug of `step_nodes`;
  its TCP run took 61 s for 260 unknowns): UCX over InfiniBand (`mlx5_0`; the env has UCX's `ib_mlx5` transports) is
  not judged. Over TCP, 64 x 1 against 32 x 1: the setup 1.4 times faster (k=0 n=64 0.44 -> 0.31; k=2 n=32 0.33 ->
  0.24), the solve slower (0.78 -> 1.16; 1.47 -> 1.57); weak, k=1 n=51 on 32 processes -> n=64 on 64: setup 0.50 ->
  0.57, solve 1.62 -> 2.81, 27 -> 28 iterations.
- `perf` is installed on the compute nodes (`/bin/perf`; `perf_event_paranoid` unreadable: untried).
- The jobs: 3 h 11 of 4 h (per tree: build 2.5 min, memory 11 s, strong 11.5 min, bind 20.5 min, large 60 min, mostly
  the program's assembly of k=2 n=32), peak 17.7 GB; the 2 nodes 16 min of 30 (10 of them the probe's timeout), 27.5 GB.

2026-12-23, the same cluster (PBS jobs 3232851 and 3232854, `~/code/fhhos4-cluster/results/3232851-3232854`): job 1 on
a node `lml` (be-lml029, 2x EPYC 9454, 8 NUMA nodes of 12 cores; idle at the start), CPUs 0-31: NUMA nodes 0, 1, 2 (12
+ 12 + 8 cores); not comparable with 2026-11-22 (`par`). Four source trees step by step on the same node, all with the
timers and Prof.h's NUMA table: before (`14d84afa`, the code of 2026-11-22), after (`56c0a140`), nopad (after, the
padding against false sharing at 16 bytes), numafix (after, with the fix of the solve's NUMA placement, Next ideas).
Cube-tet, `-s fcglibuamg`, the threads bound (`OMP_PLACES=cores OMP_PROC_BIND=close`), best of 3 (the runs within
1-3%), elapsed setup / solve (s); the same iterations everywhere.

| Case, iterations | | 1 x 8 | 1 x 16 | 1 x 32 | 2 x 16 | 4 x 8 | 32 x 1 |
|---|---|---|---|---|---|---|---|
| k=0 n=64, 26 | before | 1.97 / 2.16 | 1.35 / 1.41 | 1.04 / 1.06 | 1.18 / 0.93 | 0.88 / 0.76 | 0.36 / 0.63 |
| | after | 1.77 / 2.17 | 1.15 / 1.41 | 0.87 / 1.08 | 0.77 / 0.93 | 0.56 / 0.76 | 0.35 / 0.66 |
| | numafix | 1.79 / 2.14 | 1.17 / 1.40 | 0.86 / 1.01 | 0.77 / 0.92 | 0.56 / 0.76 | 0.36 / 0.66 |
| | nopad | 1.89 / 2.16 | 1.25 / 1.41 | 0.91 / 1.07 | 0.81 / 0.92 | 0.61 / 0.76 | 0.36 / 0.65 |
| k=2 n=32, 33 | before | | 0.62 / 2.29 | 0.45 / 1.61 | 0.75 / 1.52 | 0.67 / 1.27 | 0.29 / 1.21 |
| | after | | 0.59 / 2.35 | 0.43 / 1.67 | 0.36 / 1.40 | 0.30 / 1.26 | 0.24 / 1.22 |
| | numafix | | 0.63 / 2.29 | 0.48 / 1.50 | 0.36 / 1.37 | 0.30 / 1.25 | 0.24 / 1.22 |
| | nopad | | 0.60 / 2.36 | 0.43 / 1.70 | 0.37 / 1.41 | 0.31 / 1.27 | 0.21 / 1.18 |

- The NUMA fix (numafix against after, 1 x 32): the solve x0.93 at k=0 n=64 (1.08 -> 1.01 s), x0.90 at k=2 n=32 (1.67
  -> 1.50); at k=2 the post-smoothing 0.67 -> 0.56 s, the restriction 0.058 -> 0.019 and the prolongation 0.044 ->
  0.016 (the p-level transfers in parallel); at k=0 the post-smoothing 0.325 -> 0.293, the pre-smoothing 0.242 ->
  0.226, the restriction 0.066 -> 0.053. Within one NUMA node (1 x 8) and on processes: unchanged. The setup at k=2
  x1.09 (0.434 -> 0.475 s, in every run): level 0's Lanczos products (0.083 -> 0.120 s), whose vectors (the
  pre-smoother's work vectors) all landed on one NUMA node. The NUMA table: level 0's operator (at k=2 its block CSR,
  before 40-50% of each slice on the node reading it), R, P, FCG's vectors, the level's b and x now on the node of the
  threads that read them; still on one node: the pre-smoother's block inverses (91.6 MB at k=2, all on node 0:
  `BlockDiagonalSolver::Setup()` zero-fills them from one thread) and the smoothers' work vectors (each on one node:
  memory that malloc reuses from arrays freed before, already placed, so that writing it first places nothing). Under
  `numactl --interleave=0-2` the fix's solve is 4% faster still (1.01 -> 0.97 s, 1.50 -> 1.44): what is left of the
  placement.
- Threads against processes after the fix, the solve on 1 x 32 / 32 x 1: k=2 n=32 1.22 times slower (1.36 before the
  fix), k=0 n=64 1.53 (1.65). At k=0 the interleave barely closes it (0.97 s): not the placement. Level 0's smoothing
  at k=0: the pre-smoothing 0.226 / 0.130 s, the post-smoothing 0.293 / 0.203.
- The smoothers' setup on 32 threads (its new timers), 1 x 32 / 32 x 1: 0.122 / 0.020 s at k=0 n=64, of which Lanczos's
  products 0.105 / 0.013 (level 0: 10 products of Eigen's `Ap.noalias() = A * p`, 201 MB each, ~20 GB/s: one core's
  bandwidth); the block inverses 0.010, the post-smoother's copy 0.008 -> 0.000 with the fix. Eigen's product is
  parallel on the laptop (1M rows, 7 non-zeros per row: 6.1 ms on 1 thread, 4.3 on 4; `SparseMatrixOps::MultiplyInto()`
  5.4 / 3.7): why not there, not known.
- Before against after (the aggregation in parallel, the distributed setup of 2026-12-09/10): the setup x0.84 / x0.97 on
  1 x 32 (k=0 n=64 / k=2 n=32), x0.65 / x0.47 on 2 x 16, x0.64 / x0.44 on 4 x 8; the solve unchanged. The aggregation on
  1 x 32 at k=0 n=64: 0.274 -> 0.145 s, its order 0.103 -> 0.032 (estimated 0.02-0.03), its greedy 0.166 -> 0.098
  (estimated ~0.1).
- The padding against false sharing (nopad against after): without it the setup x1.05-1.08 at k=0 (1 x 8 to 4 x 8),
  mostly the condensation (1 x 16: 0.030 -> 0.061 s) and the chaining of P (0.065 -> 0.098); at k=2 and in the solve
  within the noise. Kept.
- `ParallelOrderMinLevelSize` on 1 x 32, k=0 n=64: 256 as 1024 (setup 0.86 s), 4096 x1.03. 1024 kept.
- Two nodes (job 3232854, two nodes `par`): the probe over UCX killed by its timeout (300 s) in the setup of the coarse
  solver, on 64 x 1; this round's `ucx_info -d` lists only the memory domains `self` and `tcp` (no InfiniBand, no shared
  memory). Over OFI's TCP, 64 x 1 against 32 x 1: the setup x0.75 / x0.85 (k=0 n=64 / k=2 n=32), the solve x1.42 /
  x1.02 (0.79 -> 1.13 s, 1.51 -> 1.54); weak, k=1 n=51 on 32 -> n=64 on 64: the solve 1.67 -> 2.89 s. The coarse matrix
  gathered on the process 0 instead of MUMPS (`-reproducibility on-fixed-nthreads`), k=0 n=64: the solve 0.79 -> 0.62 s
  on 32 x 1 (x0.79), 1.13 -> 0.59 on 64 x 1 (x0.52): MUMPS's coarse solve costs more than the second node gains, as
  expected with ~57k unknowns per process (it depends on the sizes per process and of the coarse problem).
- `perf stat`: no event counted (`run.pbs` cut the events' names at their digits: fixed for the next round).
- The jobs: job 1 1 h 48 of 3 h (per tree: build 2.5 min, threads 20 min, numa 3.6 min, threshold 1.4 min), peak
  18.5 GB; job 2 11 min of 45 (5 of them the UCX probe's timeout), 26.2 GB.

2026-12-26, the coarse solve on fewer processes (PBS job 3236770, `~/code/fhhos4-cluster/results/3236770`): four nodes
`par` (be-par133, 145, 150, 152), one tree `v1.6.0-17-g3ac19224-groups` (uncommitted: MUMPS on `ceil(N_c / R)`
processes, each the root of a group of consecutive processes whose rows it gathers, R from
`FHHOS4_COARSE_ROWS_PER_PROCESS`; the prototype and the literature: `.scratch/mpi/issues/14-...`). Cube-tet,
`-s fcglibuamg`, one process per core (`OMP_NUM_THREADS=1`), 32 processes per node, OFI over TCP across the nodes, best
of 2 (identical configurations within 2%); elapsed solve, then rank 0's "Coarse solve" (s), the iterations unchanged by
the coarse solver. N_c: the coarsest level's rows (stopped by `MinRowsPerProcess` = 50).

| Case, iterations | Coarse solver (MUMPS processes) | 32 x 1 | 64 x 1 | 128 x 1 |
|---|---|---|---|---|
| k=0 n=64, 26 / 26 / 25; N_c 802 / 1618 / 3040 | MUMPS on all | 0.773 / 0.168 | 1.152 / 0.571 | 1.437 / 0.945 |
| | MUMPS on one (R = 1e9) | 0.628 / 0.033 | 0.580 / 0.090 | 0.572 / 0.140 |
| | R = 2500 (1 / 1 / 2) | 0.628 / 0.032 | 0.593 / 0.093 | 0.695 / 0.241 |
| | R = 1000 (1 / 2 / 4) | 0.629 / 0.032 | 0.737 / 0.251 | 0.810 / 0.362 |
| | gathered on rank 0, Eigen | 0.606 / 0.013 | 0.557 / 0.071 | 0.565 / 0.123 |
| k=2 n=32, 33; N_c 1406 / 1459 / 1646 | MUMPS on all | 1.459 / 0.225 | 1.530 / 0.633 | 2.078 / 1.372 |
| | MUMPS on one (R = 1e9) | 1.292 / 0.063 | 0.954 / 0.094 | 0.823 / 0.149 |
| | R = 1000 (2) | 1.365 / 0.125 | 1.167 / 0.267 | 1.061 / 0.380 |
| | gathered on rank 0, Eigen | 1.273 / 0.032 | 0.937 / 0.067 | 0.786 / 0.101 |

- MUMPS on one process against MUMPS on all: the solve x0.81 / x0.50 / x0.40 at k=0 (32 / 64 / 128 processes), x0.89 /
  x0.62 / x0.40 at k=2; the coarse solve x0.15 / x0.11 at 128. Even on one node (32 x 1, k=0, 802 rows), MUMPS on all
  takes 5 times longer in the coarse solve. R = 10000 and 5000 give one process everywhere (as R = 1e9).
- Every MUMPS process added costs, at every N_c of the round: at k=0 on 128 processes (3040 rows) the coarse solve 0.14
  s on 1, 0.24 on 2, 0.36 on 4. Not the optimum of Buttari et al. (2.3-8.6k rows per process): there the factorization
  dominates, on InfiniBand; here the coarse level's visits of the K-cycle (latency over TCP).
- MUMPS on one process and Eigen on the gathered matrix (the reproducible modes): the same at k=0, the solve x1.05 with
  MUMPS at k=2 on 128 (the coarse solve 0.149 / 0.101).
- A larger coarsest level (`-min-rows-per-proc 200`, on 128 processes) does not pay: N_c 12375 at k=0, 10841 at k=2;
  the solve on one MUMPS process 0.769 (x1.34 against 50) and 0.937 (x1.14), on 3 (R = 5000) 0.826 and 1.144, on all
  1.465 and 1.862; the setup x1.9 at k=0 (0.23 -> 0.43 s). One process still beats 3 at ~11-12k rows.
- The setup: the factorization on all 128 processes 0.123 s, on one 0.023 (k=0): the setup 0.334 -> 0.230 s.
- With the coarse solve on one process, 32 -> 128 processes (4 nodes over TCP): the solve x0.91 at k=0, x0.64 at k=2;
  the coarse solve still 25% / 18% of it on 128 (the gather and scatter of each visit).
- InfiniBand: on these nodes the env's UCX lists `rc_mlx5`, `dc_mlx5`, `ud_mlx5` (devices `mlx5_0:1`, `ib0`; port
  active): on 2026-12-23 it listed only `self` and `tcp` (other `par` nodes). This round ran over OFI's TCP.
- The job: 35 min of 1 h 30 (build 2.7 min, MPI tests 1.3 min, the step coarse 30 min: as estimated), 32.6 GB on 4 nodes.

2026-12-30, the scaling curves of the library's documentation (`library/doc/performance.md`; PBS jobs 3239858 and
3239859, `~/code/fhhos4-cluster/results/3239858-3239859`; figures `scripts/perf/plot_curves.py`): one tree
`v1.6.0-24-g7ab9aae1-curves` (the commit and `-solver-threads`). Cube-tet, `-s fcglibuamg` with the program's values
of double precision, the paper's prolongation (`-coarsening-prolong 6`) and `KCycleMinimumOperatorReduction` 0 (not the
library's defaults: mixed precision, the harmonic extension and 2; `LibraryUAMG.cpp` passes every parameter), one
process per core, best of 2, elapsed setup / solve (s), iterations. Job 1: one node `par` (be-par117, 96 of its 128
cores), queue `smallq`, 1 h 48 of 4 h, 97 GB. Job 2: 32 nodes x 32 processes, queue `mediumq` (32 nodes: the first job
there), 14 nodes `par` and 18 `seq` (be-seq004 to 026, a type not seen before, its processor not recorded:
`machine.log` describes the first node; from 512 processes the runs use them), 3 h 03 of 6 h, 2.8 TB in all.
- **The network**: UCX hung again in MUMPS's setup on 1024 processes (killed after 180 s; between two nodes its
  `UCX_PROTO_INFO` chose `rc_mlx5` on `mlx5_0:1`); OFI's verbs worked: the whole job ran over InfiniBand, the first
  time. The step `tcp` skipped itself on any OFI (fixed: only on OFI's TCP): no comparison with TCP.
- **MPI weak scaling** (36k faces per process at k = 0, 1, n = 16 P^(1/3); 15.6k at k = 2, n = 12 P^(1/3)):

  | k | 1 | 32 | 256 | 512 | 1024 |
  |---|---|---|---|---|---|
  | 0 | 0.097 / 0.071, 23 | 0.212 / 0.314, 25 | 0.721 / 0.687, 27 | 1.415 / 1.305, 27 | crashed (MUMPS) |
  | 1 | 0.212 / 0.511, 26 | 0.412 / 1.460, 27 | 0.948 / 2.136, 29 | 1.615 / 3.190, 29 | 3.090 / 3.814, 30 |
  | 2 | 0.205 / 0.632, 31 | 0.401 / 2.093, 33 | 0.830 / 2.553, 35 | 1.270 / 3.084, 35 | 2.795 / 4.971, 35 |

  At 1024, k = 1: 6 levels, the coarsest of 31206 rows (stopped by `MinRowsPerProcess` = 50), MUMPS on 2 processes;
  rank 0's setup: the factorization 1.65 s (46%), "Others" 0.72 (20%), the coarse operators 0.86 (level 1: 21%); the
  solve: the coarse solve 2.09 s (55%), the smoothing 1.40. At 32 the coarse solve is 3% of the solve.
- **MPI strong scaling** (32 to 1024 processes): k=1 n=102 (28.8M unknowns) 3.70 / 15.41, 1.92 / 7.69, 1.15 / 3.61,
  0.95 / 2.15, 1.10 / 1.57, 2.37 / 1.04; k=0 n=102 1.85 / 3.17 to 2.26 / 0.57 (0.69-0.71 from 256 to 512); k=2 n=60 (64
  to 1024) 0.85 / 4.41 to 2.18 / 1.42 (the solve flat from 512). The setup's minimum at 128-256: from 512 its coarsest
  factorization, one MUMPS process on ~7-8k rows, takes 0.28 s on 256, 0.56 on 512, 1.09 on 1024 (the gather from all the
  processes, not the size), and "Others" (no timer) 0.11 s on 128 to 0.69 on 1024.
- **MPI x OpenMP** (P / 8 processes of 8 threads, `-ppn 4` on several nodes): on 1024 cores, k=1 1.02 / 2.24 (against
  3.09 / 3.81 on 1024 x 1), k=2 0.81 / 2.90 (2.80 / 4.97), k=0 0.70 / 0.74: 8 levels, the coarsest factorization 0.10 s,
  the coarse solve 0.23 s (10%). On 256 cores x0.52-0.70 (setup), x0.75-0.99 (solve); on one node 4 x 8 is 1-20% slower.
- **The coarse solve at 1024** (n=161; `CoarseSolverMaxRowsPerProcess` R, the MUMPS processes):

  | R (MUMPS processes) | k=1, 31206 rows | k=0, 28393 rows |
  |---|---|---|
  | 1e9 (1) | 3.675 / 5.412 | 3.403 / 2.892 |
  | 20000, the default (2) | 3.090 / 3.814 | crashed (signal 11 in MUMPS's setup, both runs) |
  | 5000 (7 / 6) | 2.718 / 2.575 | 2.457 / 1.179 |
  | 1000 (32 / 29) | 2.325 / 2.549 | 2.479 / 1.028 |
  | 0 (all) | MUMPS INFOG(1) = -9 after the 5 attempts | crashed (signal 11) |
  | gathered on rank 0, Eigen | 20.17 / 8.242 | 16.645 / 4.674 |

  Over InfiniBand at 1024 more MUMPS processes pay, unlike over TCP on 32-128 (2026-12-26): R = 1000 against the default
  at k=1, the setup x0.75 and the solve x0.67. The default R (20000) is to revisit, and the crash of k=0 on 2 MUMPS
  processes to find (Next ideas).
- **OpenMP** (job 1, `OMP_PLACES=cores OMP_PROC_BIND=close`, the assembly on the 96 cores, the solver on t threads by
  `-solver-threads`). Strong, t = 1 / 64 / 96: k=1 n=51 (3.7M) 9.18 / 31.65, 0.79 / 1.63 (11.6 and 19.4 times faster), 0.90 / 2.01;
  k=0 n=64 (2.4M) 9.22 / 10.31, 0.78 / 0.83, 0.90 / 1.12; k=2 n=40 (3.7M) 8.88 / 34.78, 0.75 / 2.30, 0.82 / 2.40: 96
  threads slower than 64. Weak (~113k unknowns per thread at k=1), t = 1 / 32 / 64: k=1 0.217 / 0.511, 0.912 / 2.166,
  2.165 / 3.384; on the same 32 cores, 32 MPI processes 0.412 / 1.460 (OpenMP's setup x2.2, solve x1.5). The assembly
  on t threads against on all 96 (`assembly_on_t`: where the blocks' pages are written first): k=0 n=64 t=1 9.11 / 10.26
  against 9.22 / 10.31, t=8 1.76 / 2.22 against 1.80 / 2.25; k=1 n=51 t=8 1.86 / 5.64 against 1.71 / 5.86: within 5%,
  `-solver-threads` keeps the curves valid. On 96 threads, n=73 (1.8M cells) threw `std::length_error` in the setup at
  k=0 and crashed at k=1: `Parallelism::Chunk()` and `BuildByRows()` computed `n * c` in 32 bits (3.6M rows on 768
  chunks), fixed 2026-12-30.
- **Meshes**: GMSH on rank 0, n=161 (18.7M cells) and its 32 parts 17 min (job 1); the partitions into P parts in job
  2, paid by the first run of each mesh: n=128 into 512 ~6 min, n=161 into 1024 ~19 min, n=121 into 1024 ~10 min (the
  cache now holds them: 33 GB).
- **code_aster** (`aster_scale`): every run failed at once: `aster_build` (job 1) wrote job 1's `PBS_NODEFILE` into
  code_aster's `mpiexec`, gone in job 2 (fixed: written at each step). No elasticity curves this round.
- The walltime: job 1 1 h 48 (estimated 1 h 45: `premesh` 44 min, `omp` 54 min), job 2 3 h 03 (estimated 3 h 25 with
  `aster_scale`, which took 3 s): `net` 3 min, `weak` 1 h 25 (with the partitions into 512 and 1024 parts),
  `strongnodes` 42 min, `hybrid` 21 min, `coarsesweep` 32 min: the steps other than `aster_scale` took longer than
  estimated.

2026-12-31, the coarse levels on rank 0 (`.scratch/coarse-levels-on-fewer-processes`, issue 02):
`Multigrid::RedistributeCoarseLevels` on (a temporary environment variable, reverted) against off, one node of the
laptop, plugged in, `-s fcglibuamg` (the program's values), `BLIS_NUM_THREADS=1`, interleaved, best of 2, elapsed setup
/ solve (s). Ratios are times on / times off (x0.5: twice faster). A large `-min-rows-per-proc` imitates many processes:
off, the distributed coarsening stops at a level of 10-58k rows, factorized by MUMPS; on, that level is gathered on rank
0, which coarsens it on down to `CoarseMatrixMaxRows` (1000) while the other ranks wait. The same iterations (24 at k=0,
26 at k=1). Scripts and logs: `build-mpi/bench_coarse_on_root/` (`run.sh`).

| Case | P x threads | off | on | ratios |
|---|---|---|---|---|
| Cube-tet k=0 n=32, `-min-rows-per-proc 5000`: 10.2k rows gathered, 3 -> 5 levels | 4 x 2 | 0.750 / 0.820 | 0.491 / 0.585 | x0.65 / x0.71 |
| | 8 x 1 | 0.903 / 0.869 | 0.493 / 0.602 | x0.55 / x0.69 |
| Cube-tet k=1 n=32, `-min-rows-per-proc` 15000 / 7500: 57.8k rows gathered, 3 -> 6 levels | 4 x 2 | 2.451 / 3.219 | 0.973 / 2.759 | x0.40 / x0.86 |
| | 8 x 1 | 2.856 / 3.257 | 1.107 / 2.950 | x0.39 / x0.91 |

- The coarse levels (from the gathered one, level 2; rank 0's table, the runs of the second round): the setup, MUMPS's
  factorization against rank 0's levels, k=0 0.36 -> 0.03 s (4 x 2), 0.48 -> 0.05 (8 x 1); k=1 1.67 -> 0.11, 2.08 ->
  0.24. The solve, MUMPS's solves against rank 0's levels: k=0 0.38 -> 0.11 s, 0.42 -> 0.15; k=1 0.96 -> 0.45, 1.01 ->
  0.70 (rank 0 on one thread: 15.6 ms per visit of the 57.8k-row level with its coarser levels).
- Visits, off (MUMPS) / on (levels 2 to the coarsest): k=0 31 / 39-42 (4 x 2), 31 / 41 (8 x 1); k=1 28 / 46, 58, 59,
  59 (4 x 2), 28 / 45, 63, 64, 64 (8 x 1). The K-cycle visits rank 0's levels 1.5-2.3 times as often as MUMPS's
  coarsest, and level 1 also a little more (28-31 -> 32-33: its second iteration, the correction no longer exact).
- The gather and the scatter of each visit (timed as level 2's coarse solve) are within the 2% of the tables: no
  persistent buffers needed at these visits.
- Peak memory per process at k=1 on 4 x 2: off 0.82-0.97 GB, on 0.82-0.85 GB (MUMPS's factors gone).
- Off on 4 x 2 without `BLIS_NUM_THREADS=1`, MUMPS's solves took 3.58 s (115 ms per visit, against 12 ms with it):
  BLIS's threads on the cores of the processes (`scripts/cluster/run.pbs` sets it).
- At 1024 processes on the cluster, the coarsest at k=1 (31.2k rows) took 1.65 s to factorize and 2.09 s to solve
  (2026-12-30 above): the gather from 1024 processes, the wait of the other ranks and the visits on rank 0 are to measure
  there (issue 03).

2026-12-31, the round of the library's defaults (PBS jobs 3240742, 3240743, 3240744,
`~/code/fhhos4-cluster/results/3240742-3240743-3240744`; figures `~/code/fhhos4-cluster/plots/3240742-3240743-3240744`,
`scripts/perf/plot_curves.py`): one tree `v1.6.0-28-g140f0042-diag` (the commit and diagnostics:
`diag-v1.6.0-28-g140f0042.patch` there). Cube-tet, `-s fcglibuamg -uamg-library-defaults` (mixed precision, the
harmonic extension, `KCycleMinimumOperatorReduction` 2: the times don't compare with 2026-12-30's), whole nodes of 128
cores, one process per core, best of 2, elapsed setup / solve (s), iterations. Ratios are times / times of the reference
named (x0.5: twice faster). Job 1: one node `par` (be-par148, idle at the start), 1 h 01 of 2 h 30, 45.6 GB. Jobs 2 and
3: the same 8 nodes, 6 `par` (be-par148, 152, 153, 154, 157, 158) and 2 `seq` (be-seq033, 035), one after the other
(PBS started job 3 when job 2 ended, both submitted to start after job 1); job 2 2 h 26 of 4 h, 2.3 TB; job 3 3 h 11 of
4 h, at its memory limit (8 x 512 GB).
- **The nodes**: the `seq` nodes have `par`'s processor (2x EPYC 9534, 128 cores) and 1.5 TB of memory (768 GB on
  `par`): the curves over several nodes are on one processor type.
- **The network**: UCX hung again in MUMPS's setup (the probe, k=0 n=16 on 1024 processes, MUMPS on 3 of them; killed
  after 180 s); OFI's verbs kept, as on 2026-12-30.
- **A 32-bit overflow at 1024 processes, k = 1, 2**: `Level::OperatorNonZeros()` returns `BigNumber` (32 bits in the
  default build), and level 0's non-zeros exceed 2^31 (2.34e9 at k=1 n=161, 4.00e9 at k=2 n=121). The operator
  complexity printed 0.758 and 0.326, and the K-cycle rule read level 1 as "-7.5 / -2.7 times smaller" than level 0:
  one iteration of the K-cycle at level 1 instead of two. The 1024-process points of k = 1, 2 (`weak`, `hybrid`,
  `coarsesweep`) ran that weaker cycle: 32 / 37 iterations against 30 / 35 at 512. Every other run is below 2^31.
  Fixed the same day (`GlobalNumber`).
- **MPI weak scaling** (n = 16 P^(1/3) at k = 0, 1; 12 P^(1/3) at k = 2):

  | k | 1 | 8 | 32 | 128 (1 node) | 256 | 512 | 1024 |
  |---|---|---|---|---|---|---|---|
  | 0 | 0.088 / 0.078, 23 | 0.146 / 0.178, 25 | 0.193 / 0.275, 27 | 0.317 / 0.511, 29 | 0.708 / 0.735, 28 | 1.566 / 1.414, 29 | failed (MUMPS) |
  | 1 | 0.215 / 0.391, 26 | 0.302 / 0.719, 27 | 0.363 / 0.923, 28 | 0.511 / 1.216, 30 | 0.883 / 1.470, 30 | 1.695 / 2.226, 30 | 2.512 / 2.937, 32 (overflow) |
  | 2 | 0.215 / 0.548, 31 | 0.307 / 1.074, 33 | 0.347 / 1.235, 34 | 0.444 / 1.407, 34 | 0.787 / 1.693, 35 | 1.324 / 2.010, 35 | 2.446 / 2.886, 37 (overflow) |

  Within the node the times grow slowly from 8 processes; the steps from 256 on are the coarsest level's (below).
- **The coarsest factorization off the node**: rank 0's "Factorization (coarsest level)" (one MUMPS process, the gather
  of the rows from all the processes included) takes 0.01-0.03 s on 128 processes (1.7-4.2k rows), then 0.17-0.35 s on
  256, 0.54-0.88 s on 512, 1.22-1.48 s on 1024, whatever the rows (7.0k-14.1k in `strongnodes`): ~1.2-1.4 ms per process
  outside rank 0's node (128 x 8 on 8 nodes: 0.14 s for its 112 such processes, the same rate). Hypothesis: the first
  message of each remote process to rank 0 opens their connection (OFI's verbs connect lazily), once per process: in
  code_aster's runs at 1024 (Code_Aster, "Against HPDDM on the cluster, scaling"), fhhos4's second setup in the same
  processes 1.77 s against 2.42. With groups (R < rows: each root gathers from consecutive processes, on its node), k=1
  on 256 at R = 1000: 0.045 s against 0.244.
- **The crash of k=0 on 1024** (MUMPS on 2 processes, 28393 rows with the program's values, 36174 with the library's):
  in MUMPS's factorization, never its analysis (METIS 0.34 s, or AMD: both pass), and not the same failure on the same
  input: `INFOG(1)` = -40 (a non-positive pivot in the root front, factorized by ScaLAPACK: pivot 1907, 1489; the
  smallest pivot outside the root 5.3e-7) or signal 11 in `dmumps_arrow_try_treat_recv_buf_` (the distribution of the
  matrix's entries to the fronts, `dmumps_fac_dist_arrowheads_omp_`, on rank 0 or 512: MUMPS's two processes). On all the
  processes (R = 0): `INFOG(1)` = -9, then signal 11 in `MPI_Unpack()` within `dmumps_process_node_`. The same matrix
  factorizes on 1 process (2026-12-30) and on 7 to 37 (R = 1000-5000, both rounds), and k=1's 33k rows and k=0's 8.8k
  pass on 2: not the matrix. Received data corrupted, by MUMPS on 2 processes or by the transport (Next ideas).
- **The coarse solve's processes** (`CoarseSolverMaxRowsPerProcess` R, MUMPS on ceil(rows / R) processes; 20000, the
  default, is `weak`'s run):

  | P, k (coarsest rows) | R = 20000 | 5000 | 2500 | 1000 |
  |---|---|---|---|---|
  | 256, k=0 (8835) | 0.708 / 0.735 | 0.544 / 0.646 | 0.522 / 0.600 | 0.591 / 0.580 |
  | 256, k=1 (7772) | 0.883 / 1.470 | 0.738 / 1.347 | 0.706 / 1.425 | 0.701 / 1.359 |
  | 256, k=2 (3496) | 0.787 / 1.693 | 0.775 / 1.666 | 0.623 / 1.772 | 0.621 / 1.600 |
  | 512, k=0 (17461) | 1.566 / 1.414 | 0.961 / 0.752 | 1.084 / 0.764 | 1.046 / 0.806 |
  | 512, k=1 (15882) | 1.695 / 2.226 | 1.128 / 1.670 | 1.266 / 1.573 | 1.149 / 1.554 |
  | 512, k=2 (7480) | 1.324 / 2.010 | 0.996 / 1.874 | 1.036 / 1.810 | 0.831 / 1.874 |
  | 1024, k=0 (36174) | failed | 1.691 / 1.145 | 1.837 / 1.088 | 1.891 / 1.028 |
  | 1024, k=1 (33008), overflow | 2.512 / 2.937 | 2.273 / 2.311 | 2.015 / 1.873 | 2.004 / 1.905 |
  | 1024, k=2 (15431), overflow | 2.446 / 2.886 | 1.394 / 1.975 | 1.550 / 2.101 | 1.161 / 2.176 |

  R = 1000 against the default at every point: setup x0.47-0.83, solve x0.57-0.95; 1000, 2500 and 5000 within ~15% of
  each other. One node (P <= 128) not measured with R = 1000.
- **MPI strong scaling** (32 to 1024 processes): k=1 n=102 (28.8M unknowns) 3.29 / 10.47, 1.77 / 5.18, 0.93 / 2.38,
  0.89 / 1.52, 1.10 / 1.07, 1.82 / 0.90 (the solve 11.6 times faster on 32 times the cores); k=0 n=102 1.67 / 2.31,
  0.88 / 1.21, 0.54 / 0.72, 0.72 / 0.74, 1.06 / 0.65, 1.74 / 0.60; k=2 n=60 (64 to 1024) 0.78 / 2.75, 0.44 / 1.36,
  0.70 / 1.17, 1.01 / 0.94, 1.83 / 1.03. The setup's minimum on one node (128): beyond, the coarsest factorization
  above, 68% of the setup at 1024.
- **MPI x OpenMP** (P / 8 processes of 8 threads, against `weak`'s P x 1):

  | Cores | k=0 | k=1 | k=2 |
  |---|---|---|---|
  | 128 (16 x 8) | 0.292 / 0.485 (0.317 / 0.511) | 0.559 / 1.168 (0.511 / 1.216) | 0.460 / 1.379 (0.444 / 1.407) |
  | 256 (32 x 8) | 0.407 / 0.549 (0.708 / 0.735) | 0.675 / 1.310 (0.883 / 1.470) | 0.535 / 1.545 (0.787 / 1.693) |
  | 512 (64 x 8) | 0.503 / 0.612 (1.566 / 1.414) | 0.798 / 1.388 (1.695 / 2.226) | 0.620 / 1.714 (1.324 / 2.010) |
  | 1024 (128 x 8), overflow at k >= 1 | 0.727 / 0.819 (failed) | 1.178 / 1.741 (2.512 / 2.937) | 0.807 / 1.857 (2.446 / 2.886) |

  On one node the same; from 2 nodes the hybrid's setup x0.32-0.76, solve x0.43-0.91 of pure MPI's.
- **OpenMP on one node** (`omp`: one process, the threads bound, the solver on t threads, the rest of the program on
  128). Strong, t = 1 / 64 / 128: k=0 n=64 8.34 / 8.20, 0.68 / 0.74, 0.84 / 1.26; k=1 n=51 8.83 / 24.46, 0.62 / 1.50
  (14.2 and 16.3 times faster), 0.76 / 2.12; k=2 n=40 9.69 / 39.62, 0.61 / 2.25, 0.65 / 2.39: 128 threads slower than
  64, as 96 on 2026-12-30. Weak (n = 16 t^(1/3)), t = 1 / 8 / 64 / 128: k=1 0.217 / 0.386, 0.382 / 0.735, 1.148 / 3.004,
  4.033 / 10.78. From 64 to 128 threads the work doubles and the times x3.5: the condensation 0.30 -> 1.69 s, the
  smoothing 1.32 -> 5.75 s; on the same 128 cores, 128 processes 0.511 / 1.216 (OpenMP's setup x7.9, solve x8.9 of
  theirs). On 8 cores (one CCD) the solves equal (0.735 / 0.719 on 8 processes), the setup x1.26. The second processor's
  threads: NUMA (Next ideas, "The NUMA follow-ups"). n=81 on 128 threads ran (`Parallelism::Chunk()`'s overflow fixed on
  2026-12-30). The assembly on t threads (`assembly_on_t`) against on 128: k=0 n=64 t=1 8.15 / 8.13 against 8.34 / 8.20,
  t=8 1.61 / 1.51 against 1.62 / 1.50; k=1 n=51 t=8 1.66 / 3.52 against 1.55 / 3.58: within 7%.
- **Memory bandwidth** (`memory`, be-par148): the threads bound, the pages placed by all, stream 9.8 GB/s on 1 thread,
  48 on 8 (one CCD), 221 on 64 (one processor), 553 on 128 (410 unbound); the pages placed by one thread, 77-88 GB/s
  whatever the threads (one NUMA node's).
- **The setup's "Others"** (the diagnostics): at the library's defaults, "Others" 0.03-0.10 s (2-5% of the setup) from
  256 to 1024 processes; the largest diagnostic phase, the rest of each level's setup, 0.05-0.16 s (3-9%); the others
  under 2% (not printed). 2026-12-30's 0.72 s at 1024 (the program's values) is not seen at these defaults.
- The walltime: job 1 1 h 01 (estimated 1 h 15): `build` 2.7 min, `mpi` 6 min (the partition of n=16 into 128 parts),
  `aster_build` 1.7 min, `omp` 50 min. Job 2 2 h 26 (estimated 2 h 35): `net` 3.3 min (the UCX probe's 3 min timeout),
  `weak` 46 min, `strongnodes` 27 min, `crash` 2 min, `hybrid` 22 min, `coarsesweep` 46 min. Job 3 3 h 11 (estimated
  1 h 20): `aster_probe` 4 min, `aster_scale` 3 h 08, of which code_aster's meshes 2 h 50 (82M 72 min, 10.3M on 256
  processes 35 and 37 min). The round: 6 h 40 instead of ~4 h 10, jobs 2 and 3 one after the other.

2026-12-31, the round of the coarse levels on rank 0 (PBS jobs 3241363, 3241364, 3241365, 3241366,
`~/code/fhhos4-cluster/results/3241363-3241364-3241365-3241366`; figure `mpi_weak.svg` in
`~/code/fhhos4-cluster/plots/3241363-3241364-3241365-3241366`, `scripts/perf/plot_curves.py`, with the points of 1 to
128 processes of 2026-12-31 above): one tree `v1.6.0-36-geb7d7bc2` (the commit, `gather_latency.cpp` and `run.pbs`).
Cube-tet, `-s fcglibuamg -uamg-library-defaults`, whole nodes of 128 cores, one process per core, best of 2, elapsed
setup / solve (s), iterations. M is `-min-rows-per-proc` (`MinRowsPerProcess`), R `-coarse-solver-max-rows-per-proc`
(`CoarseSolverMaxRowsPerProcess`), "the switch" `-redistribute-coarse-levels 1` (stage 1 of
`.scratch/coarse-levels-on-fewer-processes`). Ratios are times / times of the reference named (x0.5: twice faster).
Job 1 (build, MPI tests): be-par047, 4 min. Job 2: 8 nodes, 7 `par` (be-par047, 158, 159, 165-168) and be-seq002,
2 h 17 of 3 h 30, 1.07 TB. Job 3: be-seq014, 1 h 29 of 2 h 15, 75 GB. Job 4: be-seq015, 1 h 13 of 2 h, 109 GB. Every
node idle at the start; jobs 2-4 started together, 5 min after job 1.
- **The network**: OFI's verbs (no UCX probe since this round); the MPI tests passed (job 1).
- **The gathers to rank 0** (`gather`, `scripts/perf/gather_latency.cpp`, 30 doubles per process, rank 0's times):

  | Processes | first gather, verbs | the next ones | first, TCP | the next ones | gather + scatter per visit, verbs / TCP | split by node, verbs / TCP |
  |---|---|---|---|---|---|---|
  | 128 (1 node) | 1.0 ms | 0.3 ms | 1.0 ms | 0.2-0.3 ms | 0.27 / 0.25 ms | 1.2 / 1.4 ms |
  | 256 | 162 ms | 0.3-0.4 ms | 4.4 ms | 0.9 ms | 0.44 / 1.75 ms | 1.9 / 3.3 ms |
  | 512 | 504 ms | 0.6-0.8 ms | 12.6 ms | 2.3-2.5 ms | 0.85 / 4.86 ms | 11 / 4.9 ms |
  | 1024 | 1142 ms | 1.6-1.8 ms | 31.8 ms | 5.3-5.5 ms | 1.53 / 11.1 ms | 57 / 7.1 ms |

  Only the first gather pays: ~1.3 ms per process outside rank 0's node, over verbs (its connections opened by the
  first message: 2026-12-31's hypothesis confirmed); TCP connects 36 times faster at 1024, but its messages are slower
  (each visit 7 times). A gather within each node: 0.6 ms, the first as the next, on both. A client solving several
  systems in the same processes pays the connections once; the first setup pays them in every gather from all the
  processes to one: the coarsest factorization at R = 20000 (1.2-1.5 s at 1024 on 2026-12-31: these connections) and
  the switch.
- **MPI weak scaling** (the library's defaults, M = 50, R = 20000; the overflow of 2026-12-31 fixed): k=1 0.916 / 1.507,
  30 (256), 1.720 / 2.156, 30 (512), 2.695 / 2.838, 30 (1024); k=2 0.782 / 1.697, 35, 1.307 / 2.032, 35, 2.393 /
  3.304, 35; k=0 0.732 / 0.740, 28, 1.544 / 1.429, 29, failed at 1024 (MUMPS on 2 processes, `INFOG(1)` = -40, both
  runs, the third round). The iterations flat from 128 processes (k=1 30, k=2 34-35, k=0 28-29); the 256-512 points
  within 4% of 2026-12-31's. On one node (job 3): k=0 0.187 / 0.272 (32), 0.239 / 0.356 (64), 0.328 / 0.551 (128);
  k=1 0.363 / 0.920, 0.436 / 1.012, 0.524 / 1.333; k=2 0.352 / 1.242, 0.421 / 1.374, 0.448 / 1.397.
- **The coarse levels: the parameters (stage 0) against the switch (stage 1)**, 8 nodes; "off" is MUMPS on
  ceil(rows / 1000) processes (R = 1000); the coarsest rows (or those gathered on rank 0) at M = 50 / at M = 20 and 10:

  | P, k, iterations (rows) | default (M = 50, R = 20000) | off, M = 50 | off, M = 20 | off, M = 10 | switch, M = 50 | switch, M = 20 | switch, M = 10 |
  |---|---|---|---|---|---|---|---|
  | 256, k=0, 28 (8835 / 1931) | 0.732 / 0.740 | 0.592 / 0.584 | 0.553 / 0.500 | 0.548 / 0.494 | 0.641 / 0.550 | 0.656 / 0.459 | 0.657 / 0.470 |
  | 256, k=1, 30 (7772 / 2023) | 0.916 / 1.507 | 0.732 / 1.375 | 0.808 / 1.366 | 0.794 / 1.305 | 0.821 / 1.277 | 0.868 / 1.253 | 0.858 / 1.232 |
  | 256, k=2, 35 (3496) | 0.782 / 1.697 | 0.617 / 1.657 | 0.622 / 1.772 | 0.631 / 1.673 | 0.742 / 1.598 | 0.752 / 1.679 | not fired: 0.786 / 1.627 |
  | 512, k=0, 29 (17461 / 4185) | 1.544 / 1.429 | 1.074 / 0.746 | 0.886 / 0.615 | 0.906 / 0.665 | 1.150 / 0.839 | 1.215 / 0.579 | 1.253 / 0.613 |
  | 512, k=1, 30 (15882 / 3576) | 1.720 / 2.156 | 1.122 / 1.541 | 0.969 / 1.415 | 0.960 / 1.395 | 1.359 / 1.540 | 1.588 / 1.434 | 1.392 / 1.497 |
  | 512, k=2, 35 (7480) | 1.307 / 2.032 | 0.791 / 1.924 | 0.824 / 1.832 | 0.806 / 1.868 | 1.217 / 1.923 | 1.202 / 1.792 | not fired: 1.340 / 2.096 |
  | 1024, k=0, 30 (36174 / 8665) | failed | 1.928 / 1.079 | 1.419 / 0.827 | 1.446 / 0.816 | 2.321 / 1.708 | 2.264 / 1.005 | 2.476 / 1.018 |
  | 1024, k=1, 30 (33008 / 7770) | 2.695 / 2.838 | 2.142 / 1.813 | 1.417 / 1.574 | 1.460 / 1.585 | 2.547 / 2.554 | 2.529 / 1.639 | 2.572 / 1.619 |
  | 1024, k=2, 35 (15431) | 2.393 / 3.304 | 1.207 / 2.168 | 1.187 / 2.249 | 1.247 / 2.208 | 2.368 / 2.376 | 2.044 / 2.636 | not fired: 2.445 / 3.243 |

  - Stage 0 wins: M = 20 with R = 1000 against the default, setup x0.50-0.88 and solve x0.43-0.91 from 256 to 1024
    (k=2 at 256: solve x1.04), x0.53 / x0.55 at k=1 on 1024; and k=0 runs at 1024 (MUMPS on 9 processes). Off, M = 10
    and 20 make the same levels (their times within 8%: noise); M = 20 against 50 at R = 1000, k = 0, 1 (k=2 makes the
    same levels): setup x0.66-0.86, solve x0.77-0.92 at 512-1024; at 256 x0.93 / x0.86 (k=0), x1.10 / x0.99 (k=1).
  - The switch loses on 8 nodes: against off at the same M = 20, setup x1.07-1.21 (256), x1.37-1.64 (512), x1.60-1.78
    (1024), the excess (0.06-0.13, 0.33-0.62, 0.85-1.11 s) about the first gather's connections above (0.16, 0.50, 1.14
    s). The solve x0.92-0.95 at 256, x0.94-1.01 at 512, x1.04-1.22 at 1024: rank 0's levels visited 1.2-1.7 times as
    often as the coarsest (k=0, M = 10, 1024: 152 visits at 2.8 ms, the gather and the scatter ~1.5 ms of it, against
    MUMPS's 100 at 3.5 ms on 9 processes; level 4 114 visits instead of 100). At M = 50, rank 0 coarsens 33k rows on
    one core: 7-8 ms per visit (k=1, 1024).
  - "Not fired": at k=2 with M = 10 the distributed coarsening stalls first ("the mesh cannot be coarsened any more":
    2077 cells on 1024 processes, 15431 rows > 10 P): no gather, MUMPS on one process (the switch's runs keep R =
    20000). The switch only fires on a level that the size rule makes the coarsest, not on a stall.
- **The weak curve at M = 20, R = 1000** (the runs above, read on 2027-01-01; figure `weak_old_new_defaults.png` and its
  script `weak_defaults.py` in the plots' directory; rank 0's timers, the best run): from 128 to 1024 processes, the
  solve without the coarse solve k=0 0.39, 0.38, 0.41, 0.47 s, k=1 1.16, 1.19, 1.20, 1.21, k=2 1.29, 1.58, 1.49, 1.61;
  the coarse solve (MUMPS's solves with their gathers and scatters) k=0 0.056, 0.106, 0.200, 0.350 s, k=1 0.063, 0.156,
  0.197, 0.353, k=2 0.118, 0.175, 0.326, 0.619: it doubles with the processes, 23-43% of the solve at 1024 (at the old
  defaults 1.49 and 1.54 s at k = 1, 2, 47-53%). The coarsest factorization k=2 0.010, 0.020, 0.075, 0.284 s. The setup
  x2.8-4.9 from 128 to 1024, at 1024 53-55% at level 0 (k=0) or level 1 (k=1), the factorization 3-23%.
- **One node** (job 3, 32-128 processes; the gathered level 323-4219 rows): at 32 every column within 2%; off M = 20
  against the default, at 64 and at 128: k=0 x0.95 / x0.94 and x0.92 / x0.81, k=1 x0.98 / x1.04 and x0.98 / x0.93, k=2
  x0.99 / x1.00 and x1.00 / x1.02. R = 1000 at M = 50 against the default: setup x0.96-1.01, solve x0.94-1.07. The
  switch against off at the same M: setup x0.95-1.01, solve x0.83-1.03. R = 1000 and M = 20 cost nothing on one node.
- **MPI x OpenMP** (P / 8 processes of 8 threads, `-ppn 16`), without / with the switch (gathered: 539-3588 rows):

  | Cores | k=0 | k=1 | k=2 |
  |---|---|---|---|
  | 256 (32 x 8) | 0.413 / 0.548, 0.408 / 0.543 (30) | 0.665 / 1.326, 0.643 / 1.304 (30) | 0.533 / 1.560, 0.526 / 1.533 (35) |
  | 512 (64 x 8) | 0.503 / 0.605, 0.492 / 0.558 (30) | 0.765 / 1.408, 0.766 / 1.403 (30) | 0.628 / 1.676, 0.629 / 1.592 (35) |
  | 1024 (128 x 8) | 0.748 / 0.792, 0.720 / 0.654 (31) | 0.986 / 1.593, 1.016 / 1.549 (31) | 0.814 / 1.883, 0.766 / 1.776 (35) |

  The switch helps the hybrid a little (setup x0.94-1.03, solve x0.83-1.00): 128 processes to gather from, 8 threads
  on rank 0. Against pure MPI's best (off, M = 20) at 1024: setup x0.53 / x0.70 / x0.69 (k = 0, 1, 2), solve x0.96 /
  x1.01 / x0.84: the solve at k=1 the same. The setup's gap at k=1 is level 1's (the h-coarsening of k=0's 37M rows;
  the coarse operators, 0.77 s of the setup in all): 0.74 s on 1024 x 1 against 0.32 s on 128 x 8.
- **OFI's TCP** (`tcp`, k=1 on 1024, the defaults): 2.128 / 4.968 against verbs' 2.695 / 2.838: setup x0.79 (the
  connections), solve x1.75.
- **k=0 with twice the cells per process** (job 4, `WEAK_N0_K0=20`, n = 20 P^(1/3)): 0.170 / 0.160, 24 (1 process);
  0.196 / 0.186, 24 (2); 0.224 / 0.222, 25 (4); 0.271 / 0.341, 26 (8); 0.308 / 0.442, 28 (16); 0.337 / 0.455, 28 (32);
  0.421 / 0.576, 28 (64); 0.521 / 0.689, 29 (128). Against n0 = 16 (one process: 2026-12-31's run): x1.9 / x2.1 on
  one process (the work), x1.6 / x1.25 on 128; the weak efficiency on the node (time on 1 / on 128) from 27% / 14% to
  33% / 23%.
- **Meshes** (`premesh`, job 4): every mesh of n0 = 12, 16, 20 up to 1024 processes in the cache but n=202 (37M
  cells, n0 = 20 at 1024): GMSH meshed it (cached), then its partition into 128 parts threw `std::bad_array_new_length`
  after 31 min; n=161 (18.7M cells) passes: a 32-bit size in GMSH's partitioner, probably. The longest of the others:
  n=160 17 min, n=127 8 min, n=128 3 min (GMSH's mesh, or only the partition into 128 parts).
- The walltime: job 2 2 h 17 (estimated 2 h 30): `net` 14 s, `gather` 22 s, `weak` 16 min, `redistribute` 1 h 33 (108
  runs, ~50 s each), `hybrid` 27 min, `tcp` 1 min. Job 3 1 h 29 (1 h 25): `weak` 13 min, `redistribute` 1 h 16 (~42 s
  per run). Job 4 1 h 13 (1 h 10): `weak` 8 min, `premesh` 1 h 05 (n=202 31 min to its failure). The round 2 h 21
  (estimated 2 h 40): PBS gave the 10 nodes at once.

2027-01-01, the round of the weak curves up to 4096 processes (PBS jobs 3241926 to 3241930,
`~/code/fhhos4-cluster/results/3241926-3241927-3241928-3241929-3241930`; figures `mpi_weak.svg`, `mpi_strong.svg` in
`~/code/fhhos4-cluster/plots/3241926-3241927-3241928-3241929-3241930` and `library/doc/img/`,
`scripts/perf/plot_curves.py`): one tree `v1.6.0-39-g379b97cc` (the switch's gathers in two hops,
`GatherOnRootByNodes`; the library's defaults M = 20, R = 1000). Cube-tet, `-s fcglibuamg -uamg-library-defaults`,
whole `par` nodes, one process per core, best of 2, elapsed setup / solve (s), iterations. M is
`-coarse-level-min-rows-per-proc`, R `-coarse-solver-max-rows-per-proc`; "stage 0" these defaults, "the switch"
`-redistribute-coarse-levels 1` at the same M. Ratios are times / times of the reference named (x0.5: twice faster).
Job 1 (build, MPI tests): be-par021, 4 min. Job 2: be-par021, 1 h 14 of 1 h 45, 115 GB. Job 3: 8 nodes (be-par072 to
079), 2 h 03 of 3 h, 1.07 TB. Job 4: 16 nodes, killed by its walltime (1 h 30). Job 5: 32 nodes, started 2 h 03 after
the others (when job 3 ended: PBS had 25 nodes `par` free, not 57), killed by its walltime (3 h). OFI's verbs in jobs
3 and 4; job 5 on UCX (below).
- **2048 and 4096 processes: no measurement.** Every run of jobs 4 and 5 was killed by `run.pbs`'s timeout per run
  (`TIMEOUT=1200` in `scale()`) while rank 0 partitioned the mesh with GMSH (n=127 into 2048 parts, n=160 into 4096;
  estimated 16-20 and 50-80 min when the round was prepared: at or beyond the timeout, which was not raised). A killed
  run leaves no partition in the cache: each repetition started over (job 4: 4 runs of 20 min; job 5: 7). Job 5's
  probe of step `net` (k=0 n=32, ~154k cells, into 4096 parts) was killed by its own timeout (300 s) in the partition
  too, while job 4's (n=25, ~73k cells, into 2048 parts) took ~2 min: GMSH's partition costs with the parts even on a
  small mesh. Without `mpi.env`, job 5's next steps ran on MPICH's default netmod, UCX.
- **The gathers to rank 0 up to 4096** (`gather`, job 5, over UCX; 30 doubles per process, rank 0's times, ms):

  | Processes | first gather | gather + scatter per visit | two hops: split by node | two hops: the second hop's first gather | two hops: per visit | TCP: first gather | TCP: per visit |
  |---|---|---|---|---|---|---|---|
  | 128 (1 node) | 1.0 | 0.24 | 1.8 | 0.002 | 0.26 | 1.0 | 0.24 |
  | 256 | 2.8 | 0.51 | 5.4 | 8.0 | 0.29 | 4.1 | 1.97 |
  | 512 | 3.5 | 0.99 | 12.7 | 4.5 | 0.37 | 13.0 | 4.88 |
  | 1024 | 4.0 | 3.29 | 26.4 | 11.8 | 0.42 | 32.1 | 11.5 |
  | 2048 | 3.8 | 3.96 | 39.1 | 33.0 | 0.55 | 90.7 | 25.9 |
  | 4096 | 26.0 | 8.24 | 81.2 | 77.5 | 0.63 | 281 | 56.9 |

  In two hops, a visit's gather and scatter stays under 0.65 ms up to 4096 processes (x0.13 of one hop at 1024, x0.08
  at 4096); the setup pays the split by node and the second hop's first gather instead (81 and 78 ms at 4096). UCX's
  first gather costs little (4 ms at 1024, against 1142 ms over OFI's verbs on 2026-12-31): the connections opened by
  the first gather are OFI's verbs' cost (`verbs;ofi_rxm`), not InfiniBand's; but UCX hung in MUMPS's setup in three
  rounds, and its visits in one hop cost twice verbs' at 1024 (3.3 ms against 1.5).
- **The weak curves at the new defaults** (question 1; n0 = 16, k=2 n0 = 12: the library page's; n0 = 10 for every
  degree; jobs 2 and 3):

  | P | n0 = 16: k=0 | k=1 | k=2 (n0 = 12) | n0 = 10: k=0 | k=1 | k=2 |
  |---|---|---|---|---|---|---|
  | 1 | 0.088 / 0.078, 23 | 0.215 / 0.394, 26 | 0.215 / 0.548, 31 | 0.023 / 0.019, 21 | 0.050 / 0.078, 24 | 0.134 / 0.321, 31 |
  | 2 | 0.097 / 0.094, 24 | 0.212 / 0.418, 26 | 0.219 / 0.668, 32 | 0.030 / 0.029, 22 | 0.064 / 0.109, 26 | 0.147 / 0.409, 31 |
  | 4 | 0.104 / 0.109, 24 | 0.224 / 0.450, 26 | 0.235 / 0.698, 31 | 0.029 / 0.030, 23 | 0.062 / 0.123, 26 | 0.147 / 0.466, 32 |
  | 8 | 0.144 / 0.182, 25 | 0.298 / 0.716, 27 | 0.296 / 1.045, 33 | 0.052 / 0.067, 24 | 0.087 / 0.189, 26 | 0.185 / 0.613, 32 |
  | 16 | 0.161 / 0.229, 27 | 0.330 / 0.828, 27 | 0.333 / 1.151, 33 | 0.062 / 0.082, 26 | 0.098 / 0.213, 26 | 0.207 / 0.686, 32 |
  | 32 | 0.192 / 0.268, 27 | 0.364 / 0.921, 28 | 0.350 / 1.225, 34 | 0.067 / 0.100, 26 | 0.107 / 0.254, 27 | 0.219 / 0.747, 33 |
  | 64 | 0.226 / 0.334, 28 | 0.413 / 1.058, 28 | 0.415 / 1.484, 34 | 0.084 / 0.127, 26 | 0.129 / 0.285, 27 | 0.250 / 0.852, 34 |
  | 128 | 0.312 / 0.477, 29 | 0.497 / 1.221, 30 | 0.446 / 1.501, 34 | 0.121 / 0.203, 27 | 0.167 / 0.367, 27 | 0.293 / 0.941, 34 |
  | 256 | 0.553 / 0.494, 28 | 0.790 / 1.357, 30 | 0.628 / 1.630, 35 | 0.298 / 0.229, 27 | 0.343 / 0.418, 28 | 0.438 / 0.989, 34 |
  | 512 | 0.898 / 0.615, 29 | 0.941 / 1.414, 30 | 0.808 / 1.864, 35 | 0.421 / 0.260, 28 | 0.477 / 0.475, 29 | 0.607 / 1.132, 35 |
  | 1024 | 1.414 / 0.795, 30 | 1.535 / 1.570, 30 | 1.180 / 2.377, 35 | 0.570 / 0.351, 28 | 0.610 / 0.602, 29 | 0.857 / 1.310, 35 |

  The 256-1024 points at n0 = 16 within 8% of 2026-12-31's "off, M = 20" (the same parameters then). The coarse solve
  (rank 0's timer: MUMPS's solves with their gathers and scatters), from 128 to 1024: n0 = 16 k=0 0.058, 0.109, 0.192,
  0.325 s, k=1 0.063, 0.153, 0.197, 0.326, k=2 0.119, 0.179, 0.318, 0.579; n0 = 10 k=0 0.026, 0.064, 0.092, 0.174,
  k=1 0.034, 0.090, 0.127, 0.235, k=2 0.047, 0.104, 0.168, 0.274. It still doubles with the processes; at 1024 it is
  41%, 21%, 24% of the solve at n0 = 16 and 50%, 39%, 21% at n0 = 10 (the coarsest ~7 rows per process in both: 7-15k
  rows on 8-16 MUMPS processes). The setup x2.6-4.5 from 128 to 1024 at n0 = 16 (k=0: level 0 56% of it at 1024; k=1:
  level 1 57%; k=2: levels 0 and 1 25% and 27%, the coarsest 22%), x2.9-4.7 at n0 = 10.
- **The switch in two hops** (question 2; job 3; "the switch" against stage 0, the same M = 20):

  | P, k | n0 = 16: stage 0 | the switch | ratios | n0 = 10: stage 0 | the switch | ratios |
  |---|---|---|---|---|---|---|
  | 256, k=0 | 0.553 / 0.494, 28 | 0.493 / 0.436, 28 | x0.89 / x0.88 | 0.298 / 0.229, 27 | 0.243 / 0.192, 27 | x0.82 / x0.84 |
  | 256, k=1 | 0.790 / 1.357, 30 | 0.712 / 1.188, 30 | x0.90 / x0.88 | 0.343 / 0.418, 28 | 0.289 / 0.372, 28 | x0.84 / x0.89 |
  | 256, k=2 | 0.628 / 1.630, 35 | 0.587 / 1.540, 35 | x0.93 / x0.94 | 0.438 / 0.989, 34 | 0.387 / 0.923, 34 | x0.88 / x0.93 |
  | 512, k=0 | 0.898 / 0.615, 29 | 0.700 / 0.522, 29 | x0.78 / x0.85 | 0.421 / 0.260, 28 | 0.342 / 0.227, 28 | x0.81 / x0.87 |
  | 512, k=1 | 0.941 / 1.414, 30 | 0.913 / 1.329, 30 | x0.97 / x0.94 | 0.477 / 0.475, 29 | 0.395 / 0.434, 29 | x0.83 / x0.91 |
  | 512, k=2 | 0.808 / 1.864, 35 | 0.729 / 1.708, 35 | x0.90 / x0.92 | 0.607 / 1.132, 35 | 0.508 / 1.016, 35 | x0.84 / x0.90 |
  | 1024, k=0 | 1.414 / 0.795, 30 | 1.369 / 0.745, 30 | x0.97 / x0.94 | 0.570 / 0.351, 28 | 0.452 / 0.324, 28 | x0.79 / x0.92 |
  | 1024, k=1 | 1.535 / 1.570, 30 | 1.366 / 1.413, 30 | x0.89 / x0.90 | 0.610 / 0.602, 29 | 0.535 / 0.591, 29 | x0.88 / x0.98 |
  | 1024, k=2 | 1.180 / 2.377, 35 | 0.927 / 2.145, 35 | x0.79 / x0.90 | 0.857 / 1.310, 35 | 0.661 / 1.209, 35 | x0.77 / x0.92 |

  - The switch now wins at every point: setup x0.77-0.97, solve x0.84-0.98, the same iterations. In one hop
    (2026-12-31) it lost (setup x1.07-1.78); against it, two hops: setup x0.75-0.82 (256), x0.57-0.61 (512), x0.45-0.60
    (1024), solve x0.74-0.95. The setup's excess of one hop (0.85-1.11 s at 1024) is gone.
  - Rank 0's levels (from the gathered one: its gather and scatter, rank 0's levels and its coarse solve; rank 0's
    timers by level), from 256 to 1024: n0 = 16 k=0 0.056, 0.106, 0.264 s, k=1 0.063, 0.117, 0.184, k=2 0.120, 0.222,
    0.515; n0 = 10 k=0 0.035, 0.068, 0.147, k=1 0.046, 0.088, 0.162, k=2 0.052, 0.107, 0.215. Below stage 0's coarse
    solve at 1024 (x0.56-0.89), but doubling too: rank 0 coarsens alone the gathered level, ~7 rows per process (1.6k
    rows at 256, 7-15k at 1024). The switch moves the wall, it does not remove it.
- **MPI x OpenMP** (P / 8 processes of 8 threads, `-ppn 16`), without / with the switch:

  | Cores (P x 8) | n0 = 16: k=0 | k=1 | k=2 | n0 = 10: k=0 | k=1 | k=2 |
  |---|---|---|---|---|---|---|
  | 128 (16 x 8) | 0.292 / 0.469 (28) | 0.552 / 1.176 (30) | 0.452 / 1.428 (34) | 0.083 / 0.129 (28) | 0.137 / 0.295 (27) | 0.287 / 0.885 (34) |
  | 256 (32 x 8) | 0.417 / 0.548, 0.398 / 0.525 (30) | 0.660 / 1.311, 0.653 / 1.280 (30) | 0.530 / 1.552, 0.519 / 1.539 (35) | 0.180 / 0.195, 0.159 / 0.178 (28) | 0.231 / 0.389, 0.200 / 0.373 (28) | 0.366 / 0.932, 0.366 / 0.921 (34) |
  | 512 (64 x 8) | 0.489 / 0.668, 0.450 / 0.541 (30) | 0.781 / 1.380, 0.711 / 1.382 (30) | 0.649 / 1.734, 0.591 / 1.630 (35) | 0.240 / 0.296, 0.186 / 0.246 (28) | 0.331 / 0.444, 0.249 / 0.430 (29) | 0.463 / 1.075, 0.397 / 1.035 (35) |
  | 1024 (128 x 8) | 0.700 / 0.796, 0.617 / 0.672 (31) | 0.943 / 1.587, 0.899 / 1.467 (31) | 0.829 / 1.967, 0.687 / 1.767 (35) | 0.332 / 0.331, 0.249 / 0.270 (29) | 0.383 / 0.586, 0.340 / 0.481 (29) | 0.546 / 1.225, 0.459 / 1.096 (35) |

  At 1024, against pure MPI at stage 0 (n0 = 16): setup x0.50 / x0.61 / x0.70 (k = 0, 1, 2), solve x1.00 / x1.01 /
  x0.83 (the hybrid's coarsest 0.9-1.9k rows on 1-2 MUMPS processes, against 7.8-15k); both with the switch: setup
  x0.45 / x0.66 / x0.74, solve x0.90 / x1.04 / x0.82.
- **Strong scaling** (question 1; `strongnodes`, jobs 2 and 3), 32 / 64 / 128 / 256 / 512 / 1024 processes: k=0 n=102
  1.659 / 2.291, 0.892 / 1.139, 0.544 / 0.749, 0.546 / 0.489, 0.648 / 0.481, 0.605 / 0.397 (28-30 iterations); k=1
  n=102 3.287 / 10.673, 1.780 / 5.109, 0.957 / 2.509, 0.805 / 1.381, 0.732 / 0.929, 1.043 / 0.655 (29-30); k=2 n=60
  (from 64) 0.771 / 2.737, 0.442 / 1.552, 0.407 / 0.860, 0.546 / 0.711, 0.912 / 0.554 (34). The solve at k=1 x16.3 on
  32 times the cores (2026-12-30: x11.7, the old defaults); the setup's minimum at 256-512; at 1024 the coarse solve
  38-48% of the solve and the factorization 28% (k=1) and 41% (k=2) of the setup (7.0k and 14.1k rows).
- **k=0 at n0 = 20 over the nodes** (question 5; `weak20`): 0.858 / 0.845, 30 (256, n=127), 1.463 / 0.969, 30 (512,
  n=160); the coarse solve 0.209 and 0.319 s (3.8k rows on 4 MUMPS processes, 9.8k on 10), the factorization 0.021 and
  0.274 s. On one node (2026-12-31, job 4): 0.521 / 0.689, 29 at 128. 1024 skipped (n=202: GMSH's limit).
- The walltime: job 2 1 h 14 (estimated 70 min): `weak` 30 min, `weak10` 17 min, `strongnodes` 20 min, `hybrid` 4 min,
  `hybrid10` 2 min. Job 3 2 h 03 (estimated 2 h 05): `net` 1 min, `weak20` 15 min (its partitions of n=127 into 256
  parts and n=160 into 512, made by its first runs), `weak` 16 min, `redistribute` 15 min, `weak10` 19 min,
  `redistribute10` 9 min, `hybrid` 26 min, `strongnodes` 7 min, `hybrid10` 14 min. Jobs 4 and 5: their walltimes
  spent on partitions killed at 20 min (above). PBS started jobs 1-4 together (25 nodes), job 5 (32 nodes) only when
  job 3 ended.

**The reproducibility modes** (2026-11-26, ADR-0024): the cost of `-reproducibility on-any-nthreads` against `none`
(the default), within the memory caps, plugged in, best of 2, elapsed setup / solve (s). Ratios are times with / times
without (x0.5: twice faster). Scripts and logs: `build/bench_repro/` (`run.sh`), `build-mpi/bench_repro_mpi/`.
- 4 processes x 2 threads (`OMP_NUM_THREADS=2 BLIS_NUM_THREADS=1`), `-s fcglibuamg` (Chebyshev in both modes: only the
  coarse solve differs, MUMPS against the matrix gathered on the process 0 and Eigen's factorization there) and
  `-s gcrlibuamg -uamg-nonsym` (also `l1hbgs` against `l1bgs`):

  | Case | `none` | `on-any-nthreads` | ratios |
  |---|---|---|---|
  | Cube-tet k=0 n=8, FCG (20 it) | 0.028 / 0.030 | 0.019 / 0.011 | x0.68 / x0.37 |
  | Cube-tet k=2 n=8, FCG (30 it) | 0.070 / 0.177 | 0.065 / 0.114 | x0.93 / x0.64 |
  | Cube-tet k=0 n=8, GCR non-sym. (27 it) | 0.032 / 0.042 | 0.031 / 0.014 | x0.97 / x0.33 |
  | Cube-tet k=2 n=8, GCR non-sym. (101 -> 68 it) | 0.085 / 0.548 | 0.079 / 0.221 | x0.93 / x0.40 |

  The gathered coarse solve is faster here: a coarse matrix of at most 1000 rows, whose distributed MUMPS solves cost
  more in messages than a solve on one process plus a gather and a scatter. The serial step will cost on many
  processes, where the coarsest matrix grows with `MinRowsPerProcess` (not measured: one node). At k=2 non-symmetric,
  `l1hbgs` on 2 threads per process (Jacobi between the threads too) took 101 iterations, `l1bgs` 68.
- One process, `-s gcrlibuamg -uamg-nonsym`, 8 threads and 1: Cube-tet k=2 n=8 (34 it), Cube-cart k=2 n=8 (12 it),
  Square-tri k=2 n=16 (17 it): the same residual tables in both modes and on both thread counts, the same times
  within the noise (e.g. Cube-tet 8 threads 0.056 / 0.215 against 0.056 / 0.209). At these sizes `l1hbgs` already
  sweeps sequentially (matrices under 20000 non-zeros, or more than 20% of them between the threads): no cost. Where
  its sweeps run in parallel, the cost is the hybrid speedup lost: `hbgs` against `bgs` on 8 threads, x0.6-0.7 on the
  solve of HArDCore3D 32^3-48^3 k=1-2 (2026-10-08, Done), so about x1.4-1.6 for `on-any-nthreads` there, fewer
  iterations aside (not measured beyond the caps).

2026-12-09, the setup on several processes slower than on one (Code_Aster, "Code_Aster" below), plugged in, `-bind-to
none` as `run_aster`. Code_Aster's systems through the PETSc preconditioner: its cube (167k DoFs, dumped on 2
processes, `build/prof_aster/run.sh`) and its beam refined twice (the "plate", 321k DoFs, through Code_Aster:
`~/code/fhhos4-aster/bench/run.sh beam 2`). Timers per step (`scripts/perf/Prof.h`, `build/prof_aster/instrument_mpi*.py`
for the distributed steps). Library setup of rank 0 (s), processes x threads; ratios: time after / before (x0.75 =
faster):
- Where the time went, the cube on 2 x 4 against 1 x 8 (0.67 against 0.49 s): the condensed matrix 0.23-0.26 against
  0.09 s, of which the local condensation 0.04 s and `AssembleFromLocalRows()` 0.18-0.21 s (`Diag` 0.14, `Offd`
  0.05-0.08: each row rebuilt twice, sorted, through the chunks of `BuildByRows()`, 37k pages of fresh memory per
  rank); `RowsWithGhosts()` 0.06-0.09 s, which one process doesn't have (the rows of the finest level in global
  columns, `GlobalColumns()`, then back to local ones by a search per non-zero). The ranks are balanced (the same
  steps take the same times on both). The beam on 2 x 4 against 1 x 8 (1.01 against 0.65 s, after the first change
  below): `RowsWithGhosts()` 0.22 s (110k pages per rank), the condensed matrix 0.20-0.22 against 0.125 s, the
  distributed prolongation 0.05 s; the rest alike.
- `AssembleFromLocalRows()`: the rows that receive none and whose columns increase in the numbering of the blocks (most
  of them) copied as they are, `Diag` a prefix; the sizes first, then `Diag` and `Offd` written in place in one pass.
  0.18-0.21 -> 0.06-0.07 s on the finest level, 0.03-0.04 -> 0.01 s on the coarse ones. `RowsWithGhosts()`: a table of
  the columns of `Diag` and `Offd` in the target map (one search per entity), only the rows sent in global columns, the
  rows written in place in their order (increasing for a level's operator: sorted only otherwise): 0.09 -> 0.03-0.045 s
  on the cube (25k -> 9.5k pages).
- Part of each gain moves to the next steps, which now fault the pages the old chunks left free (e.g. the cube's block
  extraction 0.05 -> 0.08 s after the first change; after the second, `RowsWithGhosts()`'s 0.057 s saved come back in
  the waits of the next exchange and the distributed prolongation). Cube, interleaved, 2 x 4: 0.62-0.70 -> 0.51-0.58
  (first change) and 0.57-0.61 s (both), x0.8-0.9; 1 x 8: 0.39-0.45 s.
- The beam through Code_Aster, interleaved, both versions preloaded alike (`LD_PRELOAD`: preloading one only cost it
  ~0.07 s and 0.1 GB, on one process too):

  | Beam, 321k DoFs | Before | `AssembleFromLocalRows()` | Both | Ratio (both) |
  |---|---|---|---|---|
  | 1 x 8 | 0.74, 0.75 | 0.70, 1.00 (the same code) | | |
  | 2 x 4 | 1.40, 1.19 | 0.98, 0.91, 0.89, 0.90 | 0.75, 0.76 | x0.54-0.64 |
  | 4 x 2 | 1.35, 1.31 | 0.86, 0.96, 1.13, 1.02 | 0.87, 1.02 | x0.65-0.78 |

  On 2 processes the setup is now that of one process; on 4 still x1.2-1.4 of it. Iterations unchanged (37 on one
  process, 38 on several).
- Exact: the solutions bit-identical on the cube (2 processes, each rank's `x`, `-pc_fhhos4_reproducibility
  on-fixed-nthreads`: the coarse matrix factorized on rank 0); the beam's |u| identical to its 11 printed digits in the
  same mode (before, after: 36 iterations). In the default mode MUMPS varies from run to run on several processes (a
  beam run of 37 iterations against 38, 4-process runs of the same version differing in the 8th digit).
- The cluster's round of 2026-11-22 (job 3113388, `8f57486b`, Cube-tet `-s fcglibuamg`, the same library path) had it:
  setup on 2 x 16 slower than on 1 x 32 (k=2 n=32 0.83 against 0.51 s, k=0 n=64 1.19 against 1.09), unremarked: that
  round compared p x 1 with 1 x p, where the processes win (sequential aggregation, NUMA), and its timers
  (`build/prof_omp2/`) had none in the distributed steps. Rank 0's table, k=2 n=32: library setup minus the multigrid's
  1 x 32 0.19-0.20 s, 2 x 16 0.53-0.57 (79k-101k page faults against 35k-38k, on half the rows), 4 x 8 0.37-0.46, 8 x 4
  0.30-0.33, 16 x 2 0.26-0.28, 32 x 1 0.16; the multigrid's 0.30 / 0.28-0.29 / 0.19 / 0.18 / 0.16 / 0.16. At k=0 n=64
  (a condensed matrix of 1 x 1 blocks) 0.14 s on 1 x 32 against 0.19 on 2 x 16.
- Why one thread per process escapes it: false sharing. Cube-tet k=2 n=12, `build-mpi`'s program with the library of
  `0bbf5716` instrumented and preloaded (`build/prof_why/`: `run.sh`, `runs/`), plugged in, 2 runs each. On 2
  processes, the old `AssembleFromLocalRows()`'s `Offd` pass took 0.016 s on 1 thread, 0.043-0.047 on 2, 0.033-0.035
  on 4, without page faults: `ThreadLocal` stores the threads' values side by side (`vector<T>`), so the headers of the
  threads' `vector`s, written at each `push_back`, share cache lines. Each value padded to 64 bytes (`alignas(64)`, in
  that copy only), rank 0, s:

  | Processes x threads | Setup | Condensed matrix | `Diag` | `Offd` |
  |---|---|---|---|---|
  | 2 x 1 | 0.251-0.255 -> 0.249 | 0.152-0.156 -> 0.148-0.153 | 0.075-0.082 -> 0.073-0.078 | 0.016 -> 0.016 |
  | 2 x 2 | 0.218-0.229 -> 0.176-0.188 | 0.129-0.142 -> 0.087-0.096 | 0.048-0.057 -> 0.041 | 0.043-0.047 -> 0.010 |
  | 2 x 4 | 0.197-0.218 -> 0.148-0.150 | 0.106-0.110 -> 0.054-0.057 | 0.048-0.050 -> 0.024-0.025 | 0.033-0.035 -> 0.006-0.007 |
  | 4 x 2 | 0.168-0.169 -> 0.135-0.150 | 0.060-0.082 -> 0.053-0.064 | 0.030-0.036 -> 0.024-0.027 | 0.010-0.018 -> 0.006-0.008 |
  | 8 x 1 | 0.144-0.150 -> 0.142-0.150 | 0.072-0.074 -> 0.061-0.064 | 0.030-0.031 -> 0.027-0.029 | 0.008-0.009 -> 0.007 |

  1 x 8 unchanged (setup 0.097-0.101 -> 0.099-0.102). Run without `BLIS_NUM_THREADS=1` (`docs/mpi.md`): with threads,
  ~0.03 s of the coarse solver's setup in both variants alike, and the solves not comparable. The current code
  (`build-mpi`, not preloaded), 2 x 4: setup 0.129 s. One thread per process shares no line: the cluster's 32 x 1 had
  none of it, its 2 x 16 sixteen threads per process across two CCDs. Left: the distributed local condensation doesn't
  scale with the threads either (2 x 1 0.027 s, 2 x 4 0.022-0.025; 1 x 8 0.021 s for twice the rows): not looked at.
- The padding, on the code after the rewrite above: `ThreadLocal`'s values (B) and also `BuildByRows()`'s chunks, side
  by side in an array and filled by neighbouring threads (C), on 128 bytes each (`alignas`: the adjacent-line
  prefetchers fetch lines by pairs). Since, the downwind order's per-thread lists (non-symmetric setup) are a
  `ThreadLocal` too: not measured. `build/tlpad/` (`bench.sh`, `beam.sh`, `assembly.sh`, `results*.txt`): the
  library variants preloaded under the same program (`-s fcglibuamg`), interleaved, plugged in, `BLIS_NUM_THREADS=1`;
  setup (s):
  - Cube-tet k=0 n=32 (24 it), 8 rounds: 2 x 4 A 0.57-0.63, B 0.44-0.62, C 0.43-0.66 (the last 5 rounds: A 0.60-0.63,
    B 0.56-0.62, C 0.55-0.56, below A in each); 1 x 8 A 0.44-0.57, B 0.42-0.54, C 0.38-0.49 (C below A in 7 of 8); 4 x 2
    within the noise; 1 x 1, 2 rounds: A 1.42-1.55, B 1.43-1.54, C 1.54-1.61; the whole program
    built with the final code (C and the constant), 5 rounds: A 1.34-1.53, final 1.36-1.49, below A in 4: no cost. The whole program built with C
    against A, 1 x 8, 3 rounds: 0.533-0.538 -> 0.510-0.520.
  - Cube-tet k=2 n=12 (setup ~0.1 s): within the noise on 1 x 8, 2 x 4, 4 x 2.
  - Code_Aster's beam, A against C, 3 rounds: 2 x 4 0.88-0.98 against 0.89-1.05, 4 x 2 0.80-0.88 against 0.88-0.89:
    no gain (the machine slower than in the afternoon: A 0.75-0.76 on 2 x 4 then).
  - The assembly (`ThreadLocalCoeffs`, one process, 16 threads), elapsed: k=2 n=12 20.8-21.1 -> 20.7-21.0 s, k=0 n=32
    1.7-2.2 -> 1.8 s: no change.
  - The iterations, the solves and the beam's |u| unchanged. So, here, at most 4-8% of the setup at k=0 n=32: the
    rewrite above removed the large case, and the laptop's 8 cores share one L3 (a line moves between them cheaply).
    On the cluster, 16-32 threads over CCDs and NUMA nodes: not measured.

2026-12-10, the setup on several processes, continued ("Next ideas" 4 below): broken down on 4 x 2 against 2 x 4 and
1 x 8, four exact changes, and why the distributed condensation doesn't scale with the threads. Plugged in; Code_Aster's
beam refined twice (321k DoFs, `~/code/fhhos4-aster/bench/run.sh beam 2`, OpenMPI, `--bind-to none`) and the program's
Cube-tet k=2 n=12 `-s fcglibuamg` (`build-mpi`, MPICH, `-bind-to core:T`, `BLIS_NUM_THREADS=1`), each library variant
preloaded alike (`LD_PRELOAD`), interleaved, 3 rounds. Timers: `build/prof_mp/` (`mkcopy.sh`, `instrument_mp*.py`,
`beam.sh`, `prog.sh`, `table.py`, `runs/`). Library setup of rank 0 (s); ratios: time after / before (x0.75 = faster):
- Where the time goes, the beam (`runs/beamA*`, the code of `f337d4ad`): setup 1 x 8 0.68-0.69, 2 x 4 0.75-0.82, 4 x 2
  0.65-0.72 (the x1.2-1.4 of 4 x 2 above not reproduced that morning; 0.73-0.88 against 1 x 8's 0.73-0.75 in the
  afternoon). The ranks balanced. The steps one process doesn't have, 2 x 4 / 4 x 2: in the condensed matrix (0.17-0.19
  / 0.12-0.13 against 0.15 on 1 x 8) `AssembleFromLocalRows()` 0.09 / 0.05, mostly its fill (0.060 / 0.039: `Diag` and
  `Offd`, fresh memory, 31.7k / 15.4k pages); `RowsWithGhosts()` 0.030 / 0.032 (its fill 0.015 / 0.016, 13.4k / 6.5k
  pages; `FetchGhostRows()` 0.013 / 0.015); the distributed prolongation 0.04 / 0.03-0.04 (the chain 0.016 / 0.015, the
  copy of its top rows, the split and the cast the rest); the renumbering of the passes 0.017-0.019 / 0.015-0.016 (`P`
  0.012 / 0.011, `A_T_Fc` 0.006 / 0.005); `FindRemoteCells()` 0.013-0.027 (waits). `CoarsenMesh` 0.21-0.24 / 0.19-0.20
  against 0.12. Cheaper than on one process: `OnStartSetup` 0.064-0.076 / 0.046 against 0.095.
- The changes (the solutions bit-identical, below): `Decompose()` reads the rows of the operator in place
  (`RowsWithGhostsView`: `Diag` and `Offd`, the rows of the ghosts fetched), not copied; `FromLocalColumns()` in one
  pass, in the precision of the level (no copy of the top rows, no split, no cast); the renumbering of the passes in
  place (`PermuteColumns()`: a permutation of the columns, each row sorted only if it isn't); the distributed condensed
  matrix computed in its blocks (`StaticCondensation::ProductRows`: the rows of the ghosts computed and sent first, the
  owned ones computed by the fill of `AssembleFromLocalRows()`, never stored apart).
- The beam, before (`f337d4ad` instrumented) against after, three batches of 3 rounds (`runs/fixA`, `runs/fixA2`; the
  reproducible mode `-pc_fhhos4_reproducibility on-fixed-nthreads`, `runs/repro*`):

  | Beam, 321k DoFs | Before | After | Ratio |
  |---|---|---|---|
  | 1 x 8 (fixA) | 0.74, 0.73, 0.75 | 0.85, 0.68, 0.71 | noise (the same code on one process) |
  | 2 x 4 (fixA) | 0.98, 0.86, 0.78 | 0.96, 0.83, 0.76 | x0.96-0.98 |
  | 4 x 2 (fixA) | 0.73, 0.81, 0.88 | 0.78, 0.92, 0.77 | within the noise |
  | 2 x 4 (fixA2) | 0.83, 0.76, 0.70 | 0.69, 0.64, 0.61 | x0.83-0.87 |
  | 4 x 2 (fixA2) | 0.67, 0.75, 0.65 | 0.63, 0.66, 0.57 | x0.88-0.94 |
  | 2 x 4, reproducible | 0.83, 0.80, 0.78 | 0.65, 0.73, 0.70 | x0.78-0.91 |
  | 4 x 2, reproducible | 0.72, 0.71, 0.76 | 0.59, 0.65, 0.58 | x0.82-0.92 |

  After below before in each round but fixA's 4 x 2; fixA, the noisiest (its before 0.78-0.98 on 2 x 4), half of it.
  The steps, fixA, 2 x 4 / 4 x 2: the condensed matrix 0.17-0.18 -> 0.11-0.13 / 0.16 -> 0.11-0.13 (62k -> 32k pages / 30k ->
  16k); `RowsWithGhosts()` (the view: the fetch and its table) 0.027-0.035 -> 0.012-0.016 / 0.028 -> 0.018-0.020, then
  `Decompose()` 0.022-0.025 -> 0.028-0.029 / 0.012 -> 0.015-0.028; the renumbering 0.020-0.022 -> 0.001-0.002 / 0.014 ->
  0.002; the distributed prolongation 0.039-0.047 -> 0.022-0.025 / 0.030 -> 0.021-0.022; `CoarsenMesh` 0.22-0.25 ->
  0.19 / 0.20 -> 0.19-0.20. The page faults of the setup x0.72-0.74 (205k -> 148k per rank / 99k -> 73k). But the time
  moves to the steps after, which now fault the pages these left free: the block extraction 0.15-0.18 -> 0.19-0.20 /
  0.14 -> 0.17-0.19, `OnStartSetup` 0.066-0.069 -> 0.089-0.097 / 0.053 -> 0.064-0.071, the distributed condensation
  0.030-0.039 -> 0.039-0.052 (in the reproducible batch, much less: the block extraction 0.135-0.155 -> 0.120-0.140).
  Iterations unchanged (37 on one process, 38 on several; one run of 36 before, MUMPS's variance); in the reproducible
  mode 36 iterations and |u| identical to its 11 printed digits on 2 x 4 and 4 x 2, and the cube's solutions (2 x 4,
  each rank's `x`, `build/prof_aster/run.sh` with `SAVE`) bit-identical. `solutions.sh` (one process): 78 runs `OK`.
- MPI only, the beam (`runs/mpionly`, after the commit, the same variants, 3 rounds): 2 x 1 1.71, 1.49, 1.51 -> 1.27,
  1.25, 1.26 (x0.74-0.85); 4 x 1 0.90, 1.02, 0.94 -> 0.84, 0.74, 0.81 (x0.79-0.93), below in each round. 2 x 1 / 4 x 1:
  the condensed matrix 0.38 -> 0.23 / 0.20 -> 0.12, `RowsWithGhosts()` 0.051 -> 0.008 / 0.034 -> 0.013, the renumbering
  0.049 -> 0.003 / 0.025 -> 0.002, the distributed prolongation 0.071 -> 0.051 / 0.040 -> 0.031; the block extraction
  0.34 -> 0.37 / 0.20 -> 0.18. 36-38 iterations (MUMPS's variance).
- The cube in the program (`runs/fixB`), before -> after: 2 x 1 0.19-0.22 -> 0.174-0.176 (x0.8-0.9); 2 x 4 0.122-0.137
  -> 0.126-0.135, 1 x 8 0.102-0.126 -> 0.095-0.108, 4 x 2 0.120-0.126 -> 0.125-0.135, 8 x 1 0.131-0.161 -> 0.120-0.131:
  the noise. The condensed matrix x0.6-0.75 (2 x 4 0.042-0.050 -> 0.028-0.037, 2 x 1 0.099-0.106 -> 0.063-0.065, 8 x 1
  0.055-0.060 -> 0.029-0.041), its pages halved; the time moves likewise (MUMPS's setup 0.007 -> 0.012-0.016, its pages
  180 -> 800; the first `Decompose()` +3 ms, 1 -> 5-18 huge pages of the local matrices). 31 iterations, 32 on 4 x 2.
- Why the distributed condensation doesn't scale with the threads (the cube, the code of `f337d4ad`; `runs/condB`,
  `busyB`, `mallocB`, `thpB`, `envB`): 2 x 1 0.026-0.028, 2 x 4 0.022-0.026, 8 x 1 0.010, 1 x 8 0.019-0.021 for twice the
  rows; its loop over the cells (the factorizations and `W`) 0.019-0.021 on 2 x 1, 0.015-0.019 on 2 x 4. No sequential
  part (the busy time of each thread in the loop: mean ~ max), no communication. Fresh memory: on 2 x 1 `W` and the
  factors reuse the heap (216 pages faulted), on 2 x 4 they are fresh (3-4k pages, ~15 MB per process), faulted by 4
  threads beside the other process's 4: 10 us per cell and thread against 3.8 on 2 x 1. glibc keeping the freed memory
  (`MALLOC_MMAP_THRESHOLD_=1073741824 MALLOC_TRIM_THRESHOLD_=4294967296`): 2 x 4 the condensation 0.026-0.028 ->
  0.015-0.016, its loop 0.017-0.019 -> 0.010-0.011, the setup 0.124-0.133 -> 0.103-0.104; 1 x 8 the setup 0.097 ->
  0.085-0.088. Then still 6 us per cell on 2 x 4 against 3.8: the clock of 8 busy cores (1 x 8: 7.7). Not for a library
  to set (process-wide). Huge pages: glibc's `GLIBC_TUNABLES=glibc.malloc.hugetlb=1` the loop 0.015-0.017 ->
  0.008-0.013 but the setup 0.119-0.122 -> 0.114-0.121 on 2 x 4 and 0.093-0.097 -> 0.098-0.104 on 1 x 8;
  `madvise(MADV_HUGEPAGE)` on `W` and the factors only (`runs/fixB`, AB): their pages 3.1k -> 1.1k on 2 x 4, 8.4k ->
  1.8k on 1 x 8, the time unchanged: not kept. OpenMP's wait policy and places: `OMP_WAIT_POLICY=active` 0.114-0.119,
  `passive` 0.16-0.18, `OMP_PLACES=cores` 0.119-0.127, unset 0.105-0.116: nothing.

Next ideas:
1. **The memory per process** (2026-10-28 above), by expected gain:
   - `A`, `Acons` and `Astab` of the cells: done (2026-10-29 above). What stays of the local matrices: `P` (1.25 KB per
     cell at k=1, read by the post-processing) and the holes between them (~130 MB at k=1 n=32); one allocation for the
     `P` of all the cells would remove the holes.
   - The two transients together: the assembly of the global blocks (fill them from the per-thread lists, without the
     aggregated copy; avoid the conversions between row- and column-major) and the static condensation (by cells,
     `StaticCondensation.h`, the library's: `A` in the pattern of `A_F_F`, without the product nor the conversions).
   - On several processes, the copies of `SolveDistributed()` (+624 MB per process at k=1 n=32 on 2 processes, its
     peak): the full copies of `FullFromLower()`, the distributed blocks kept beside the program's.
   - The mesh (~2.5 KB per cell; ~800 B per face, ~820 B per cell in the heap).
   Then the scaling on several nodes (one node of 32 cores: 2026-11-20 above).
2. **The halo exchanges**: persistent buffers and requests, and the product of `Diag` while the ghosts are exchanged
   (overlap): not measured, probably small on one node.
3. **The coarse levels on fewer processes**: on many processes the reductions of the K-cycle on the coarse levels, and the
   coarsest level (MUMPS on all the processes), cost latency; agglomerate the levels with few rows per process (as
   hypre, AGMG), and factorize the coarsest level on a subset of the processes. On 4 processes, the coarse matrix
   gathered on one (the reproducible modes) made the solve x0.33-0.64 (2026-11-26 above). Stage 1 (the coarse levels
   gathered on rank 0 and coarsened on there, behind an internal switch): on 4-8 processes the setup x0.39-0.65, the
   solve x0.69-0.91 (2026-12-31 above); at 1024 on the cluster after issue 03.
4. The fresh memory of the setup on several processes (2026-12-10 above): the steps only it has are now x0.1-0.7 of
   theirs, the beam's setup x0.83-0.94 (x0.96-0.98 in a noisier batch), x0.74-0.93 on MPI only; part of the time saved moved to the steps
   after, which fault the pages these left free (148k per rank on the beam on 2 x 4). Fewer fresh bytes in total: the
   buffers of the levels reused, the column indices of `W` once per cell instead of per row (a third of its bytes), the
   transpose of `A_TF`. The distributed block extraction, 0.15-0.20 s per rank on the beam.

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

## Next ideas, by expected gain

OpenMP scaling (2026-11-22, the cluster's 32 cores in "Distributed memory (MPI)"; Current profile). What separates one
process of 32 threads from 32 processes, k=0 n=64: the setup 1.08 / 0.43 s, the solve 1.07 / 0.76 s. The setup's 0.65 s:
the sequential aggregation 0.27, the passes' other steps 0.18, the smoothers' setup 0.09, the condensation 0.09. The
solve's 0.31 s: the NUMA placement (none within one NUMA node), mostly level 0's smoothing. Hence the entries below, by
gain. On all the cores, processes or threads, the solve follows the node's bandwidth (the CCDs): its gains there are
fewer bytes read, not more parallelism.
- **The solve's NUMA placement** — fixed (2026-12-23, bit-identical, not committed), measured on the cluster
  (2026-12-23 in "Distributed memory (MPI)"): the solve on 1 x 32 x0.93 at k=0 n=64, x0.90 at k=2 n=32, the setup x1.09
  at k=2. Left, by the NUMA table: the pre-smoother's block inverses (`BlockDiagonalSolver::Setup()`: written first by
  one thread; to write first with the static split, as `CopyFrom()`), and the smoothers' work vectors, whose memory
  malloc reuses already placed (fresh memory for them: try first `GLIBC_TUNABLES=glibc.malloc.mmap_threshold=<1 MB>` in
  the environment, which turns off glibc's growing threshold). The interleave gains 4% more: the bound of what is
  left; the setup's slowdown at k=2 is the work vectors. Before the fix: On 32 cores (2 NUMA nodes) one process with threads solves 1.17-1.34 times slower than
  32 processes, the same within one NUMA node, and binding the threads does not help: some arrays of level 0's
  smoothing are read by threads of the other NUMA node than the one that first wrote them. Found, of the arrays that
  the solve reads at each cycle (a page stays on the node of its first writer):
  - level 0's operator: at k=0 the condensed matrix, filled with `schedule(dynamic, 1024)`
    (`StaticCondensation::AddProduct()`); at k=2 its block CSR copy, whose values `vector::resize()` zero-filled from the
    calling thread (`BlockSparseMatrix::FromCSR()`): all on one node;
  - the post-smoother's inverse diagonal (k=0) or block inverses (k=2): `BlockChebyshev::CopySetup()` copies the
    pre-smoother's by assignment, from the calling thread: all on one node (the post-smoothing's gap, 0.08 s at k=0
    n=64, the largest);
  - FCG's residual, the b of level 0's smoothing: `r = b` (one thread), then from the 20th iteration the residual
    recomputed by the library (`ResidualRecomputation = 20`) moved into `r` from a vector written by one thread; the
    library's solution `x` copied by one thread at each solve;
  - the coarse operators and prolongations (`BuildByRows()`'s copy, `schedule(dynamic)`), the restrictions (the
    scatter of `TransposeIf()`), the cycle vectors first written by Eigen's sparse x vector product, whose split is
    dynamic (it also reads the transfers' matrices and, at k=2, level 0's operator in double for A x with another
    split each call);
  - the p-level transfers at k=2 (level 0 to 1): sequential loops over the faces (0.026 s of restriction on level 0 on
    1 x 32, job 3113388).
  The fix: each written first with the static split of the rows that reads it (`docs/uamg.md`, "Vectors of the solve":
  `Parallel::SetZero()` and `Parallel::Copy()`, `schedule(static)` in the fills, `BlockDiagonalSolver::CopyFrom()`,
  `SparseMatrixOps::MultiplyInto()`: Eigen's product with a static split, bit for bit), the p-level transfers in
  parallel. Gain estimated up to the 2 x 16 solve (k=0 n=64: 1.07 -> ~0.83 s), on any node of several NUMA nodes (2
  sockets: every cluster node); not measurable on the laptop (one NUMA node).
- **The aggregation in parallel** — the order done (2026-11-23), the greedy faster (2026-11-25), the rest estimated.
  26% of the setup on 32 threads (k=0 n=64: 0.28 of 1.08 s; its order 0.11, its greedy 0.17), 9% on the laptop's 8;
  small at k=2 (0.03 of 0.49 s: it runs on the k=0 level). `CoarseningPass::Aggregate()`, the default flat passes; on
  several processes each runs it on its own cells.
  - The order: parallel, bit-identical (Done, "The aggregation order in parallel"): 0.058 -> 0.046 s on the laptop's 8
    threads at n=48, bound by its random accesses (~9 per cell, against ~6 prefetched for the sequential order); on
    32 cores 0.103 -> 0.032 s (2026-12-23). Left: its per-cell data together as the sequential
    order's (the claim, the start and size of the neighbour list, the count in one struct: ~6 accesses per cell
    instead of ~9, ~1.5 times faster parallel levels), and a threshold of ~300-500 cells on 8 threads (the levels on
    one thread are 0.009 of its 0.046 s).
  - The greedy, the larger part: exactly in parallel, Done measured more synchronization (~0.2 s on 8 threads at n=48)
    than the whole sequential greedy, and barriers cost more on 32 threads. It spends ~180 ns per aggregate on one
    thread (n=48: 0.096 s, ~530k aggregates over the passes); level 0's four passes hold 94% of the cells it visits
    (n=48: 527k, 265k, 133k, 67k of ~1.06M). Done (2026-11-25): on several threads, on the cells renumbered in its
    order, 1.9 times faster on 8 threads plus the renumbering (`Aggregate()` x0.86); on 32 cores 0.166 -> 0.098 s
    (2026-12-23); prefetching the probable partner was slower. The options left, estimated on 32
    threads at k=0 n=64:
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
- **The smoothers' setup on 32 threads** — profiled (2026-12-23): Lanczos's products, 0.105 of 0.122 s at k=0 n=64 on 1
  x 32 (32 x 1: 0.013), level 0's ten products of Eigen's `Ap.noalias() = A * p` at ~20 GB/s. `SparseMatrixOps::
  MultiplyInto()` there instead (bit for bit), and the micro-benchmark of Eigen's product against it on the cluster's 32
  threads, to find why.
- **The coarse solve on more MUMPS processes** — the default since 2026-12-26 (`CoarseSolverMaxRowsPerProcess` = 20000,
  Done) rests on coarse matrices of at most 12k rows over TCP. Measured over InfiniBand on 2026-12-31 (`coarsesweep`,
  "Distributed memory (MPI)"): R = 1000 against 20000 at every point of 256-1024 processes, setup x0.47-0.83, solve
  x0.57-0.95; on one node (2026-12-31, the round of the coarse levels on rank 0) x0.96-1.01 / x0.94-1.07: costs
  nothing. With `MinRowsPerProcess` = 20 the candidate defaults (the round of 2026-12-31, question 1).
- **Code_Aster against HPDDM on several nodes** — answered by the round of 2026-12-29 (job 3239055; Code_Aster,
  "Against HPDDM on the cluster, 10.3M"): fhhos4 x0.12-x0.23 of HPDDM's time at 10.3M on 128-256 processes (19-20
  iterations against 209-292), x0.26-x0.72 at 1.3M on 64-256, x0.33-x0.38 on `sslp116e` at 6.6M; HPDDM does not
  converge on the plate at 2.5M (32-256 processes), which fhhos4 solves in 37-41 iterations. Open: why HPDDM fails on
  the plate at 2.5M when it converged at 321k on 4 processes (more modes, or the same size on more processes, to tell
  the size from the subdomains' shape); a round on it would cost little only with a cap on its iterations
  (`-ksp_max_it`), its failures having taken 1 h 44 of this one.
- **Nearly incompressible elasticity and plasticity** (Code_Aster's Cook's membrane, "Cook's membrane against HPDDM"):
  fhhos4's iterations x5.8 from ν = 0.3 to 0.4999 and x6-x8 with the plastic zones (2190 per solve at the end). The
  rigid body modes miss the near null space (the locally divergence-free fields); the usual remedy in AMG: smoothers
  on patches (all the faces around a cell or a vertex solved together). To study before a cluster round on it.
- **The coarse levels on many processes** (2026-12-30 in "Distributed memory (MPI)") — at 1024 processes the
  coarsening stops at `MinRowsPerProcess` (the aggregates stay within each process): 31k rows at k=1, whose
  factorization and solves take half of the setup and of the solve. 128 processes x 8 threads on the same cores reach
  8 levels: the setup x0.33, the solve x0.59. The usual remedy: the coarse levels moved to fewer processes, the
  coarsening going on there (PETSc GAMG's `-pc_gamg_process_eq_limit`, MueLu's repartitioning, PCTELESCOPE). Expected:
  pure MPI at 1024 near the hybrid's times. Measured 2026-12-31 (the round of the coarse levels on rank 0): the
  parameters alone (stage 0: `MinRowsPerProcess` = 20, `CoarseSolverMaxRowsPerProcess` = 1000) reach the hybrid's solve
  at k=1 on 1024 (1.574 s against 1.593; the setup 1.417 against 0.986), the coarsest 4 times smaller (7.8k rows);
  stage 1 (the coarse levels on rank 0) loses to it on 8 nodes (setup x1.07-1.78, solve x0.92-1.22). Its gathers in
  two hops (2027-01-01) turn it around: stage 1 wins over stage 0 from 256 to 1024 (setup x0.77-0.97, solve
  x0.84-0.98), but rank 0's levels still double with the processes.
- **The round of 2026-12-31** (jobs 3241363-3241366; "Distributed memory (MPI)", the round of the coarse levels on
  rank 0) — answered: the 1024 points of k = 1, 2 with the overflow fixed (30 and 35 iterations, as at 512); only the
  first gather to rank 0 pays (the connections of OFI's verbs, ~1.3 ms per process outside rank 0's node); the switch
  (stage 1) loses to M = 20 with R = 1000 (stage 0) on 8 nodes and gains a little on the hybrid; R = 1000 and M = 20
  cost nothing on one node; TCP's setup x0.79, solve x1.75 of verbs'; k=0 with twice the cells per process; UCX left
  out. The questions it leaves:
  1. Done on 2027-01-01: the library's defaults `CoarseLevelMinRowsPerProcess` = 20 (renamed from `MinRowsPerProcess`,
     the program's option `-coarse-level-min-rows-per-proc`) and `CoarseSolverMaxRowsPerProcess` = 1000 (ADR-0021
     amended; the program's stay 50 and 20000). The library page's curves at the new defaults: done on 2027-01-02 (the
     round of 2027-01-01), up to 1024 processes.
  2. Stage 2 (the coarse levels on sub-communicators) for more than 1024 processes: at the new defaults, from 128 to
     1024, the solve without the coarse solve is flat at k=1 and +22-25% at k = 0, 2, but the coarse solve doubles with
     the processes (23-43% of the solve at 1024; the round's entry, "the weak curve at M = 20, R = 1000"): ADR-0026's
     wall, moved. Extrapolated, not measured: +0.35 s in the solve at 2048 (k = 0, 1; k=2 +0.6 s), +1.05 s at 4096 (k=2
     +1.9 s). The switch (stage 1) keeps the slope: its gather and scatter per visit grow with the processes too (0.27,
     0.44, 0.85, 1.53 ms from 128 to 1024), its first gather's connections as well (1.14 s at 1024); off by default.
     Stage 2 bounds both: the coarse levels on P' processes, each gathering from a group within a node (0.6 ms), down to
     `CoarseMatrixMaxRows`. First, the cluster at 2048 and 4096 processes (16 and 32 nodes, mediumq) at the new
     defaults, whether the doubling holds; k=1 there needs n=203 and 256, beyond the n=202 that GMSH fails to partition
     (item 5). A gather in two stages (within each node, then the nodes' first processes to rank 0) would open 7
     connections instead of 896 at 1024: the gathers of stage 2 in small. Done 2027-01-01 for the switch's gathers
     (`GatherOnRootByNodes`, the same values in the same order: bit for bit), not measured: the next round, the switch
     at 1024 against stage 0 (its setup's excess, 0.85-1.11 s, and its visits' gather and scatter, 1.53 ms), and the
     split by node it adds to the setup (57 ms at 1024 in `gather_latency`). Stage 2 leaves the setup's growth (x2.8-4.9
     from 128 to 1024): mostly levels 0 and 1 (item 3), the factorization 3-23%.
  3. A second setup in the same processes (the connections open): what the default, R = 1000 and the switch cost then,
     and whether level 1's setup at 1024 (0.74 s on 1024 x 1 against 0.32 s on 128 x 8, the setup's gap to the hybrid)
     is connections or work. Needs a way to set up twice in one run (the program has none; the library's test client?).
  4. The k=0 failure on 2 MUMPS processes (`INFOG(1)` = -40 or signal 11, three rounds): locally first (k=0, a coarsest
     level of ~30k rows by `-coarse-level-min-rows-per-proc`, MUMPS on 2 processes). R = 1000 avoids it at 1024 (9-37
     processes), not the bug.
  5. k=0 at n0 = 20 over the nodes: 256 and 512 (n=127, 160, in the cache; their partitions into 256 / 512 parts paid by
     the first run). 1024 needs n=202, whose partition GMSH fails (37M cells, `std::bad_array_new_length`): another
     partitioner, or n0 = 20 up to 512 only. Done (the round of 2027-01-01): 256 and 512.
  6. Code_Aster: 82M needs more than 4 GB per process (`MEM=750gb`, the `par` nodes' 768 GB, or 64 processes per node)
     and 72 min of mesh; its 10.3M mesh on 256 processes took 35 min (2 min on 128, 512, 1024): another count or last.
  The walltime's lessons: the estimates from the previous round's runs held (each job within 10%); PBS gave 10 nodes at
  once (jobs 2-4 together, 5 min after the build).
- **The round of 2027-01-01** (jobs 3241926-3241930; "Distributed memory (MPI)", the round of the weak curves up to 4096
  processes) — answered: the library page's curves at the new defaults up to 1024 processes (question 1 of the round of
  2026-12-31; `library/doc/performance.md` redrawn on 2027-01-02); the switch in two hops wins over stage 0 at every
  point from 256 to 1024 (setup x0.77-0.97, solve x0.84-0.98, the same iterations), its visits' gather and scatter
  under 0.65 ms up to 4096 processes; at the new defaults the coarse solve still doubles with the processes up to 1024,
  and with the switch rank 0's levels do too; k=0 at n0 = 20 on 256 and 512 (question 5). Not answered: 2048 and 4096
  processes (jobs 4 and 5: every run killed at 20 min in rank 0's partition by GMSH). The questions it leaves:
  1. Done on 2027-01-02: `RedistributeCoarseLevels` on by default in the library (ADR-0026 amended; the program's stays
     off). Since then the library's defaults (`-uamg-library-defaults`, the cluster's steps `weak`, `hybrid`...) run the
     switch: `run.pbs`'s `redistribute` steps repeat them, and stage 0 needs `-redistribute-coarse-levels 0`. It wins at
     every point measured on several nodes: pure MPI setup x0.77-0.97, solve x0.84-0.98; hybrid (P / 8 x 8) x0.75-1.00,
     x0.81-1.00; and costs nothing on one node (2026-12-31: setup x0.95-1.01, solve x0.83-1.03, where one hop and two
     are the same). A default of the library (ADR-0008, ADR-0026). Left: the V-cycle (more iterations with the switch),
     and the points beyond 1024 (item 2).
  2. 2048 and 4096 processes (question 2 of the round of 2026-12-31: whether the coarse solve keeps doubling; with the
     switch, rank 0's levels). The partitions first, out of the measured jobs: in a job of one node with the walltime
     they need (`OpenPart()` writes GMSH's split files with ghost cells into `<mesh>_<P>parts/` of the cache: the env's
     `gmsh` executable or its Python API with the options of `GMSHMesh.h` would make them without P processes), or at
     least `TIMEOUT` above the partition's time (the first run pays it, the next reads the cache). Before the round,
     locally: what the partition's time depends on. Job 4's probe took ~2 min for ~73k cells into 2048 parts, job 5's
     more than 5 min for ~154k cells into 4096, while 18.7M cells into 1024 took 19 min (job 3239859): a cost per part
     (METIS's k-way, the ghost cells, or writing P files on GPFS), to time with GMSH on a small mesh into 1024-4096 parts.
  3. Stage 2 (the coarse levels on sub-communicators; item 2 of the round of 2026-12-31): the switch moves the wall
     without removing it. Its gathers in two hops are cheap (0.63 ms per visit at 4096); what grows is rank 0's work on
     the gathered level, ~7 rows per process (at 1024 0.15-0.52 s of the solve, doubling: ~0.6-2 s at 4096 if it
     holds).
  4. UCX with the switch: its first gather costs ~nothing (4 ms at 1024, against 1142 ms over OFI's verbs), and it
     hung only in MUMPS's setup (three rounds), which the switch does not call (Eigen's factorization on rank 0). A
     probe over UCX with `-redistribute-coarse-levels 1`, then the switch's points over UCX against verbs.
  5. Questions 3, 4 and 6 of the round of 2026-12-31 (a second setup in the same processes, the k=0 failure on 2 MUMPS
     processes, Code_Aster at 82M): still open.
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
  Why n0 = 10 beyond 1024 (from the preparation): conda-forge's GMSH (4.15.2) is built against the system METIS, whose
  `idx_t` has 32 bits, and its ghost cells (`Mesh.PartitionCreateGhostCells`) build the graph of the cells sharing a
  node (`createDualGraph(true)` in `meshPartition.cpp`; METIS partitions on the faces), ~73 entries per cell (counted on
  the cube's meshes n=24 and 40): its size overflows above ~29M cells, n = 186 (n=161 passed, n=202 threw). n0 = 16
  stops at 1024 (2048 needs n=203, 37.6M cells); n0 = 10 reaches n=160 at 4096, its meshes those of n0 = 20 on 8 times
  fewer processes, all in the cache. GMSH built with its own METIS (64-bit indices on 64-bit machines: the official
  binaries, a default build from the sources) has no such limit.
  The walltime's lessons: jobs 2 and 3 within 6% of their estimates; a run's timeout must exceed what its first run
  pays once (the partition into P parts), or that cost must leave the measured jobs, and the probe of step `net` too
  (its partition into 4096 parts beyond its 300 s: UCX then ran job 5); PBS gave 25 nodes `par` at once, not 57: job 5
  (32 nodes) waited 2 h for job 3's end, so a round of more than ~25 nodes runs in two waves.
- **The NUMA follow-ups** — after the round of 2026-12-23 ("Distributed memory (MPI)"), on one node, the trees
  numafix and its next version: the pre-smoother's block inverses written first by the static split; the work vectors
  in fresh memory (`GLIBC_TUNABLES=glibc.malloc.mmap_threshold=1048576`, an environment variable: no code); Lanczos
  with `MultiplyInto()` and `scripts/perf`'s micro-benchmark of Eigen's product on 32 threads; `perf stat` with the
  events' names fixed, for the k=0 gap that the interleave leaves (1.53 times on 1 x 32). The round of 2026-12-31 (one
  process on a whole node): from 64 threads to 128 (the second processor) the weak scaling's work doubles and its
  times x3.5 (the condensation x5.7, the smoothing x4.4), and on 128 threads the strong scaling is slower than on 64.
- **The condensation, 1.7x on 8 threads** (0.14 / 0.08 s at n=48) — to profile: its sequential part is not known (its
  loops are parallel; the per-cell heap allocations of Eigen's dense blocks, `_W`'s outer index zero-filled by Eigen?).
- **`BuildByRows()`'s chunks** (the products, the chaining of P, 3.0x on 8 threads): each chunk's vectors grow by
  `push_back()` (reallocations: about twice the final bytes written, and fresh memory), then are copied into the
  matrix. A symbolic pass (the sizes of the rows) would write the matrix once, at the cost of a second pass over the
  products' rows: to measure. The chunks are padded against false sharing since 2026-12-09 (Distributed memory): its
  3.0x not measured again.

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

0. **Faster transfers by the prolongations of the passes at degree 0** — estimated, medium effort. Since 2026-10-22 the
   levels with blocks keep the prolongations of their passes (see "Transfers by the prolongations of the passes" in
   Done); at degree 0 their sparse products are slower than P's (+27..+68%), because the factors have many rows of one
   non-zero (the injections of the kept faces) and the restriction runs over all the coarse faces of each pass (327k
   rows against 57k for R at k=0 n=32). A kernel per pass: the kept faces as an index array (a gather for the
   prolongation, a sum for the restriction), the removed rows in CSR, and the passes applied in one parallel region,
   could make them win there too: the setup -3..-14% of the product, and 22% fewer non-zeros read.
1. **`OMP_WAIT_POLICY=passive`** — measured, no code, results unchanged. k=2 (16 threads): solve 7.0-7.3 -> 6.2-6.3 s
   (-12%), setup unchanged or slightly better; k=0: no notable change. (`OMP_WAIT_POLICY=active` is much worse:
   solve 8.9 s.) libgomp reads it at startup, so it cannot be set from `main()`: set it in the environment, e.g.
   `conda env config vars set OMP_WAIT_POLICY=passive -n fhhos4`, and document it. Measured before the optimization of
   the smoothers, after which 16 threads are no longer slower than 1 at k=2 (3.6 vs 3.7 s): re-measure. Re-measured
   through the library (2026-10-08, HArDCore3D 32^3 k=1, solve): slower. 16 threads, `bgs` 1.33-1.43 -> 1.34-1.44 s,
   `hbgs` 0.97-1.22 -> 1.50-1.53 s; 8 threads, `bgs` 1.06-1.17 -> 1.20-1.22 s, `hbgs` 0.72-0.74 -> 1.08-1.11 s.
   Probably dropped: the library can't set it anyway (read at the start of the process).
2. **Flat data structures for the hybrid algebraic meshes** (`HybridAlgebraicMesh`) — done for the default options
   (2026-10-12, "Coarsening passes on flat arrays" in Done: setup 2.4x faster on 1 thread, 3x on 4, at k=0). Next
   steps: the chaining of P and the locality of the loop over the aggregates (see what remains there). Most other
   options followed on 2026-10-13 ("Flat passes for the other options"); still on `HybridAlgebraicMesh`:
   `-coarsening-prolong 1|7|8`, `-prolong 7`, `-fcs i`, `-face-prolong 3`. The notes below are those of the estimate. Main lever at k=0 (the paper's case). Vectors of vectors, a mutex per element, a `std::map` of neighbours
   per aggregate, copied vectors: building and coarsening the meshes (`mesh.Build()` + `mesh.Coarsen()`) take 1.17 /
   0.67 s of the 2.9 / 1.7 s of setup at k=0, sequential / 16 threads (`uamg_harness`, after the local Galerkin
   products; 0.28 / 0.22 s of 3.8 / 1.8 s at k=2), plus freeing them. CSR-like arrays and prefix sums (same numbering
   of the aggregates and coarse faces, so bit-identical) might halve it. The pairwise aggregation itself (greedy, priority order) must stay sequential:
   parallelizing it changes the aggregates. Measured breakdown, over all passes, k=0 n=32, sequential / 16 threads
   (2026-10-03, before the optimization of 2026-10-04 in Done, which made the auxiliary meshes 0.26 -> 0.05 s and
   `Build()` 0.55 -> 0.45 s sequential): neighbours loop of `Build()` 0.39 / 0.09 s, of which the extraction of the
   couplings was ~0.1 s; auxiliary coarse meshes 0.26 / 0.18 s; aggregates' neighbours (`std::map`/`set`) 0.23 / 0.04 s;
   `BuildQ_T`/`BuildQ_F` (triplets, 1 non-zero per row for most rows) 0.21 / 0.12 s; removed faces 0.17 / 0.04 s;
   interface collapsing (sequential) 0.16 / 0.19 s; freeing 0.10 / 0.16 s; other `Build()` steps 0.13 / 0.10 s.
   Re-measured 2026-10-12 (see "Setup breakdown" in Current profile), and extended to the whole pass: at k=0, the
   adjacency of the cells and faces is the pattern of A_T_F (CSR) and its transpose; the coarse faces numbered by a
   parallel sort of the pairs of aggregates (the order of the interface collapsing: by the first aggregate, then the
   neighbour); Q_T, Q_F, Pi and P_F (idea 4) written directly in CSR, without triplets; `Theta()` per aggregate (idea
   3); buffers reused from one pass to the next instead of freed. That covers ~75% of the setup (meshes 1.47, P_F
   0.73, Q_T/Q_F 0.24, products 0.21, freeing 0.10 of 3.57 s on 1 thread). Estimate, unverified: setup 2-3x faster on
   1 thread, more on 4 threads (the sequential pairwise aggregation over flat arrays: a few tens of ms). Large effort,
   in steps that can each be bit-identical (same aggregates, numbering and order of the sums).
3. **`Theta()` without `SparseMatrix::block()`** — done in the flat passes (default options); the other options still
   use `HybridAlgebraicMesh::Theta()`. Measured, small effort, bit-identical if the blocks and the solves are the same. `HybridAlgebraicMesh::Theta()` (the reconstruction of P_F, `-A_TcTc^-1 A_TcFc` per coarse cell)
   extracts its dense blocks with `block()`, which scans the row from its start for each face: 0.53 / 0.29 s of the
   3.8 / 1.8 s of setup at k=2 (sequential / 16 threads: it scales poorly), 0.15 / 0.07 s at k=0 (`uamg_harness`,
   2026-10-04). One pass over the rows of the cell, as in `BuildElementFaces()`, gives all the blocks; then a
   parallel fill without triplets. `CouplingValue()` (`-fcs i`) and `BuildHighOrderTraceOnRemovedFaces()` do the same.
4. **Local P_F** — done in the flat passes, bit-identical (the sums in the order of the global products). Estimated,
   medium effort, rounding-level differences. The rows of P_F on the removed faces only
   involve the faces of their aggregate: `P(f,:) = (1-w) Y(f,:) - w D_f^-1 sum_{g!=f} S(f,g) Y(g,:)` (block Jacobi,
   w = 2/3), with Y = the first row of Theta of the aggregate on the removed faces, the injection on the kept faces.
   Computed per aggregate from the local matrices (`LocalMatrices`), they would replace the assembly of the rows of
   the removed faces, `BlockJacobi::IterationMatrix()`, the product `J * Y` and the two row selections: 0.45 s
   sequential at k=2 (J 0.21 s, `J * Y` 0.11 s, rows of the removed faces 0.07 s, selections 0.06 s), 0.39 s at k=0
   (0.14, 0.07, 0.15, 0.03 s); ~0.15 / 0.12 s on 16 threads. They are also the rows the local Galerkin product reads
   in P. The assembled P is still needed (chaining, `A_T_Fc = Q_T^T A_T_F P`).
5. **Parallel transpose** — estimated, small effort, bit-identical (a transpose is exact). Replaces Eigen's sequential
   transposes in `UncondensedLevel::SetupRestriction` (`R = P^T`, 0.24 s on 16 threads at k=2 in the old profile),
   `HybridAlgebraicMesh::Build()` (column-major copy of `A_T_F`, 0.20 s), `SparseMatrixOps::Transpose` and
   `FullFromLower`. Since the local Galerkin products, the last two are no longer in the default path (only with the
   coarse `A_F_F` and the options that keep the global products). Re-measure: at most ~0.45 s of the 1.8 s of setup
   at k=2 on 16 threads, less at k=0.
6. **Parallel smoother** — the library's default is the block Chebyshev (`bcheb4`, degree 2) for a symmetric matrix,
   and on several threads the hybrid Gauss-Seidel (`hbgs,hrbgs`, scalar kernels at k = 0; see Done: solve -15 to -45%
   on HArDCore3D's meshes against `bgs`) for a non-symmetric one; the program keeps `bgs,rbgs` (it
   changes the iteration counts and depends on the number of threads: opt-in only). What remains:
   - The Chebyshev smoothers (see Done, 2026-10-15): on 8 threads, faster than `hbgs` in the 5 cases measured in the
     program (2x on the GMSH tetrahedra at k >= 1), independent of the numbering and of the number of threads, but
     slower on 1 thread and for symmetric matrices only. Now the library's default for a symmetric matrix; in the
     client codes on 8 threads (see Done): Disk++ 1.1-2.0x faster than `hbgs` at k >= 1 except the hexagons at k=1 (its
     numbering defeats the hybrid sweeps), HArDCore3D a tie (cubes, prismatic duals) to 1.2x (Voronoi, k=2).
   - fhhos4's tetrahedral meshes (GMSH numbering, little locality): the hybrid smoother loses 5-6 iterations at
     k = 0 (28 -> 33-34) and gains nothing there. A multicolour Gauss-Seidel, or a renumbering of the chunks
     (see "Renumbering the fine unknowns"), might do better; gain unknown.
   - Determinism, and the sequential sweeps on 1 thread: done (see Done, "Deterministic hybrid Gauss-Seidel").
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
7. **Renumbering the levels of a non-symmetric matrix in their downwind order** — measured in part, medium effort.
   Instead of sweeping in the downwind order (`SweepOrder`), permute each level that gets an order once at the setup
   (its operator, the rows of its prolongation and the columns of the finer one, the restrictions; the fine level's
   vectors at the entry and exit of the solve): the smoothers then sweep in their natural order, with the locality and
   the residual deduced from the sweep of the natural kernels, and `SweepOrder` goes away. Gain: an ordered iteration
   costs 0.09-0.1 s at 32^3 k=1 (convection-dominated), a natural one ~0.06 s (the fine faces sorted along x before
   the setup, scratch driver: 4 iterations at 0.056 s): ~0.04 s per iteration, and the order would pay in time from a
   cell Péclet number ~1 instead of ~15-30 (see Done, "Downwind order across the Péclet numbers"). Cost, measured on
   the 32^3 fine level, P A P^T: Eigen's generic permutation 470-500 ms at k=1 (18-32 ms at k=0): not usable; a
   hand-written one (rows copied to their new position, columns relabeled and sorted per row, parallel; checked:
   B x_new = (A x)_new to 1e-16) 135 ms on 1 thread / 28 ms on 8 threads at k=1, 9 / 3 ms at k=0. Sorting the columns
   once per block row (same pattern for the rows of a face) should bring k=1 to ~40-50 ms on 1 thread (copying the
   9.4M non-zeros is the floor; estimate), plus the coarse levels and the prolongations (~+20-30%). Only on the levels
   that get an order (never symmetric or diffusion-dominated). Not done (the user's decision, 2026-10-11: keep it as a
   possibility). Done on the levels in single precision on one process (2026-11-30 the finest, 2026-12-05 the
   coarse ones and the default, see Done, `PermuteInDownwindOrder`): solve x0.68-0.85 on HArDCore3D's 32^3
   convection-dominated systems, the coarse levels x0.95-1.01 of it. What remains: the levels in double (their
   operator in double is the setup's, read after their order: a copy) and on several processes; then `SweepOrder` goes
   away.

Possible now that reordering the arithmetic operations is allowed (rejected so far because not bit-identical):

- **Shorter dependency chains in the sweeps** — estimated, small effort. In `BlockRowRhs` (forward block sweeps,
  row by row) the sum of a row is one chain of ~40 dependent subtractions at k=2 (3-4 cycles each): 2 to 4 partial
  sums would bring the forward sweep (~11 ms on the fine level, k=2 n=16) closer to the SpMV (~7-8 ms).
- **Residual of the block pre-smoother from the sweep** — tried (2026-11-03), not kept: its premise does not hold
  (half of the matrix is not half of the memory traffic), the pre-smoother gains nothing; the only gain, on several
  threads, came from FCG's A d (FCG's own A d in parallel, below, gets it directly). The code, on 8e8a146e:
  `build/gs_resid/residual-from-sweep.patch` (not in the repository; with a test, `ResidualFromTheSweep`, and its
  docs). `BlockGaussSeidel` deduced the residual and A x from its last sweep, as `GaussSeidel`
  (`CanOptimizeResidualComputation()`: one process, the natural order, the sequential sweeps, no l1 term; CSR and
  block CSR, double and float): `r_I = P_I (x_old - x_new)`, `P_I` the blocks of the block rows processed after I
  (`U_I` forward, `L_I` backward); `P_I x_old` from the partial sums of the sweep's right-hand side (after the lower
  blocks, `b_I - L_I x`: the sweep unchanged, bit for bit), then `P x_new` subtracted in a parallel pass
  (`SubtractOffDiagonalProducts()`). The cycle skipped its `b - A x` after the pre-smoothing, and the multigrid's
  `CanOptimizeResidualComputation()` (the fine post-smoother's) became true with `bgs`: FCG took A x from the cycle
  (the post-smoother's; in mixed precision the cycle's product in double, parallel) instead of its own symmetric
  product (`selfadjointView`, sequential). The same iterations (ctest 395/395, MPI 22/22); the residuals of the
  iterations the same to the 3 digits printed.
  Kernels (`build/gs_resid/bench/`, not in the repository; the fine matrix of Cube-tet n=10 k=2 exported by
  `-export mg`: 69,696 rows, 2.75M non-zeros; 1 thread, medians): "half of the matrix" is not half of the memory
  traffic. In CSR the two halves of each row are interleaved, and the whole matrix is streamed anyway: Eigen's product
  2.05 ms, its product by `triangularView<StrictlyUpper>()` 2.05 ms, the pass over the upper (or lower) blocks row by
  row 2.02-2.05 ms (2.5 ms with the rows of a block row read together). In block CSR the halves are contiguous within a
  block row: double 1.28 ms against 1.27 ms for the block product (with a software prefetch of the next block row's
  chunk ~0.93 ms: not kept, tuned to this machine), float 0.50 against 0.70 ms (2D k=2, blocks of 3: double 1.65-1.91
  against 1.60 ms, float 0.95-1.0 against 1.18 ms). Three first versions were slower on 1 thread (solve +4..+18%):
  `P_I x_old` summed apart in the sweep (two passes over each row: the backward sweep +0.8 ms); the block size
  dispatched at each block row in the pass (2.3-2.5 ms in double block CSR); the block CSR kernel by ranges around the
  diagonal block instead of a test per block (the plain sweeps from x = 0 +13..+25%).
  Attribution (the same binary, with and without, by temporary environment switches, with the pass dispatched at each
  block row; best of 2, solve time ratios, below 1: faster): Cube-tet n=16 k=2 on 8 threads, the pre-smoother's
  residual alone x1.02 (CSR), x1.00 (double block CSR), x0.99 (mixed precision), with FCG's A x from the cycle x0.96,
  x0.93, x0.85; on 1 thread (Cube-tet n=10 k=2, Square-tri n=128 k=2), all of it: CSR x0.98-0.99, the block storages
  x1.03-1.10.
  Final (`build/gs_resid/measure.sh`, not in the repository: the binary of 8e8a146e, built before its commit (version
  string `e06adaaa-dirty`), against the new one, interleaved, best of 2, plugged in; `fcguamg -smoothers bgs`, k=2;
  solve (s) and its time ratio, below 1: faster), the same iterations:

  | Case | Threads | Iterations | Double CSR | Double block CSR | Mixed precision |
  |---|---|---|---|---|---|
  | Cube-tet n=10 | 1 | 34 | 0.448 -> 0.467 (x1.04) | 0.430 -> 0.424 (x0.99) | 0.334 -> 0.316 (x0.95) |
  | Square-tri n=128 | 1 | 19 | 0.411 -> 0.398 (x0.97) | 0.388 -> 0.376 (x0.97) | 0.332 -> 0.345 (x1.04) |
  | Cube-tet n=16 | 8 | 33 | 1.752 -> 1.586 (x0.91) | 1.702 -> 1.402 (x0.82) | 1.322 -> 1.141 (x0.86) |

  On 1 thread within the noise (one pass over the matrix replaced by another), on 8 threads faster (FCG's product
  parallel). The real "half of the matrix" needs no pass at all (next idea).
- **Residual from the block sweep without the extra pass (symmetric matrices)** — estimated from the measurements
  above, medium effort, on top of the patch above. The pass `P x_new` after the sweep costs about one product by A
  (CSR: ~2 ms per smoothing at Cube-tet n=10 k=2 on 1 thread; the two of an iteration, pre and post, ~4 of its
  ~13 ms). For a symmetric A,
  `U_I x_new = sum_{J>I} A_JI^T x_J`: scattered from the lower blocks of each later block row J right after the solve
  of x_J, while the sweep has them in cache: no pass at all, up to ~-30% of the solve on 1 thread, less the scatter's
  flops in the sequential sweep. Needs the smoother to know the matrix symmetric (the non-symmetric ones use it too:
  `-uamg-nonsym`, the library's `SetupNonSym()`); the Galerkin operators are symmetric to rounding only, which is
  enough for a residual.
- **The block size dispatched once per sweep in `BlockGaussSeidel`** — estimated, small effort. The sweeps dispatch it
  at each block row (`ProcessBlockRow()` -> `DispatchBlockSize()` -> `BlockRowRhs()`); in the residual pass of the
  patch above, dispatching it once per pass took the double block CSR pass from 2.3-2.5 to 1.3 ms (1 thread). The same
  in the sweeps may help the block CSR sweeps (a sweep from x = 0, which skips the upper blocks, 2.2-2.8 ms against
  1.8-2.0 ms for a full one in double block CSR).
- **FCG's own A d in parallel** — estimated from the attribution above, small effort; not the priority (2026-11-03).
  When the multigrid doesn't return A x (its fine post-smoother is a Gauss-Seidel that doesn't deduce it: `bgs` and
  the parallel hybrid sweeps; Chebyshev does), FCG computes `A.selfadjointView<Eigen::Lower>() * d`
  (`FlexibleConjugateGradient.h`), sequential in Eigen. Taking A x from the cycle instead gave x0.96 (CSR), x0.93
  (double block CSR), x0.85 (mixed precision) on Cube-tet n=16 k=2, 8 threads; a parallel product (the full matrix,
  row-major, or a parallel symmetric one) should give most of it, for every such smoother. The full matrix is not
  bitwise symmetric (the Galerkin operators, above): its product changes FCG at rounding level (as the patch did).
- **Block CSR storage for k>=1** — done (2026-10-23, below; `Utils/BlockSparseMatrix.h`, always with the mixed
  precision, `BlockCSRStorage` / `-uamg-bcsr` in double). One column index per block instead of one per
  coefficient (12 -> ~8 bytes per non-zero at k=2) and dense block-vector products (vectorizable): the solve kernels
  are memory-bound, so maybe -20-30% on the sweeps, residuals and intergrid transfers at k>=1. Sized by the profile
  of 2026-10-19 (Chebyshev, 8 threads, the fine SpMV at the machine's bandwidth): 5 fine products per iteration are
  61% of an iteration at k=2 in 3D (12 -> 8.1 bytes per non-zero with 6x6 blocks: solve ~-18%), 33% in 2D (3x3: 8.4
  bytes, ~-10%; the coarse levels, block size 1, are 31% there).
  Prototype (2026-10-23, `build-python/profile/bcsr/bcsr_bench.cpp`, not in the repository; the condensed matrix of
  the library on the exported NGSolve systems, library flags (no `-march`), median of 30): one block per pair of
  coupled faces, column-major, one column index per block. The blocks are full (no stored zero): float 4.13 (6x6) /
  4.53 (3x3) bytes per non-zero instead of 8.1-8.3 (double 8.1-8.5 instead of 12.1-12.3). The same summation order:
  results bitwise those of CSR. 8 threads, float (the mixed precision), CSR -> block CSR with the block size known at
  compile time (one instance per size, chosen by a switch once per call): product 3D k=2 3.32 -> 1.37 ms (x2.43), 2D
  k=2 3.88 -> 1.81 ms (x2.14); the Chebyshev pass (`BlockChebyshev::Pass()`: residual, D^-1, updates) with the LU
  solves of the blocks 4.21 -> 2.49 ms (x1.69) / 7.37 -> 4.95 ms (x1.49), with their inverses 1.99 ms (x2.11) / 2.91
  ms (x2.53). 1 thread: pass x1.74 (LU) / x2.57 (inverses) in 3D, x1.21 / x3.03 in 2D. Double, 8 threads: pass
  x1.42-1.59 (3D), x1.37-1.68 (2D). The block size read at run time (loops bounded by it): pass x1.07 (3D, LU) and
  x1.02 (2D): no gain without the compile-time sizes. `-march=native`: the same on 8 threads. Building the blocks from
  the double CSR, 8 threads: 57-68 ms against 12 ms for the float CSR copy (unoptimized: a sort per block row;
  the first row of a block row gives its block columns when the blocks are full). Estimated from the 4 fine passes
  per iteration: 3D k=2 27k cells 32 -> ~24 ms per iteration (inverses; ~25 with LU), 2D k=2 189k 76 -> ~58 ms
  (inverses; ~66 with LU); BDDC / U-AMG end to end 0.79 -> ~0.9 (3D k=2), 0.81 -> ~0.88 (2D k=2).
  In the library (2026-10-23, LU solves of the blocks as before; `bench/run_bcsr.sh`, `summary_bcsr.py 8`: the 12
  NGSolve cases, 8 threads, the three modes alternated, best of 2): the same iterations in all the cases and modes.
  Solve per iteration against double CSR: double block CSR x0.74-0.94, mixed precision (block CSR) x0.62-0.89 (mostly
  0.64-0.77; it was x0.72-1.02 in CSR): 3D k=2 27k cells 36.5 -> 30.4 / 24.8 ms, 2D k=2 189k 84.7 -> 79.3 / 65.5 ms,
  3D k=3 6k 26.7 -> 19.7 / 16.6 ms. Setup: double block CSR +0.02..+0.22 s (the copy), mixed precision unchanged (the
  blocks instead of the CSR copy in float). BDDC / U-AMG end to end, double CSR -> mixed precision: 2D k=1 0.92-0.96
  -> 0.99-1.08, k=2 0.61-0.77 -> 0.69-0.84, k=3 0.49-0.65 -> 0.65-0.66; 3D k=1 0.92-1.63 -> 1.07-1.83, k=2 0.63-0.72 ->
  0.77-0.91, k=3 0.49-0.58 -> 0.66-0.73.
  Then the inverses of the diagonal blocks in the Chebyshev smoother only (2026-10-23, the user's decision: the
  smoothers, not the static condensation; `BlockChebyshev::ApplyInverseBlock()`, summed in double, fused in the passes,
  the block size known at compile time in block CSR; Lanczos too; the block Jacobi smoothing of the coarsening
  prolongations and the Gauss-Seidel smoothers keep the LU solves): the same iterations and accuracy (NGSolve's HDG
  against its direct solver, k = 1-4). `bench/run_bcsr.sh TAG=inv` against the LU run: solve per iteration in mixed
  precision x0.83-0.97 (mostly 0.83-0.90), in double CSR x0.86-1.08. Against the double CSR with LU of the morning:
  mixed precision per iteration 3D k=2 27k 36.5 -> 22.9 ms, 2D k=2 189k 84.7 -> 55.9 ms, 2D k=3 47k 59.6 -> 32.0 ms.
  BDDC / U-AMG end to end, mixed precision (the best BDDC of the run): 2D k=1 1.11-1.21, k=2 0.82-0.91, k=3 0.68-0.71;
  3D k=1 1.21-2.00, k=2 0.82-0.93, k=3 0.70-0.78.
- **`-DENABLE_NATIVE_ARCH=ON`** (AVX2, FMA) — to measure. FMA and wider vectors change the rounding (now allowed);
  the binary then only runs on CPUs like the build machine's.
- **Inverse diagonal blocks** in the block smoothers — done (2026-10-23, the user's decision: in all the block smoothers,
  not in the block Jacobi smoothing of the prolongations nor in the static condensation): Chebyshev fused in its passes
  (see "Block CSR storage"), Gauss-Seidel (also hybrid), SOR and Jacobi by `BlockDiagonalSolver::SmootherMethod =
  Inverse` (`-diag-block-solve lu|inv` forces both uses). `FullPivLU::inverse()` is the LU solve of the identity: a
  singular block gives the map of the LU solve, as before. The test suite unchanged (the papers' iteration counts, with
  `bgs,rbgs`); the program with `bgs,rbgs` (fcguamg, 8 threads, best of 3 interleaved): Square-tri n=64 k=2 18
  iterations, solve 0.768 -> 0.671 s (x0.87), Cube-tet n=8 k=2 32 iterations, 1.854 -> 1.630 s (x0.88).
  Before (`DiagBlockSolveMethod::Inverse`, an existing option of `BlockDiagonalSolver`, not the default): the solve of a 6x6 block becomes a matrix-vector product, without the
  chain of divisions of the LU solve. Measured (micro-benchmark, k=2 n=16): block solves of a fine sweep 3.2-3.8 ->
  1.1 ms, fine sweeps x1.11-1.24, level-1 sweeps x1.06-1.13 (~5% of the solve); results differ by ~1e-16 (relative).
  Using the inverse of the diagonal is allowed, but the LU solve also handles singular blocks (rank < block size),
  which an inverse doesn't: choose the method per block (inverse if `FullPivLU::rcond()` is large enough, LU
  otherwise), and check the iteration counts. In the Chebyshev smoother (the library's default; profile of
  2026-10-19 above): 4 block-solve sweeps per iteration on the fine level, 22% of its smoothing at k=2 in 3D (3.6 ms
  per sweep on 1 thread), ~40% in 2D (3x3 blocks: 11.3 ms per sweep, as much as an SpMV); also 10 sweeps in the
  Lanczos of the setup. Estimate: solve -13% / -7% (Cube-tet k=2, 1 / 8 threads), -22% / -12% (Square-tri k=2).
  Measured end to end (2026-10-22, the library with `DefaultMethod = Inverse` in a copy of the sources,
  `~/code/fhhos4-variants/inverse-blocks`, through the NGSolve adapter, `~/code/fhhos4-ngsolve/bench/`, NGSolve's HDG,
  12 cases k = 1-3, best of 2): the same iterations; on 1 thread the solve -16% (2D k=2 92k cells, 1.29 -> 1.08 s) and
  -12% (3D k=2 27k cells, 3.20 -> 2.82 s), the setup unchanged; on 8 threads no consistent gain (solve x0.86-1.27,
  mostly within +-7%, the noise between runs): the solve is bound by the bandwidth there (the fine products), not by
  the block solves. Worth it for the runs on few threads; the singular blocks still to handle (see above).
- **Gauss-Seidel in block CSR and in single precision** — done (2026-11-03, the user: "Implement the block CSR and
  single precision Gauss-Seidel"; `.scratch/uamg/issues/08`). `BlockGaussSeidel` (all its variants: hybrid, l1) in
  block CSR in double and in float, `GaussSeidel` (scalar, the levels of degree 0) in float; the mixed precision now
  also for a non-symmetric matrix (the library's default `MixedPrecision` applies to `SetupNonSym()`). The double path
  bit-identical (`solutions.sh`: 68 of 70 runs OK, the 2 others the known `fcgaggregamg` k=1 failure); in double, the
  block CSR sweeps are those of CSR, bit for bit (`HybridGaussSeidelTest.BlockCSR`). The program (`fcguamg -smoothers
  bgs`, `gcruamg -uamg-nonsym`: `l1hbgs,l1hrbgs`), double CSR / double block CSR (`-uamg-bcsr`) / mixed precision
  (`-uamg-mixed`, block CSR in float) interleaved, best of 2, plugged in (`build/gs_mixed/bench.sh`); solve (s) and its
  time ratio to double CSR (below 1: faster), the same iterations in all the modes:

  | Case | Threads | Iterations | Double CSR | Double block CSR | Mixed precision |
  |---|---|---|---|---|---|
  | Cube-tet n=10 k=2 | 1 | 34 | 0.439 | 0.410 (x0.93) | 0.304 (x0.69) |
  | Square-tri n=128 k=2 | 1 | 19 | 0.383 | 0.378 (x0.99) | 0.310 (x0.81) |
  | Cube-tet n=16 k=2 | 8 | 33 | 1.667 | 1.558 (x0.93) | 1.219 (x0.73) |
  | Cube-tet n=16 k=2, `-uamg-nonsym` | 8 | 35 | 1.740 | 1.646 (x0.95) | 1.183 (x0.68) |
  | Square-tri n=256 k=2 | 8 | 20 | 2.080 | 1.923 (x0.92) | 1.595 (x0.77) |
  | Square-tri n=256 k=2, `-uamg-nonsym` | 8 | 29 | 2.661 | 2.574 (x0.97) | 1.905 (x0.72) |
  | Cube-tet n=32 k=0 | 1 | 28 | 0.740 | - | 0.657 (x0.89) |
  | Cube-tet n=32 k=0 | 8 | 28 | 0.579 | - | 0.526 (x0.91) |

  The block CSR alone gains little (x0.92-0.99, against x0.74-0.94 for Chebyshev); likely cause, not measured: a sweep
  sums each row in one chain of dependent operations (see "Shorter dependency chains in the sweeps"), which fewer bytes
  per non-zero don't shorten.
  HArDCore3D (`hho-diff-advec-reac`, the library's defaults for its non-symmetric systems: the l1 hybrid block
  Gauss-Seidel; `build/gs_mixed/h3d/ab.sh`): the library of 2703e7ee preloaded (the levels in double: `MixedPrecision`
  did not apply to `SetupNonSym()`) against the new default (mixed precision), plugged in. The 14 runs of
  `compare_h3d_after.sh`'s advection section (gcube16 k=0-2, `M0`, tet4, voro10; diffusion-dominated `-c 1 2 3 0` and
  convection-dominated `-c 1 1 5 0`; 4 threads): the same iterations, the same L2 and energy errors (to the 6 digits
  printed). gcube32, 8 threads, best of 2, HArDCore3D's "Solving time" (wall: the library's setup and solve): the same
  iterations and errors; diffusion-dominated k=1 (24 it) 1.15 -> 0.87 s (x0.76), k=2 (29 it) 2.87 -> 2.08 s (x0.72);
  convection-dominated k=1 (7 it) 0.64 -> 0.46 s (x0.72), k=2 (12 it) 1.61 -> 1.42 s (x0.88). Peak memory unchanged
  (3.4 GB at k=2: the assembly's).
  Then the scalar sweeps of degree 0 in l1 Gauss-Seidel too (the fix of k=0 on several processes, see "Distributed
  memory"), the same A/B against `e06adaaa` (`build/gs_mixed/h3d/ab_k0.sh`; one process, the l1 terms of the chunks of
  the threads): the same errors; iterations +0 in 9 of the 14 small runs, +1-2 in 4 (gcube16 k=0 26 -> 27, k=1 18 -> 19,
  `M0` k=1 7 -> 9), gcube16 k=0 convection-dominated 4 -> 8; gcube32 the same but convection-dominated k=1 7 -> 8; the
  solve times within the noise (best of 2: 0.88 / 0.88, 2.17 / 2.13, 0.54 / 0.49, 1.39 / 1.46 s).

From the comparison with NGSolve's BDDC (2026-10-19; results in `CLAUDE.md`, "Python module"; profile above), U-AMG
1.2-2x faster at k=1, 1.1-1.5x slower at k=2 on 8 threads, where its iterations cost 1.15-1.75x more (with the new
interface, setup + solve: 1.3-2.2x faster at k=1, a tie to 1.35x slower at k=2, 1.2-1.45x slower at k=3 with the bases
sorted by degree, though with 40-45% fewer iterations; end to end 1.1-1.8x faster at k=1, 1.15-1.45x slower at k=2,
1.35-1.55x slower at k=3):

- **Single precision for the multigrid hierarchy** — done (2026-10-23, below), the library's default
  (`MixedPrecision`), opt-in in the program (`-uamg-mixed`). The cycle
  (operators, prolongations, smoothers' blocks) stored and applied in float, FCG and its residuals in double (a
  preconditioner only needs a few digits; FCG is flexible). The solve is bound by the memory bandwidth on 8 threads
  (the fine SpMV at 34.5 GB/s): half the bytes per value, up to ~1.5-2x on the solve with block CSR. The risk is the
  iteration count (rounding in the Galerkin products, the Chebyshev bounds): prototype on the exported systems
  (`build-python/profile/`) before any code in the library.
  Convergence measured by emulation (2026-10-23; a copy of the sources, `~/code/fhhos4-variants/float-cycle`,
  `FHHOS4_FLOAT_CYCLE=1`): every value the cycle would store in float rounded to float (the operators of the levels,
  the fine one as a copy for the smoothing, the transfers and passes' prolongations, the smoothers' blocks, the
  cycle's vectors at the output of each kernel and in the K-cycle's inner FCG), the arithmetic and the dot products in
  double; the outer FCG/GCR (vectors, A z: the fused A x of the post-smoother disabled on the fine level) and the
  coarsest solve in double. One cycle's output moves by 1.1e-7 (K) / 7e-8 (V) relative. Iterations: the same in the 12
  NGSolve cases (k = 1-3, 2D/3D, Chebyshev, the library's defaults), and in 39 of 40 hard program runs with FCG/GCR,
  the program's (bgs,rbgs, P_F) and the library's settings (bcheb4, -coarsening-prolong 10): Square4quadrants
  heterog 1e8 k=0-2, Square-cart aniso 100 and 1e4 k=0-1, Kellogg on the locally refined mesh k=0-1 (also orthonormal
  bases), Square-poly k=0-1, Square-tri k=2-3, Cube-tet n=16 k=0-2, non-symmetric (-uamg-nonsym, GCR); the other one
  -1 (Square-poly k=0, library settings, 25 -> 24). The test suite: 47 failures, all expected: the multigrid alone as
  the solver (40: -s mg, uamg, libuamg, aggregamg; the emulation rounds the iterate itself there, a real
  implementation would keep it and its residual in double, defect correction) and exact comparisons at 1e-11-1e-12
  (7: Chebyshev's error polynomial, pass prolongations, hybrid Gauss-Seidel against its reference, one-sweep downwind
  solve). The fine level's x in the cycle, its passes and the vectors: no effect on the convergence at float precision.
  First implementation (2026-10-23, `~/code/fhhos4-variants/mixed-precision`, not in the repository): the cycle
  templated, the levels set up in double then copied in float (+0.05-0.34 s of setup with Eigen's `cast<float>()`,
  replaced by a copy of the structure); A z for FCG in double after the cycle (FCG's own `selfadjointView` product is
  sequential: a first version that left it to FCG lost the gain). Same iterations, solve x0.68-1.03.
  In the repository (2026-10-23): the levels' matrices produced in float (`UncondensedLevelOf<float>`): the setup of
  the double precision, its results stored in float as they are produced (the coarse operators assembled in float
  from the local matrices, the transfers rounded), the only copy the finest operator in float (CLAUDE.md, "U-AMG:
  details and measurements"); each cycle on the residual of the current x in double (iterative refinement: the cycles
  alone too). A version that set the levels up in float from float copies of the blocks changed the aggregates where
  the couplings nearly tie (2D k=1 92k and k=3 92k: +1 iteration; the program's Square-tri n=16 k=0 with the cycles
  alone: 32 iterations instead of 29, a convergence rate 0.60 instead of 0.56) and saved no setup time. The double path
  bitwise HEAD's (12 NGSolve solves: FCG, GCR, V/W preconditioner). NGSolve's HDG (`bench/run_single.sh TAG=single2`,
  `summary_single.py 8 single2`: the 12 cases of the BDDC comparison, 8 threads, double and float alternated, best of
  2): the same iterations in all the cases (also at tolerance 1e-12 on the meshes of `test_ngsolve.py`, k = 1-4, and in
  the 30 program runs of `UAMGMixedPrecisionProgram`); solve x0.72-1.02 (mostly 0.79-0.89; 2D k=2 92k cells 52 -> 37
  ms per iteration, 3D k=2 27k 36 -> 32); the library's setup x0.89-1.14 (mean 0.99: unchanged); end to end -4..-20%
  but 3D k=3 9k (+7%, the solve a tie); BDDC / U-AMG double -> float 2D k=1 0.87-0.98 -> 0.98-1.10, k=2 0.62-0.74 ->
  0.77-0.81, k=3 0.52-0.60 -> 0.60-0.66; 3D k=1 0.89-1.57 -> 1.05-1.73, k=2 0.62-0.76 -> 0.68-0.79, k=3 0.52-0.59 ->
  0.53-0.55. CSR in float saves 4 of the 12 bytes per non-zero (the column index stays), FCG's A z and vectors stay in
  double: the larger gains need the block storage. Stationary use (`Krylov::None`): the defect b - A x and the residual
  each cost a fine product in double per iteration (one could be saved: the residual of an iteration is the defect of
  the next).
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
- **Fewer Lanczos iterations for lambdaMax** — estimated, small effort, changes the Chebyshev coefficients (a decision:
  the iteration counts may move). 10 iterations, 143 / 67 ms of the setup (1 / 8 threads) at k=2 in 3D, 0.30 / 0.13 s
  in 2D (10-14%). The inverse diagonal blocks would make each iteration cheaper anyway.
- **The coarse levels in 2D** — measured, not explored: 31-45% of the solve at k=2 (the k=0 p-level has 1/3 of the
  fine rows, and the K-cycle visits it twice per iteration). Its SpMV scales 1.6x on 8 threads, its diagonal sweep not
  at all (0.15 -> 0.21 ms). Options (all changing the method, opt-in): a V-cycle below the first coarse level, or
  Minus2-like intermediate p-levels, which don't exist at k=2.
- **`PCoarsening::Minus1`** (k, k-1, ..., 0) — measured 2026-10-22 (NGSolve's HDG through the adapter, 8 threads, bases
  sorted by degree): 40-50% fewer iterations than the default `Minus2` (3D k=2 27k cells 42 -> 25, k=3 35 -> 22; 2D
  k=2 16 -> 8), but no faster: each K-cycle iteration costs 1.8-1.9x (3D k=2 37 -> 65 ms, 2D k=2 101 -> 191 ms): the
  K-cycle visits the second level twice per iteration, and with `Minus1` it is the degree k-1, almost as costly as the
  fine level (3D k=2: 3x3 blocks, 1/4 of the fine non-zeros; 2D: 2x2, 4/9), where `Minus2` gives degree 0 at k=2 (1/36
  in 3D); the levels below are visited 4x instead of 2x. Totals -2% to +7%. With a V-cycle: iterations doubled
  (49-52); W-cycle no better than K.
- **V-cycle on the p-levels, K-cycle on the h-levels** (`CycleType::VK`, 2026-10-23; a patch,
  `~/code/fhhos4-variants/vk-cycle.patch`, not kept): to get Minus1's convergence without its double visits. Measured
  (NGSolve's HDG through the adapter, 8 threads, a warm-up, 2 runs; solve times): it doesn't keep Minus1's convergence
  (3D k=2: 25 -> 35 iterations, Minus2 + K: 42; k=3: 22 -> 35): most of Minus1's gain comes from the K-cycle's double
  visits of the p-levels. Iterations ~20% cheaper, ~15% more numerous. 3D: k=1 1.35 -> 1.26 s (-6%), k=2 1.53 -> 1.56-1.71
  (+3-10%), k=3 1.32-1.45 -> 1.20-1.24 s (-10%, with Minus2); 2D much worse (iterations x1.6-3: k=2 16 -> 26, k=3 10 -> 31;
  solve +33-68%: the degree-0 level, visited once, is too weak a correction). No robust gain: not kept.
- **The library's parameters, no code change** (2026-10-23, NGSolve's HDG through the adapter, `bench/params_sweep.py`,
  8 threads, a warm-up, best of 2, setup + solve at tolerance 1e-8; 2D k=2 189k, k=3 92k, 3D k=1 69k, k=2 27k, k=3 9k
  cells): Chebyshev degree 1,1: iterations x1.6-2 (3D k=2 42 -> 71), each ~30% cheaper: +12-19%; 1,2: +2-18%; 3,3:
  fewer iterations (3D k=3 35 -> 24), each 30-35% costlier: 3D k=3 -6%, 2D k=3 -2%, 3D k=2 -1%, 3D k=1 +4%, 2D k=2
  +19%; `CoarseningFactor` 8 (one level fewer): -3% to +1%. The defaults are at the optimum: closing the gap with BDDC
  (iterations 1.5-3.5x costlier at k >= 2: 5 passes of the fine matrix and 4 block sweeps per iteration, bound by the
  bandwidth on 8 threads, against one pass and cache-resident local solves for BDDC) takes fewer bytes per fine pass.
- **The extraction of the blocks from a monolithic matrix** (`ExtractBlocksSym()`, after the interface redesign:
  "The inputs of the library read in place" in Done): 0.17-0.32 s on 8 threads for 28-40M non-zeros, only 1.8-2.5x
  faster than on 1 thread. It reads the rows of the cells twice (`A_TT`, then `A_TF`: one `BuildByRows` per block), and
  `BuildByRows` writes each block twice (its chunks, then their concatenation); the map of the DoFs is filled
  sequentially. Expected: one pass on the rows of the cells for both blocks, written once (counts, then the
  values), about 2x. Bit-identical. Worth it for the frameworks that assemble a monolithic matrix (NGSolve, PETSc's
  AIJ).

Other candidates:

- **The halo exchange of the distributed products behind `Diag * x`** — not measured, small effort, bit-identical (the
  same sums). `DistributedMatrix::Multiply()` exchanges the ghost values and waits (`UpdateGhosts()`, `MPI_Waitall`),
  then computes `Diag * x`, then `Offd * ghosts`. Posting the receives and sends, computing `Diag * x`, then waiting and
  adding `Offd * ghosts` hides the exchange behind the larger part of the product (PETSc's MPIAIJ product does so,
  from memory); the Chebyshev smoothers (products) too. Expected: little on one node (MPI through shared memory, the
  solve bound by the bandwidth: "Distributed memory (MPI)"), more across nodes; less than hoped if MPI makes no
  progress outside its calls (MPICH by default) while the OpenMP threads compute.
- **Coarsening prolongation without its block-Jacobi smoothing** (`-coarsening-prolong 5`, P_F^(0), instead of the
  default 6, P_F) — measured (2026-10-12), rejected (the user's decision: the anisotropic case worsens too much). It
  skips `BlockJacobi::IterationMatrix()` and the product `J * Y` in each pass, and P gets sparser; the operator
  complexity doesn't change (the pattern of the coarse operators comes from the aggregates). FCG + U-AMG, the program's
  defaults otherwise, best of 2 (`build/bench_prolong/`, `summary.txt`), iterations and setup / solve / total ratios
  P_F^(0) / P_F, 1 thread (4 threads):
  - Cube-cart k=0 n=32: 15 -> 15 its, setup 0.91 (0.89), total 0.92 (0.91); Cube-tet k=0 n=32: 28 -> 29, setup 0.89
    (0.90), solve 1.14, total 0.94 (0.96); Complex-tet n=4: 25 -> 25, total 0.88 (0.92); Cube-tet-aniso20 n=16: 62 ->
    63, total 0.93 (0.96); Square-tri k=0 n=512: 26 -> 23, total 0.91 (0.95); Square-tri k=1 n=256: 17 -> 17, total
    0.95 (0.94); Cube-tet k=1 n=16: 33 -> 33, total 1.03 (0.99); Cube-tet k=2 n=16 (4 threads): 33 -> 33, total 0.97;
    Cube-cart k=1 n=16: 9 -> 9, 0.08-0.09 s either way;
  - Cube-cart-aniso100 n=32: 9 -> 16 its, solve 1.98 (1.88), total 0.98 (1.05); Heterog1e8 n=256: 22 -> 27 its,
    solve 1.21, total 1.00 (1.12).
  Setup -5 to -15% at k=0 (at k >= 1, the passes run on the k=0 p-level only: -3 to -9%), total -4 to -12% on the
  isotropic homogeneous cases, but the iterations nearly double on the strong anisotropy and grow by 23% on the
  heterogeneous case, as in the paper's comparison of the variants.

- **MUMPS on a larger coarsest level** — measured (2026-10-12), rejected for now: no gain on HArDCore3D's 32^3
  systems. MUMPS 5.8.2 (sequential library, automatic ordering, OpenMP + OpenBLAS threads) as the coarse solver of the
  scratch driver (`MumpsSolver` in `build/bench_nonsym/driver.cpp`, `driver_mumps`, linked to the conda env `diskpp`'s
  MUMPS; analysis + factorization at the setup, a solve per visit; `SYM=1` on the symmetric path), against Eigen's
  `SparseLU` / `SimplicialLDLT`; same iterations and residuals to 3-4 digits. The coarsening divides the size by
  ~4-5 per level, so the coarsest-size limit (`MatrixMaxSizeForCoarsestLevel`, 1000) of 10000 / 30000 / 100000 removes
  one / two levels / all the multigrid at k=0 (at k=1, the coarsest is then the p-level k=0). Setup + solve, best of 2,
  4 threads (`build/bench_mumps/bench_coarse_mumps.sh`, `runs.txt`, `summarize_mumps.py`), relative to today's
  (Eigen, <= 1000 rows):

  | System | MUMPS, today's levels | MUMPS ~3200-3800 rows | MUMPS ~16600-18300 rows | MUMPS ~95000 rows | Eigen ~3200-3800 rows |
  |---|---|---|---|---|---|
  | diffusion-dominated k=0 (0.50 s) | 1.05 | 1.10 | 1.50 | 2.29 (direct solve) | 1.45 |
  | diffusion-dominated k=1 (1.30 s) | 0.99 | 1.03 | 1.19 | 1.67 (17 its instead of 24) | 1.17 |
  | convection-dominated k=0 (0.44 s) | 0.95 | 0.97 | 1.43 | 2.57 (direct solve) | 1.70 |
  | convection-dominated k=1 (0.80 s) | 0.89 | 0.94 | 1.16 | 2.05 | 1.15 |
  | symmetric part k=0, FCG (0.50 s) | 1.01 | 1.10 | 1.36 | 1.90 (direct solve) | 1.45 |
  | symmetric part k=1, FCG (1.18 s) | 0.94 | 0.91 | 1.08 | 1.55 | 1.10 |

  1 thread: the same picture (MUMPS ~3300 rows 0.96-1.13, ~17000 rows 1.15-1.41, direct 1.52-2.75). MUMPS factorizes
  10-35x faster than Eigen (~3500 rows: 10-23 vs 40-275 ms; ~17000 rows: 0.15-0.24 s vs 2.6-8 s in an earlier sweep)
  and solves 2-3x faster, but the levels a larger coarsest level removes are cheap (setup 0.01-0.04 s), whereas it
  costs its factorization and a solve at each visit: the K-cycle visits the coarsest level 30-180 times per solve in the
  diffusion-dominated cases, 0.8-1.2 ms per MUMPS solve at ~3300 rows, 3-5 ms at ~17000 (2-3x the time of solves back to
  back: the factors are evicted between visits). MUMPS on the whole fine system at k=0: its factorization alone (0.9-1.4
  s) exceeds U-AMG's setup + solve. It would matter if the coarsening stopped early on a large coarsest level, where
  Eigen takes seconds; with today's levels, MUMPS is within the noise of Eigen (0.89-1.05).

  In the program (a temporary `ENABLE_MUMPS` option, removed after the measurement: coarse solver `mumpsch`, LDL^T
  without pivoting; MUMPS 5.7.3 from conda-forge's `mumps-seq`, without OpenMP: its threads are OpenBLAS's,
  `OPENBLAS_NUM_THREADS` set to the number of threads; the input copied to MUMPS's coordinate format, 1-based, one
  triangle when symmetric: it takes no CSR), FCG +
  U-AMG with the default smoothers (`bgs,rbgs`), setup + solve relative to today's (`ch`, <= 1000 rows), one run
  (2D, 4 threads: best of 3) (`build/bench_mumps/bench_program_mumps.sh`, `program/`, `parse_program_mumps.py`):

  | Problem (today's setup + solve) | threads | MUMPS, today's levels | MUMPS, 1-2 levels less | MUMPS, 2-3 levels less |
  |---|---|---|---|---|
  | Cube-tet k=0 n=32 (4.71 / 3.10 s) | 1 / 4 | 1.08 / 1.07 | 9998 rows: 1.03-1.07 / 1.05-1.08 | 57111 rows: 1.53 / 1.84 |
  | Cube-tet k=1 n=16 (1.11 / 0.96 s) | 1 / 4 | 1.00 / 1.01 | 7666 rows: 1.05-1.08 / 1.14-1.25 | 43656 rows: 1.17 / 1.43 |
  | Square-tri k=0 n=512 (15.0 / 9.47 s) | 1 / 4 | 1.09 / 0.97 | 7169 rows: 1.02 / 0.93 | 28207 rows: 0.98 / 0.94 |
  | Square-tri k=1 n=256 (4.38 / 3.13 s) | 1 / 4 | 0.93 / 0.96 | 7045 rows: 0.99 / 0.93 | 51859 rows: 1.07 / 1.05 |

  The same iterations (+-1). In 3D, a larger coarsest level is slower; in 2D (where the fill-in of a sparse direct
  solver is low), 0.93-0.94 on 4 threads at 7000-28000 rows, of which 0.96-0.97 come from MUMPS at today's size: at
  the edge of the noise (runs within 3-10% of each other). Dropped (the user's decision).

- **Several aggregations at once (one P_F and one Galerkin product per level instead of one per pass)** — measured
  with existing options (2026-10-03, sequential): rejected as a default, no gain at k=0. The default aggregates can't
  be kept: the passes after the first aggregate on `A_T_Fc = Q_T^T A_T_F P`, where P_F depends on S (block Jacobi),
  so the intermediate Galerkin products are what the next pass sees, and they carry the anisotropy. Iterations (Cube-tet
  k=0 n=32 / Cube-cart-aniso100 n=32 / n=64 / Cube-tet-aniso20 n=16 / Cube-tet k=2 n=16), default 28 / 9 / 9 / 62 / 35:
  - aggregate with all neighbours at once, ignoring the strength (`-cs mn`): 35 / 39 / 49 / 60 / -;
  - passes on the cheap operators of Q_F, then one P_F (`-prolong 6 -coarsening-prolong 3`): 31 / 17 / 19 / 63 / 41.
    The averaged Q_F spreads the strong coupling of the removed faces over all the coarse faces: from the second pass
    on, the aggregates no longer follow the anisotropy (aniso100 n=32, level 1: 4109 aggregates and 23607 faces instead
    of 4096 and 23040). With `-face-prolong 2` (0 on the removed faces): 64 / 28 / - / 67 / -, but the same Q_F then
    also breaks the final reconstruction (`Theta()` no longer preserves the constants): to separate the two, the
    aggregation would need its own coupling operator (code);
  - passes driven by P_F, then one P_F (`-prolong 6`): 30 / 10 / 10 / 65 / 38: the one-shot P_F alone costs 1-3
    iterations;
  - `-cs dpa` (2 passes per level): 24 / 9 / 9 / 54 / -, but at k=0 7 levels and an operator complexity of 2.79 instead
    of 1.73 (solve 0.71 -> 0.96 s).

  Setup of a dedicated implementation of "passes on cheap operators, one P_F" (the setup of `-prolong 6
  -coarsening-prolong 3` minus the products of the passes that it computes uselessly, from the profile): k=0 ~3.6 s
  vs 3.55 s, no gain (the final P_F and Galerkin product on the fine level take 1.05 s: the one-shot P has as many
  non-zeros as the chained one, 2.10M vs 2.11M); k=2 ~6.3 s vs 8.6 s, but 41 iterations instead of 35 (setup + solve
  12.5 -> ~10.7 s). At most an opt-in for k>=1, if a cheap coupling operator that keeps the anisotropy is found.

- **Renumbering the fine unknowns for locality** (e.g. reverse Cuthill-McKee on the face graph) — measured on the
  kernels only (micro-benchmark, RCM): k=0 n=32, mean |i-j| 38000 -> 1900, fine SpMV 2.7 -> 2.0 ms, Gauss-Seidel
  sweeps -5 to -15%; k=2 n=16: ~-10%. Changes the order of the Gauss-Seidel sweeps, hence the iteration counts:
  opt-in only, and the gain is modest. Not worth it on its own.
- **Restriction without R** — measured (micro-benchmark, 2026-10-03): slower, saves memory only. `rc = P^T r` computed
  from the rows of P (row i adds `r_i P(i,:)` into rc, a scatter): R (= P^T, as many non-zeros as P) is then neither
  stored (25 MB at k=0 n=32, 115 MB at k=2 n=16) nor transposed in the setup (`R = P^T`: 0.24 s at k=2, see idea 5).
  But the scatter is slower than Eigen's `R * r`: k=0, 2.9 vs 2.0 ms sequential, 2.0 vs 0.9 ms on 16 threads
  (per-thread coarse vectors, then summed); k=2, 6.6 vs 6.3 ms and 4.9 vs 3.4 ms. Consecutive fine faces add into the
  same coarse entries (a dependency through memory), and the parallel version pays for its buffers and their sum.
  Keep R, unless memory runs short. This is not matrix-free: P is still stored (see the next item).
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
  by S, plus scatters into the coarse vector (slower, see above). So restriction would keep `R * r`, and R is as
  large as P. Drawbacks: one implementation per prolongation option; the coarse mesh data (aggregates, Θ, D^-1) must
  survive the setup in compact arrays; the setup still builds P for the Galerkin product P^T S P (the peak memory
  doesn't drop). Rounding-level differences (the factors are applied in another order, and the coefficients <= 1e-15
  of P are no longer dropped): check the iteration counts. A cheaper first step, with the same gain on the 1-non-zero
  rows: store the kept faces of P as an index array (coarse face of each kept face: a copy, bit-identical) and only
  the removed rows in CSR.
- **Prolongation in place**: `x.noalias() += P*e` instead of `x += P*e` (a temporary): bit-identical, -5..10% of the
  prolongation (micro-benchmark), ~1% of the solve; needs a `Level::AddProlongation()` (U-AMG overrides `Prolong()`).

- `Level::ComputeGalerkinOperator()` computes `R * A * P` with Eigen's sequential products: used by the multigrids
  with the Galerkin operator that don't set their coarse operators themselves (e.g. the geometric multigrid with
  `-g 1`). `SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(R, A), P)` gives the same matrix, bit for bit.
  Not measured yet: profile those setups first.
- C-AMG (`AggregAMG::GalerkinOperator`): sequential loop and triplets. Making it faster changes the U-AMG/C-AMG
  comparison of the paper (whose timings are tied to release 1.0 anyway).
- Memory: peak 1.33 GB for Cube-tet k=0 n=32 (whole run). The paper's n=64 extrapolates to 10-11 GB, too close to
  13 GB. Running the paper sizes here would first need a memory profile (probably the mesh and the assembly rather
  than the AMG: unverified).

## Measurements moved from CLAUDE.md (2026-10-26)

Kept as they were written there; some repeat entries of "Done" in another form.

### U-AMG's design choices

- **Condensation by cells, completed rows**: computing `A` in the pattern of `A_FF`, completed only where `A_FF` lacks
  couplings, vs all the rows completed: 1.3x (1 thread) to 1.8x (8 threads) slower when all are completed.
  HArDCore3D 32^3, k = 1 (285,696 face DoFs, 9.2 M non-zeros in `A`): setup from the blocks 0.71-0.80 s vs 0.38-0.50 s
  from `A` on 1 thread, 0.25-0.35 s vs 0.17-0.29 s on 8; same solve. The products of a row of `A_FT W` gathered per
  cell (2026-10-24): the former scattered accumulation cost 3 ns per multiply-add, 2.3x slower. What remains (24^3
  hexahedra k = 2, 1 thread: 0.07 s constructor, 0.2 s values pass, 0.1 s transpose vs 0.15-0.2 s for a client's local
  Schur complements) is memory traffic; reordering the rows, prefetching, register blocking: no gain
  (`build/bench_cond/`).
- **Boundary faces, collapsed (`-uamg-bfc`) / removed** (2026-10-24, `build/bench_neumann/`): program 2D cart and tri
  equal or +1; HArDCore3D Cartesian equal, Tetgen tetrahedra +10..+17% (k=0 44 / 38), Voronoi +1..+2 (once 28 / 20);
  Disk++ (structured meshes) equal or -1..-2. HArDCore3D pure Neumann through the former condensed interface + the
  client's pin: errors = BiCGSTAB.
- **Full Neumann test case** (`-tc fullneumann`, 2D): fine at the default tolerance up to n=32 (`fcguamg` =
  `fcglibuamg`), but `fcglibuamg` erratic beyond (tri n=64 k=2: 198 iterations vs 21 for `fcguamg`; with
  `-coarse-solver lu`, not converged, L2 error 0.22), `fcguamg` unaffected by luck of the rounding.
  With the kernel handling (`SingularMatrix`, 2026-10-27, `build/bench_lib/neumann/`): tri k=2 n=64 21 iterations
  through the library (198 before), = `fcguamg`; n=128 21 (default tolerance). At tolerance 1e-12, before the
  projection of the cycle's output, the library's true residual grew from 3.7e-12 (x1.5 per iteration: the kernel
  component of the iterates) and the solve stopped at 200 iterations (n=128); with it, a plateau at 1.3e-12 (146
  iterations; 28 at 1e-11), the attainable accuracy of the true residual there (the program's FCG follows its
  recurrence residual: 30), both at the L2 error of the direct solver. n=64 at 1e-11: the same iterations in the
  program and the library (tri k=0/1/2: 27/21/28, cart k=0/1: 23/15; `mg` 11/16/20, 12/10). The toy system of
  `UAMGLibrary.SingularMatrix` (n=64, pure Neumann): NaN residual without it. On 1 to 4 processes (`build-mpi`, tri
  GMSH n=64 k=2, 1e-11, `-smoothers` default bgs,rbgs): 28 iterations, L2 error 3.31e-10 = direct, through the library
  (before: refused, the program condensed the full Neumann system itself) and the program. The toy system distributed
  (`DistributedLibrary.SingularMatrix`, n=60): Reconstruction 18 on one process, 19 on 2 and 4, 15 on 3;
  HarmonicExtension 14 on one and 3, 18-19 on 2 and 4 (the regular system: 18-19).
- **HArDCore3D pure Neumann** (`hho-diffusion -b N -c 1 2`, 4 threads, 2026-10-27, `build/bench_lib/clients_1027/neumann/`):
  fhhos4 (1e-12) vs HArDCore3D's BiCGSTAB (DoF 0 pinned): gcube16 k0/1/2, k1l0: 24/17/26/20 vs 183/295/370/302 iterations;
  tet4 k0/1/2: 39/53/66 vs 258/396/526; voro10 k1: 20 vs 282. Its discrete Neumann data are incompatible (relative
  component along the kernel: gcube k0 3.9e-4, k1 1.9e-7, k2 < 1e-10; tet4 k0 7.9e-3, k1 6.1e-5): fhhos4 projects, the
  pin puts it on one equation, so the errors differ where it is large (gcube k0 L2 0.0044 vs 0.022, tet4 k0 0.043 vs
  0.35; tet4 k1 0.0108 vs 0.0097, energy equal) and are equal where it is not (gcube k2: 0.00142038 both).
- **Disk++ pure Neumann** (`poisson_solver`, all boundaries Neumann, u = exp(x) sin(pi x) sin(pi y) [sin(pi z)], 1e-10,
  4 threads, 2026-10-30, `~/code/diskpp/build/bench/logs_neumann_1030/`; its direct solver has no pure Neumann
  treatment, so against the Dirichlet problem of the same u): iterations Neumann / Dirichlet, triangles level 4 k0/1/2
  2/18/21 vs 2/18/21, quadrangles k1 11 vs 11, hexagons k1 14 vs 9, tetrahedra level 2 k0/1/2 2/29/42 vs 2/25/33.
  Energy errors of the same order as the Dirichlet ones (triangles k2 2.92e-4 vs 2.86e-4, tetrahedra k2 2.55e-2 vs
  2.09e-2), and of order k+1 under refinement (triangles level 4 -> 5: k1 ratio 3.98, k2 7.98; tetrahedra level 2 ->
  3, k1: 4.08). Relative component of the data along the kernel removed: triangles k0 7.9e-5, k1 6.7e-8; tetrahedra
  k0 1.6e-3, k1 2.0e-4, k2 2.1e-6.
- **Disk++ vector Laplacian** (`vector_laplacian -s fhhos4`: `VectorComponents = Dimension`, the library's defaults,
  1e-10, the default threads, on AC, 2026-10-31, `~/code/diskpp/build/bench_vector/`; structured meshes of the unit square,
  n^2 squares of 2 triangles, and of the unit cube, n^3 cubes of 6 tetrahedra; the app's u, Dirichlet everywhere): the
  L2 errors of its direct solver (sequential MUMPS on the condensed system) to the printed digits, of order k+2
  (triangles k1: ratios 8.1-8.3, k2: 15.8-16.0). Iterations, triangles n=16/32/64/128: k0 17/18/25/23, k1 17/18/18/18, k2 19/20/20/21; tetrahedra
  n=4/8/12/16: k0 15/22/25/26, k1 22/26/27/28, k2 29/33/35 (n=16 k=2 not run: memory). Disk++'s solver time (setup and
  solve) and peak RSS against the direct solver: triangles n=64 k2 0.20 s / 281 MB vs 0.27 s / 413 MB; tetrahedra n=8
  k1 0.25 s / 268 MB vs 1.00 s / 796 MB, k2 0.99 s / 1.04 GB vs 4.78 s / 2.13 GB.
- **Disk++ linear elasticity, translations only** (`linear_elasticity -s fhhos4`: `VectorComponents = Dimension`, the
  coarse levels without the rotations, the library's defaults, 1e-10, at most 200 iterations, the default threads,
  2026-11-14, `~/code/diskpp/build/bench_vector/logs_elast/before_1114.txt`; mu = 1; the meshes of the vector
  Laplacian above, and beams [0,8]x[0,1] (triangles) and [0,4]x[0,1]^2 (tetrahedra), n elements per unit length; the
  L2 errors, or the norm of the solution on the beams, of its direct solver to the printed digits). The baseline
  before the rigid body modes on the coarse levels. Iterations:
  - Dirichlet everywhere (the app's u), lambda = 1: triangles n=16/32/64/128 k1 30/33/34/36, k2 31/34/36 (n=128 not
    run); tetrahedra n=4/8 k1 29/34, k2 35/40. Disk++'s solver time (setup and solve): triangles n=64 k1 0.27 s, k2
    0.35 s; tetrahedra n=8 k1 0.33 s, k2 1.13 s.
  - Dirichlet everywhere, lambda = 1000: triangles n=16 k1 192, all the others not converged; tetrahedra n=4 k1 133,
    k2 135, n=8 not converged.
  - Beam clamped at x = 0, free elsewhere, under its weight, lambda = 1: not converged on any mesh (triangles n=8/16/32,
    tetrahedra n=2/4, k1 and k2; relative residual 7e-10 on triangles n=8 k1, 4e-10 on tetrahedra n=2 k1).
  - Degree 1 kept on all the h-levels (no p-level; a temporary switch in the library, removed; the same day,
    `logs_elast/hp_h_*`), still translations only, k1, against the lines above: no better. Dirichlet, lambda = 1:
    triangles n=16/32/64 36/55/62 (30/33/34), tetrahedra n=4/8 26/42 (29/34), slower (tetrahedra n=8: 0.60 s vs
    0.33 s). Beam: not converged, but tetrahedra n=2 (114). lambda = 1000, triangles n=32: not converged.
  - With the rigid body modes in the near null space (`linear_elasticity -r`: the rotations about the origin,
    2026-11-14, the library's implementation, its levels in double precision; `logs_elast/after/times_double_1114.txt`,
    best of 3, the default threads, on AC). Iterations and time of the setup + the solve, translations only -> with
    the rotations (x: the time ratio, below 1 = faster with the rotations; -: not converged in 200 iterations).
    - Beam, triangles, to 1e-6: k1 n=16 155 -> 21 (0.40 s -> 0.19 s, x0.47), n=32 120 -> 21 (1.31 -> 0.77, x0.59),
      n=64 145 -> 23 (5.86 -> 3.81, x0.65); k2 n=16 110 -> 17 (0.46 -> 0.26, x0.56), n=32 138 -> 17 (2.12 -> 1.15,
      x0.54). The iterations no longer grow with n.
    - Beam, tetrahedra n=4, to 1e-8: k1 178 -> 34 (0.77 s -> 0.65 s, x0.85), k2 - -> 33 (2.28 s without converging
      -> 1.77 s).
    - Dirichlet everywhere, lambda = 1, to 1e-8: fewer iterations but slower. Triangles n=64: k1 28 -> 21 (0.19 s ->
      0.38 s, x2.0), k2 29 -> 15 (0.28 -> 0.52, x1.9); tetrahedra n=8: k1 28 -> 22 (0.26 -> 0.98, x3.7), k2 32 -> 21
      (0.92 -> 2.54, x2.8).
    - Why slower per unknown: the setup costs 3.5 to 6 times more (the copies of the blocks in the other bases,
      triangles n=64 k1 0.047 s -> 0.18 s, tetrahedra n=8 k1 0.076 -> 0.48), and an iteration about 2 (2D) to 3.4
      (3D) times more: 3 or 6 DoFs per face on the h-levels instead of 2 or 3, in double precision, and the Krylov
      method recomputes A x (no residual from the cycle).
    - Single precision on the levels (the first implementation, as the prototype): the beam of triangles n=64 k1
      diverges (relative residual 185 after 200 iterations; 23 iterations in double), and n=32 k1 takes 37 iterations
      instead of 21. The true residual on the 2D beams stalls around 1e-7 to 1e-9 with or without the rotations, in
      double too (n=32 k1: 4.9e-8 after 200 iterations): hence 1e-6 above; not investigated (conditioning of the
      beam?). The counts "to 1e-8" of the prototype read FCG's recurrence residual, 8 times below the true one at
      the recomputation: discarded.
  - Larger problems, against Disk++'s direct solver (sequential MUMPS LU on the condensed system; 2026-11-15, one
    run each, 8 threads, on AC, runs killed under 4 GB of available memory, about 5 GB of RSS: "killed";
    `build/bench_vector/run_large.sh`, `logs_elast/large/summary.txt`). Disk++'s solver time (setup and solve) and
    peak RSS of the whole run: MUMPS / translations only (iterations) / with the rotations (iterations); x: the time
    ratio against MUMPS, below 1 = faster than MUMPS.
    - Beam, triangles, to 1e-6: n=64 k1 (395k unknowns) 1.78 s, 1.1 GB / 6.94 s (145), 0.95 GB, x3.9 / 4.41 s (23),
      1.5 GB, x2.5; n=64 k2 (593k) 3.14 s, 2.3 GB / 10.3 s (157), 2.2 GB, x3.3 / 6.80 s (18), 3.5 GB, x2.2; n=128 k1
      (1.58M) 7.91 s, 4.5 GB / 24.0 s (135), 3.7 GB, x3.0 / 19.6 s (25), 5.8 GB, x2.5.
    - Beam, tetrahedra, to 1e-8: n=8 k1 (230k) 5.01 s, 2.6 GB / 7.62 s (188), 1.1 GB, x1.5 / 7.83 s (34), 2.1 GB,
      x1.6; n=8 k2 (461k) killed / 18.4 s (193), 4.5 GB / killed; n=12 k1 (767k) killed / 24.3 s (188), 3.8 GB /
      killed.
    - Dirichlet everywhere, lambda = 1, to 1e-8: triangles n=128 k1 (196k) 0.84 s, 0.76 GB / 1.01 s (30), 0.48 GB,
      x1.2 / 2.35 s (21), 0.77 GB, x2.8; k2 (293k) 1.92 s, 1.2 GB / 2.01 s (32), 1.1 GB, x1.05 / 3.57 s (16), 1.8 GB,
      x1.9; tetrahedra n=12 k1 (179k) 5.19 s, 2.3 GB / 1.51 s (29), 0.91 GB, x0.29 / 5.35 s (23), 1.7 GB, x1.03;
      n=12 k2 (358k) killed / 4.41 s (34), 3.6 GB / killed; n=16 k1 (429k) killed / 3.22 s (30), 2.2 GB / 11.6 s
      (23), 3.9 GB.
    - Reading: in 2D MUMPS wins everywhere at these sizes (as on diffusion). In 3D with the translations only,
      fhhos4 wins on Dirichlet (x0.29, 2.5 times less memory) and runs where MUMPS no longer fits. With the
      rotations, the iterations stay flat (23-25 in 2D, 34 in 3D) but the setup dominates (triangles n=128 k1: 9.9 s
      of setup for 9.75 s of solve; 3.8 s of setup with the translations only) and the memory is 1.5 to 1.8 times
      that of the translations only: the copies of the blocks in the other bases (ADR-0003's exception) are the
      first thing to remove.
  - Without the copies (2026-11-15: the blocks read in place, the levels of degree >= 1 in the given bases, the
    functions as the prolongation of the last p-level; the same runs, with the rotations only,
    `logs_elast/large_nocopy/summary.txt`). Disk++'s solver time, peak RSS (iterations), with the copies -> without
    (x: the time ratio, below 1 = faster without the copies).
    - Beam, triangles, to 1e-6: n=64 k1 4.41 s, 1.5 GB (23) -> 3.13 s, 1.1 GB (24), x0.71; n=64 k2 6.80 s, 3.5 GB
      (18) -> 4.11 s, 2.3 GB (18), x0.60; n=128 k1 19.6 s, 5.8 GB (25) -> 13.5 s, 4.3 GB (25), x0.69.
    - Beam, tetrahedra, to 1e-8: n=8 k1 7.83 s, 2.1 GB (34) -> 5.56 s, 1.5 GB (34), x0.71; n=8 k2 killed -> 11.0 s,
      4.7 GB (33); n=12 k1 killed -> 20.5 s, 4.8 GB (35).
    - Dirichlet everywhere, to 1e-8: triangles n=128 k1 2.35 s, 0.77 GB (21) -> 1.52 s, 0.57 GB (21), x0.65; k2
      3.57 s, 1.8 GB (16) -> 2.11 s, 1.2 GB (16), x0.59; tetrahedra n=12 k1 5.35 s, 1.7 GB (23) -> 3.06 s, 1.2 GB
      (23), x0.57; n=12 k2 killed -> 6.04 s, 3.8 GB (20); n=16 k1 11.6 s, 3.9 GB (23) -> 7.53 s, 2.8 GB (23), x0.65.
    - The library's setup (`Verbosity` 1): triangles n=128 k1 beam 2.65 s (9.9 s with the copies), n=64 k1 0.60 s,
      k2 1.01 s; tetrahedra n=8 k1 0.83 s, n=12 k1 3.49 s. The iterations are those of the copies (within 1). The
      memory is that of the translations only plus 5 to 30% (the levels in double precision, 3 or 6 DoFs per face
      on the h-levels). Against MUMPS (time ratio, above 1 = slower than MUMPS): the beam of tetrahedra
      n=8 k1 x1.1 (5.01 s), the two others run where MUMPS is killed; the 2D beams still lose (n=128 k1: x1.7).
    - Where the time of an iteration goes (2026-11-15, the two largest beams at k1, the solve time / the iterations;
      translations only with the levels in single precision, the same in double (`MixedPrecision` false,
      `logs_elast/precision_single|double`), with the rotations (double)): triangles n=128 0.145 s / 0.222 s /
      0.352 s; tetrahedra n=12 0.110 s / 0.191 s / 0.418 s. Double precision costs x1.5 (2D) to x1.7 (3D) per
      iteration at the same levels; the rest of the gap, 0.13 s (2D) and 0.23 s (3D), more than half of the
      iteration in 3D, comes with the levels of the functions (3 or 6 DoFs per face instead of 2 or 3). Not
      profiled by level. Single precision on the levels of degree >= 1 alone would save at most the first part,
      about 0.08 s per iteration: x0.78 (2D), x0.81 (3D) on the solve.
    - Done (2026-11-15, `logs_elast/large_mixed`, one run each at `Verbosity` 2): single precision on the levels of
      degree >= 1, double on those of the functions. Less than that bound. Disk++'s solver time, all levels in
      double -> mixed (x: the time ratio, below 1 = faster mixed), the iterations unchanged (within 1). Beams:
      triangles n=64 k1 3.13 -> 2.86 s (x0.91), k2 4.11 -> 3.73 (x0.91), n=128 k1 13.5 -> 13.4 (x0.99); tetrahedra
      n=8 k1 5.56 -> 5.01 (x0.90), k2 11.0 -> 9.30 (x0.85), n=12 k1 20.5 -> 18.7 (x0.91). Dirichlet: triangles n=128
      k1 1.52 -> 1.39 (x0.92), k2 2.11 -> 1.91 (x0.90); tetrahedra n=12 k1 3.06 -> 2.79 (x0.91), k2 6.04 -> 5.66
      (x0.94), n=16 k1 7.53 -> 6.73 (x0.89). Peak RSS 1 to 3% higher (the operator of the finest level in single
      precision, beside the matrix in double). The beams that single precision on all the levels broke converge:
      triangles n=64 k1 24 iterations (diverged), n=32 k1 21 (37).
    - By level (2026-11-15, the setup logs at `Verbosity` 2, `logs_elast/large_mixed` and `levels_constants`).
      Non-zeros of the levels in millions, finest first. Beam of tetrahedra n=12 k1: translations only 47.1, 5.2,
      3.2, 0.92, 0.19, 0.02; with the rotations 47.1, 20.9, 13.0, 3.6, 0.78, 0.09. Beam of triangles n=128 k1:
      31.5, 7.9, 2.0, 0.32, 0.06 and 31.5, 17.7, 4.2, 0.83, 0.13. The first aggregation divides the faces by 3.9
      (3D) but the non-zeros by 1.6 only (the stencil densifies), on both paths; the K-cycle visits a level up to
      twice per visit of the finer one: its work is bounded only if the non-zeros decrease by more than 2. The
      model non-zeros x visits x bytes gives the rotations 4.0 (3D) and 2.6 (2D) times the cost of the translations
      per iteration; measured 3.8 and 2.4. In 3D with the rotations: the finest level about 15% of the bytes moved,
      the level of the functions 26%, the first h-level 32%, the second 18%.
    - Prototype (2026-11-15, temporary switch `FHHOS4_PROTOTYPE_KCYCLE`, `Multigrid::KrylovForKCycle()`, not a
      parameter; `logs_elast/kcycle/summary.txt`, one run each): one inner iteration of the K-cycle instead of up
      to two on the levels with less than R times fewer non-zeros than the finer level (R = 2 or 3), or on the
      level under the finest ("first"). The library's solve time and (iterations): today / first / R=2 / R=3.
      - With the rotations: beam of triangles n=128 k1 8.37 s (24) / 5.71 (25) / 5.51 (25) / 5.65 (25); beam of
        tetrahedra n=12 k1 12.8 (35) / 8.06 (36) / 9.74 (35) / 6.95 (39); Dirichlet tetrahedra n=16 k1 4.03 (23) /
        2.52 (25) / 3.32 (23) / 2.50 (27). R=2: x0.66, x0.76, x0.82; R=3: x0.68, x0.54, x0.62.
      - Constants only (Dirichlet elasticity): tetrahedra n=16 k1 1.64 s (30) / 1.61 (36) / 1.56 (31) / 1.54 (31);
        triangles n=128 k1 0.55 (30) / 0.57 (39) / 0.62 (30) / 0.59 (30): "first" costs iterations, R within the
        noise of sub-second runs.
      - Diffusion, the program (`-s fcguamg -smoothers bgs`, `build/kcycle`): iterations today / R=2 / R=3: Cube-tet
        n=16 k0 26/26/26, k1 33/33/33, n=8 k2 32/32/32; Square-tri n=256 k0 23/23/27, n=128 k1 16/16/17; the work
        (MFlops) and the times within 2%, but Square-tri k0 at R=3 (-8% of work, 4 more iterations, no time gain).
        There the second inner iteration is seldom run (the first one reduces the residual by 4).
    - Implemented (2026-11-15): `KCycleMinimumOperatorReduction` (library default 2; program
      `-kcycle-min-reduction`, default 0), on the bytes of the values only (no indices: independent of the storage),
      the levels decided at the setup, which skip the residual update and its norms (not measurable). The
      elasticity runs below again (`logs_elast/kcycle_final`): the same iterations and times (5.62, 5.69 s (25);
      6.83, 6.74 (39); 2.63, 2.47 (27); constants 1.56, 1.54 (31); 0.61, 0.61 (30)). The reductions that trigger it:
      1.13 (level of the functions) and 1.61 on the beam of tetrahedra, 1.93 with the constants on tetrahedra, 1.75
      and 1.73 on the program's Cube-tet n=32 k0 and k1 (24 -> 25, 26 -> 27 iterations). A level just under the
      threshold can cost more: the toy system of `UAMGLibrary.VectorComponents` (two face functions not coupled,
      the level of degree 0 1.14 times smaller than the finest) takes 13-14 iterations instead of 8-9.
    - The measurements before it, with the prototype of the same rule on the bytes of the operators (the values, and
      one index per non-zero in CSR), R = 2 (`FHHOS4_PROTOTYPE_KCYCLE=b2`, removed; 2026-11-15, plugged in, 8 threads, today / rule interleaved, twice;
      a counter per level tells where the rule stops the inner iterations). Solve times, (iterations); ratios
      rule / today, below 1 = faster.
      - Elasticity with the rotations (`logs_elast/kcycle_bytes`): beam of triangles n=128 k1 9.11, 8.51 s (24) ->
        5.61, 5.75 (25): x0.64; beam of tetrahedra n=12 k1 13.2, 12.9 (35) -> 6.82, 6.74 (39): x0.52; Dirichlet
        tetrahedra n=16 k1 3.97, 3.87 (23) -> 2.58, 2.49 (27): x0.65. The rule stops the level of the functions
        (in double under the finest in single precision) and, in 3D, the first aggregated level: what R = 3 did on
        the non-zeros.
      - Constants only: tetrahedra n=16 k1 1.63, 1.74 (30) -> 1.66, 1.54 (31) (the first aggregated level);
        triangles n=128 k1 0.59, 0.61 -> 0.59, 0.68 (30): the rule never applies.
      - HArDCore3D (`build/kcycle2`, `run.sh hardcore3d`): diffusion `-c 1 2` (gcube 32^3 k1, k2, 48^3 k1,
        tetrahedra cube.6 k1, Voronoi voro-16 k1) and convection-diffusion `1 2 3 0`, `1 1 5 0` (gcube 32^3 and
        48^3 k0, k1, cube.6 k1, voro-16 k1): the rule never applies (every level more than twice smaller in bytes),
        the same iterations, the times within the spread of the two runs (48^3 k1: diffusion 1.58, 1.60 -> 1.66,
        1.59 s; `1 2 3 0` 2.39, 2.43 -> 2.31, 2.39 s; `1 1 5 0` 0.81, 0.85 -> 0.80, 0.91 s).
      - The program, diffusion (`-s fcguamg`, default smoothers, `run.sh program`): Square-tri n=256 k1 0.79, 0.74
        -> 0.80, 0.77 s (14); n=128 k3 0.32, 0.32 -> 0.30, 0.31 (8); n=512 k0 1.40, 1.39 -> 1.39, 1.40 (22);
        Square-cart n=256 k1 0.29, 0.30 -> 0.30, 0.31 (10); Cube-tet n=32 k0 0.52, 0.53 (24) -> 0.50, 0.51 (25);
        n=16 k2 0.98, 0.96 -> 0.97, 0.92 (32); n=32 k1 2.91, 2.69 (26) -> 2.94, 2.82 (27); Cube-cart n=32 k1 0.27,
        0.26 -> 0.26, 0.25 (9); n=64 k0 0.91, 0.91 -> 0.93, 0.89 (15). One more iteration on the two largest
        Cube-tet cases, no time gained or lost beyond the spread.
- **Disk++ linear elasticity, pure traction** (`linear_elasticity -s fhhos4 -t`: the traction of the manufactured
  solution on the whole boundary, no Dirichlet face, `SingularMatrix` with the rigid body modes; against `-r`, the
  same solution imposed on the whole boundary, the same modes in the near null space; 2026-11-16, the library's
  defaults, 1e-10, one run each, the default threads; `~/code/diskpp/build/bench_vector/logs_elast/traction_summary.txt`;
  lambda = mu = 1). Iterations Dirichlet / pure traction (Disk++'s solver time: setup and solve), L2 errors (pure
  traction: after the removal of the rigid motion, its L2 projection on the modes):
  - Triangles n=16/32/64/128: k1 24/26, 26/27, 27/27, 27/29 (n=128: 1.13 s / 1.30 s, x1.15); k2 18/21, 18/21, 19/21,
    19/not converged (21 since the compatibility condition, below). L2 errors within 10% of Dirichlet's, the same
    rates (k1 n=128 3.62e-6 / 3.67e-6, k2 1.320e-8 / 1.324e-8).
  - Tetrahedra n=4/8/12/16: k1 23/35, 29/38, 32/39, 34/40 (n=16: 5.85 s / 7.91 s, x1.35; 3.0 GB of RSS); k2 n=4/8/12
    25/36, 27/35, 26/35 (n=12: 6.34 s / 8.27 s, x1.30; 4.2 GB). L2 errors 3 to 30% above Dirichlet's (the most on the
    coarsest mesh: k1 n=16 1.06e-3 / 1.14e-3, k2 n=12 1.22e-4 / 1.27e-4).
  - The iterations are flat in h, 2-3 above Dirichlet in 2D, 6-12 in 3D. The right-hand side's component along the
    modes removed by the library (quadrature of the traction): at most 8e-7 relative (tetrahedra n=12 k1).
  - Triangles n=128 k2 stalled (before 2026-11-17): the true residual 2.3e-10 from iteration 21 on, 200 iterations
    (10.4 s), the L2 error that of Dirichlet. With a V-cycle (`FHHOS4_TEST_VCYCLE`, a PROTOTYPE switch of the app) 43
    iterations to 8.7e-11 (Dirichlet: 44); one level (`FHHOS4_TEST_COARSE`, the Cholesky of the condensed matrix
    pinned on the modes) 4.5e-12, the attainable accuracy (eps |A| |x| / |b| = 2.5e-12). Not the cause: the single
    precision (2.29e-10 with all the levels in double), the cycle's A e of the unprojected e, the kernel (|A q| / |A| =
    1.6e-15 on the orthonormalized modes).
  - The cause (2026-11-17): the kernel component of the outer residual, the rounding of A x (eps |A| |x|, constant as
    the residual decreases), sent down the levels. Its share of the residual restricted into the level of the
    functions: 2e-16 at the first iteration, x30 every 3 iterations (the rate of the residual), 3e-3 from the 20th (5e-2
    two levels below); the same with all the levels in double. Fixed by the compatibility condition (the right-hand
    side of each cycle and the restricted residuals of the levels in double projected onto Im(A), `docs/uamg.md`): 21
    iterations to 7.1e-11 (2.34 s; Dirichlet 19, 1.92 s on 2026-11-16), and 26 iterations to 9.8e-13 at the tolerance
    1e-12. Each part alone fixed it in a prototype (the right-hand side of the cycle; the restricted residuals; or the
    iterates of the levels in double projected after the post-smoothing instead), with the same iterations on the
    table; recomputing the K-cycle's A c after a projection changed nothing. Elsewhere the same iterations (triangles
    n=128 k1 29 -> 28) and L2 errors; the 3D gap to Dirichlet unchanged (another cause). Triangles k3 (a p-level of
    degree 1 in single precision, with inner K-cycle iterations): Dirichlet / before / after, n=64 15/19/19, n=128
    16/23/19. The scalar pure Neumann: Disk++'s `poisson_solver` (the 11 runs of `build/bench/logs_neumann_1030`,
    rerun with the library before and after) the same iterations and L2 errors, the residuals within rounding; the
    program's `-tc fullneumann -mesh tri -k 2 -n 128 -s fcglibuamg` reached 1e-12 in 23 iterations before the fix, in
    double and with `-uamg-mixed` (no floor). Logs: `logs_elast/final_traction_summary.txt`.
- **`PCoarsening::ToZero`** vs Minus2 (FCG, 2026-10-19; `bgs,rbgs` / `bcheb4`): Square-tri n=64 k=3 10 -> 19 / 14 -> 27,
  k=4 9 -> 21 / 14 -> 30, k=5 7 -> 23 / 11 -> 32; Cube-tet n=8 k=3 29 -> 37 / 50 -> 60.
- **Interpolation of 1**: without the rescaling of the constant modes, L2-orthonormal bases slow U-AMG down (Cube-tet
  n=16, k=0: 44 iterations instead of 26) or make it fail (graded meshes).
- **`HarmonicExtensionOrInject`** vs P_F: setup -3..-21% (1 thread), -2..-9% (8 threads), iterations within 1-2 mostly
  (up to +6 on Heterog1e8 n=256, -3 elsewhere); with ones for the cells, 0-4 more iterations at k=0 (P_F: up to x2.3).
- **Transfers by the prolongations of the passes**: with `-hp-cs h` at k=2, setup -32..-43%, transfers -26..-29%.
- **Non-symmetric couplings**: the couplings of the rows of the matrix (as AGMG's strong couplings) cost 20% more
  iterations than the averaged traces on HArDCore3D's diffusion-dominated convection-diffusion at k = 0, more without
  the downwind order. HArDCore3D convection-dominated 32^3, k = 1: 16 iterations, 4 with the downwind order.
- **Hybrid block Gauss-Seidel** (non-symmetric default on several threads): 0-6 more iterations than the block
  Gauss-Seidel with FCG (a few more with BiCGSTAB), but faster on 8 threads: 15-20% at k = 0, 35-45% at k = 1, 2
  (HArDCore3D cubes and Voronoi); BiCGSTAB or the multigrid alone 2-45% (earlier, non-deterministic version). GCR,
  HArDCore3D diffusion-dominated convection-diffusion 48^3, k = 1: 27 iterations on 4 threads (26 on 1), solve 3.3-3.5 s
  instead of 5.8 s.
- **Chebyshev smoothers**: faster than `hbgs` on 8 threads in the program (up to 2x on GMSH tetrahedra at k >= 1) and in
  Disk++ (1.1-2x at k >= 1), a tie in HArDCore3D (up to 1.2x on Voronoi meshes), slower on 1 thread.
- **Inverse diagonal blocks** in the Chebyshev smoother: solve -3..-17% per iteration, the same iterations; in the
  other block smoothers, program with `bgs,rbgs`: solve x0.87-0.88, the papers' iteration counts unchanged.
- **FCG near the attainable accuracy** (~1e-11 relative on Disk++'s 2D systems at k = 2): the recurrence drifts (8e-13
  for a true 1.4e-11).

### NGSolve

Through the test scripts (2026-10-19/20), then through the adapter (2026-10-22). Benchmark scripts outside the
repository.

- **Accuracy**: solution = NGSolve's sparse Cholesky to 1e-13..1e-14 (2D, 3D, k = l = 1..4; k = 1, l = 2;
  1e-11..1e-12 at k = 3-4 before the library factorized the blocks of `A_TT` instead of inverting them, 2026-10-23).
  Q^k (`test_ngsolve.py`, 33 checks): mapped structured meshes, Square-quad 1024 cells k=1-4 30/29/15/14 iterations,
  k=1 l=2 24, Cube-hex 1000 cells k=1-3 32/41/32, against NGSolve's sparse Cholesky to 1e-12..1e-14.
- **Bases sorted by degree** (2026-10-20), default p-coarsening: k <= 2 unchanged, k=3 21 / 69 iterations instead of
  44 / 96 with `ToZero` (Square-tri 940 / Cube-tet 1259 cells, tolerance 1e-12), k=4 23 / 59.
- **Iterations with `ToZero`** (tolerance 1e-8, 2026-10-19), U-AMG `bcheb4` / `bgs` / NGSolve's BDDC + CG, penalty
  alpha/h: Square-tri 3708 cells, alpha = 4k^2 (NGSolve's tutorial): k=1 11/14/12, k=2 14/19/15, k=3 18/22/19;
  alpha = 10(k+1)^2: 24-29 / 32-36 / 21-30. Cube-tet 3937 cells, alpha = 5(k+1)^2: k=1 24/28/28, k=2 39/44/45, k=3
  46/53/55 (alpha = 4 at k=1 is not SPD in 3D: the Chebyshev setup refuses it). The counts follow the penalty for both
  solvers.
- **Times against BDDC + its CG** (2026-10-19, the same configured tolerance 1e-8, each solver its own norm: BDDC's true
  residuals 6e-8..1.4e-6, U-AMG's <= 1e-8; straight to degree 0; k = 3 skipped): BDDC / U-AMG setup + solve on 8
  threads, Square-tri (alpha = 4k^2) 92k-370k cells: k=1 1.27-1.33, k=2 0.80-0.90; Cube-tet (alpha = 5(k+1)^2): k=1
  25k cells 1.17, 69k cells 1.96 (BDDC's setup 1.70 s vs 0.43 s), k=2 9k-27k cells 0.67-0.76. 1 thread: the same
  trends. With the new interface (2026-10-19, `run_bddc.sh`, `summary_bddc.py`, the same session, best of 2), 8
  threads: setup + solve k=1 1.35-1.39 (2D), 1.34-2.22 (3D), k=2 0.96-1.02 (2D), 0.74-0.92 (3D); end to end (U-AMG:
  uncondensed assembly + extraction + setup + solve; BDDC: condensed assembly + its setup + CG + cell unknowns) k=1
  1.11-1.82, k=2 0.69-0.87 (1 thread: 1.16-1.92, 0.73-0.95). At k=2 the solve is the gap (16 vs 13-14 iterations in
  2D, 42-43 vs 49-52 in 3D, but costlier ones). k=3 (sorted by degree, 2026-10-20, `run_k3.sh`): setup + solve
  0.81-0.85 (2D), 0.69-0.70 (3D), end to end 0.64-0.75 (1 thread: 0.61-0.78), with fewer iterations (10 vs 18 in 2D,
  32-35 vs 54-64 in 3D). BDDC with an AMG coarse solver (`coarsetype="h1amg"`) always slower (51-91 iterations);
  NGSolve's sparse Cholesky a tie in 2D, 6x slower than U-AMG in 3D at 25k cells.
- **The extraction of the blocks** (2026-10-19, `ExtractBlocksSym()` on NGSolve's arrays read in place; before:
  SciPy's slicing and the conversion to Eigen): U-AMG's total -5 to -26%.
- **Through the adapter** (2026-10-22, `bench_bddc.py`, `run.sh`, `summary.py`; the same cases, meshes and tolerances;
  BDDC's form with `symmetric=True` now, faster than above, e.g. 2D k=3 92k cells 2.04 -> 1.53 s; 8 threads, best of
  2), end to end, BDDC / U-AMG's inverse: 2D k=1 0.94-1.02, k=2 0.67-0.75, k=3 0.55-0.63; 3D k=1 0.86-1.66, k=2
  0.67-0.77, k=3 0.47-0.56; U-AMG's true residuals 10-200x smaller (3e-9..8e-9 vs 4e-8..1.1e-6). The adapter's
  preparation 0.03-0.05 s (the DoF tables without loop over the elements: 0.51 -> 0.05 s at 92k cells).
- **Preconditioner mode** in NGSolve's CG on the uncondensed system: slower than the inverse in all the cases, BDDC /
  it 0.21-1.07 (V-cycle), 0.36-1.30 (W-cycle). V-cycle iterations 1.2-5x those of the K-cycle (2D k=3: 53 vs 10), the
  W-cycle's close to them. Per iteration (`bench/iteration_cost.py`, 2D k=2 92k / 3D k=2 27k cells, 8 threads): the
  inverse 41 / 44 ms (one K-cycle 37 / 37 ms, FCG's product by the condensed matrix and vectors; the cells eliminated
  once before the solve, reconstructed once after); the preconditioner mode 55-60 ms: NGSolve's product by the
  uncondensed matrix (cells included) 9 / 11 ms, the cells eliminated and reconstructed 8 / 5 ms and the adapter's
  copies of all the DoFs and Python 7 / 8 ms at every iteration, and the cycle: a V-cycle 30 / 36 ms, barely cheaper
  than the K-cycle (the fine level dominates both).
- **With MPI** (OpenMPI, 2026-10-22, the library's default prolongation): against NGSolve's sparse Cholesky on the mesh
  regenerated on rank 0 (integrals of u and u^2) and `inverse="masterinverse"`, 11 cases x 1-4 processes pass,
  integrals 2e-16 to 6.2e-12, DoFs 3.5e-14 to 8.2e-12 (Square-tri maxh 0.05, Cube-tet 0.15 at tolerance 1e-12: k = l =
  1, 2, 3, and k = 1, l = 2 in 2D; Square-tri 0.015, Cube-tet 0.07 at 1e-10: k = l = 1, 2); also a right-hand side
  CUMULATED (the same solution), the Dirichlet lifting (2D k=2: 30/30/30/32 iterations, 3D: 71). Iterations on 1 / 2 /
  3 / 4 processes the same but Square-tri 0.05 k=1 34/34/33/33, k=3 21/18/18/18, k=1 l=2 33/33/33/32, Cube-tet 0.15 k=1
  48/48/49/48, k=3 69/69/68/68, Square-tri 0.015 k=1 30/30/28/30, k=2 29/29/29/31 (on 2 processes, one holds
  everything: NGSolve's local numbering, the distributed path). Cube-tet 0.07 k=2 (74 iterations), 2 threads per
  process: `UAMG()` 0.43 / 0.73 / 0.54 / 0.40 s, of which the setup 0.25 / 0.38 / 0.30 / 0.21 s (the preparation on one
  process: 0.09 s; on several, 0.18-0.34 s: the full blocks extracted, the exchanges). Without a barrier before the
  setup, the empty rank 0 waited 1.4-1.8 s inside it on 2 processes.

### Code_Aster

Through `KSP_UTIL` (2026-11-17; `docs/clients.md`; the adapter outside the repository): Code_Aster 18.1.8 (conda-forge,
OpenMPI, PETSc 3.25.6), one process, build directory `build-aster`. Its test `ssnv303e` (a clamped beam, 3D_HHO
`LINEAIRE`: k = l = 1, 120 HEXA27, 5994 DoFs, the 6 clamped faces eliminated by `AFFE_CHAR_CINE`, E = 1e7, nu = 0.3),
`STAT_NON_LINE`, `RESI_RELA` 1e-6 (Code_Aster's default), the test's 14 `TEST_RESU` pass (non-regression to 1e-6):
the library's own FCG (`-ksp_type preonly`, the adapter's default since): 50 iterations; PETSc's FCG preconditioned by
one K-cycle on the true residual (`KSP_NORM_UNPRECONDITIONED`): 48 with the rigid body modes, 2705 to 1e-8 with the
translations only; on FCG's default preconditioned residual, 39 and 2199 to 1e-8, but 1e-6 of that residual is 2e-2
of the true one on a random right-hand side. 1e-8 is below what this load can reach: the library's FCG stalls at
4.5e-7 (10000 iterations, Code_Aster's `NMAX_ITER`), PETSc's reported 1e-8 at 58 iterations on its recursively
updated residual (on a random right-hand side of the dump: reported 1e-8, true 9e-7). The library alone
on the same blocks, random right-hand sides: the condensed matrix (4500 rows) has a condition number of 3.5e9
(eigenvalues 0.36 to 1.2e9: a plate 10 x 1 x 0.1, one element in the thickness, bent across it), so double precision
cannot bring the relative residual below eps |A_c| |x| / |b_c|: 6e-10 to 8e-9 for normal right-hand sides, 7e-8 for
uniform ones in [0, 1) (PETSc's `VecSetRandom()`). To 1e-6: 39 to 53 iterations, `MixedPrecision` true and false
within 3 of each other. To 1e-8, at the floor: 50 to 99 iterations with normal right-hand sides, in no order between
the precisions (58 against 90 for one of them); never with uniform ones, the residual wandering by x100 at the floor
until the last iteration (300; the same through PETSc with `-ksp_type preonly -pc_fhhos4_krylov fcg`). The first cycle
multiplies the 2-norm of the residual by 13 to 1200 (the smoother the right-hand side, the more) while the energy norm
of the error drops to x0.85-0.90, what FCG's first step minimizes. Also to 1e-8, so within the floor's noise: 72
iterations with `BlockGaussSeidel`, 53 with `SymmetricBlockGaussSeidel` in double precision, 56 with the V-cycle; the
translations only diverge (200 iterations, 13).

Against Code_Aster's solvers (2026-11-17; `~/code/fhhos4-aster/bench`: `run.sh`, `table.py`): linear elasticity
3D_HHO k = l = 1, `STAT_NON_LINE` (one Newton iteration), one process, `RESI_RELA` 1e-6, E = 1e7, nu = 0.3. The
plate of `ssnv303e` refined (`Mesh.refine()`: 10 x 1 x 0.1, clamped on one end, `FORCE_FACE` on the other) and a unit
cube (`Mesh.buildCube(refine)`, clamped on one face, `FORCE_FACE` on the opposite one). Times: Code_Aster's
factorization (with PETSc, also its conversion of the matrix and the preconditioner's setup) plus its solve; peak: the
resident memory of the whole run (Code_Aster alone: 0.4 GB). fhhos4: the adapter (`KSP_UTIL`, the library's own FCG,
the rigid body modes); GAMG + modes: CG with GAMG, its near null space the same modes (`KSP_UTIL`). Every solution
within 1.6e-7 of MUMPS's.

| Case, DoFs | Threads | MUMPS | `LDLT_SP` | GAMG + modes | fhhos4 (iterations) | Peak: MUMPS, fhhos4 |
|---|---|---|---|---|---|---|
| plate, 6k | 1 | 0.04 s | 0.18 s | 0.85 s (720) | 0.12 s (50) | 0.40, 0.42 GB |
| plate, 43k | 1 | 0.32 s | 0.78 s | 20.5 s (776) | 1.08 s (46) | 0.58, 0.73 GB |
| plate, 321k | 1 | 5.02 s | 20.1 s | | 8.09 s (34) | 2.00, 2.79 GB |
| plate, 321k | 8 | 3.93 s | 17.0 s | | 5.25 s (34) | 2.00, 2.80 GB |
| cube, 22k | 1 | 0.23 s | 0.21 s | 1.11 s (37) | 0.43 s (17) | 0.50, 0.57 GB |
| cube, 167k | 1 | 4.74 s | 3.59 s | 10.8 s (38) | 3.56 s (17) | 1.50, 1.69 GB |
| cube, 167k | 8 | 2.89 s | 2.64 s | | 2.34 s (17) | 1.51, 1.70 GB |

- fhhos4's iterations do not grow with the refinement (plate 50, 46, 34; cube 17, 17); MUMPS's time grows x21 from
  the cube's 22k to 167k DoFs (one thread), fhhos4's x8.3. The next cube (1.3M DoFs) does not fit in the machine's
  13 GB with either. The plate (four elements in the thickness at 321k DoFs) is close to a 2D problem, which favors
  the factorizations; the single-precision factorization `LDLT_SP` loses there (88 iterations; the condition number
  of the plate is beyond single precision's).
- Code_Aster's own `PRE_COND="GAMG"` fails on HHO (10000 iterations, `PETSC_5`, both plates): its rigid body modes
  need a constant number of DoFs per node (`PETSC_18`). With the HHO modes it converges, slowly on the plate.
- fhhos4's 5.25 s on the plate, 8 threads: Code_Aster's conversion to PETSc 0.9 s (all its PETSc solvers), the
  adapter per matrix 1.2 s (the eliminated faces 0.65 s: the CSR arrays copied to numpy; `isSymmetric(0.0)` 0.2 s;
  the four blocks copied by `createSubMatrix()`), the library's setup 0.77 s, its solve 2.3 s (its cycles x1.5 faster
  on 8 threads than on one: 35 cycles, 2.85 s against 4.26 s). PETSc's FCG around one cycle instead of the
  library's: 36 iterations, 4.6 s for the solve (its product by the whole AIJ matrix on one thread); the scatters of
  the `PCPYTHON` 0.04 s (the adapter of 11-17).
- The adapter's one-time setup per model, not in the table: 10.9 s on the plate's 321k DoFs, 5.8 s on the cube's
  167k, nearly all in `projectOnHHOSpace()` (6 modes; 0.13 s per mode at 43k DoFs even for a constant vector:
  Code_Aster's projection itself; `DEFI_FONCTION`/`DEFI_CONSTANTE` instead of `FORMULE`: x1.6 faster). The DoF order
  takes 0.08 s at 43k with `getNodeAndComponentFromDOF()` for all the DoFs, 11 s with one call per DoF.

On several processes (2026-11-18): the same cases on a distributed mesh (`ParallelMesh`: the plate refined, then
partitioned; the cube by `ParallelMesh.buildCube()`), the machine's 8 cores as processes x threads. The adapter of
11-18: Code_Aster's matrix with the index sets of each process (`PCFHHOS4SetIS()`), OpenBLAS on one thread
(`docs/clients.md`). Times as above, of the slowest process; the library's setup and solve from its log; peak: the
resident memory summed over the processes (`bench/peak_rss.py`). |u| within 2e-7 of MUMPS's on one process (MUMPS's own
on several processes too: the accuracy of a condition number of 3.5e9).

| Case, DoFs | Processes x threads | MUMPS | fhhos4 (iterations) | fhhos4: library setup, solve | Peak: MUMPS, fhhos4 | Adapter per model |
|---|---|---|---|---|---|---|
| cube, 167k | 1 x 8 | 2.89 s | 2.39 s (17) | 0.47 s, 0.70 s | 1.51, 1.58 GB | 5.8 s |
| cube, 167k | 2 x 4 | 3.52 s | 2.49 s (17) | 0.73 s, 0.58 s | 2.10, 2.23 GB | 3.3 s |
| cube, 167k | 4 x 2 | 3.92 s | 2.62 s (16) | 0.75 s, 0.61 s | 3.14, 3.27 GB | 2.4 s |
| plate, 321k | 1 x 8 | 3.93 s | 5.52 s (34) | 0.78 s, 2.24 s | 2.00, 2.54 GB | 11.0 s |
| plate, 321k | 2 x 4 | 4.75 s | 6.02 s (38) | 1.29 s, 2.33 s | 2.56, 3.30 GB | 6.6 s |
| plate, 321k | 4 x 2 | 4.58 s | 5.39 s (37) | 1.16 s, 1.92 s | 3.49, 4.52 GB | 4.1 s |

- On one node, processes instead of threads speed up neither solver: MUMPS 2.89 -> 3.92 s on the cube. fhhos4 stays
  faster than MUMPS on the cube (its time x0.67 to x0.83 of MUMPS's) and slower on the plate (x1.18 to x1.40); its
  iterations barely move (cube 16-17, plate 34 -> 37-38). Each process adds ~0.5 GB (Code_Aster's own). Where several
  processes should pay, sizes beyond one process's memory, is beyond this machine's 13 GB.
- The library's setup is slower on 2 and 4 processes than on one (plate 0.78 -> 1.16-1.29 s, cube 0.47 -> 0.73-0.75 s).
  Broken down and reduced on 2026-12-09 ("Distributed memory (MPI)"): the plate on 2 processes now at one process's
  setup (0.75 s), on 4 at x1.2-1.4 of it; on 2026-12-10 its distributed steps reduced, the setup on 2 and 4 processes
  x0.83-0.94 (0.57-0.69 s in one batch). fhhos4's factorization time (Code_Aster's conversion, the adapter per matrix, the extraction of the
  blocks, the setup): 3.2 s on one process, 3.4-3.6 s on several, on the plate.
- The adapter's one-time setup divides with the processes (`projectOnHHOSpace()` on each process's DoFs): plate 11.0 ->
  4.1 s on 4 processes.
- The index sets instead of the MATNEST and its `PCPYTHON` (one process, 8 threads): the same times within the noise
  (cube 2.34 -> 2.39 s, plate 5.25 -> 5.52 s), less memory (plate 2.80 -> 2.54 GB: the extracted blocks freed after
  the setup).

Against HPDDM (2026-12-26, plugged in): Code_Aster 18.2.1 rebuilt against PETSc 3.26.2 and SLEPc 3.26.1 with HPDDM 2.4.1
(`docs/clients.md`, "Its solvers"; env `aster-hpddm`, build directory `build-aster-hpddm`), the cube on 4 processes x 1
thread (`bench/run.sh cube <refine> <solver> 1 4`, `ENV=aster-hpddm`), `RESI_RELA` 1e-6 for all. HPDDM: Code_Aster's
`PRE_COND="HPDDM"` with its defaults (GenEO, 30 modes per subdomain, FGMRES, MUMPS's Cholesky on each subdomain and
on the coarse problem). Times as above (`STAT_NON_LINE`; its factorization, then its solve); |u| within 2e-9 relative
of MUMPS's everywhere.

| Case, DoFs | fhhos4 (iterations) | HPDDM, 30 modes | HPDDM, 10 modes | HPDDM, 60 modes | MUMPS | Peak: fhhos4, HPDDM 30, MUMPS |
|---|---|---|---|---|---|---|
| cube, 22k | 0.73 s (17): 0.38 + 0.12 | 1.98 s (22): 1.45 + 0.23 | | | 0.63 s: 0.28 + 0.01 | 1.88, 1.98, 1.78 GB |
| cube, 167k | 5.30 s (17): 3.19 + 0.99 | 19.45 s (46): 13.65 + 4.20 | 15.33 s (70): 8.17 + 5.67 | 26.43 s (33): 21.65 + 3.36 | 7.12 s: 5.47 + 0.16 | 3.26, 4.03, 3.10 GB |

- On 4 subdomains, HPDDM is 2.7-3.7 times slower than fhhos4 and slower than MUMPS; its setup (the subdomains'
  factorizations and GenEO's eigenproblems: `EPSSolve` 71% of the setup's flops on the 22k cube) is most of its time,
  and more modes trade setup for iterations (10: fastest). fhhos4's library setup is 0.56 s of its 3.19 s of
  factorization at 167k (the rest: Code_Aster's conversion and the adapter per matrix).
- 18.1.8 (scotch 7.0.11) on the same case: fhhos4 4.39 s (16 iterations). With 18.2.1 (scotch 7.0.18) the partition
  gave 9 faces to a process owning none of their cells, which the library refused until the adapter moved them
  (`docs/clients.md`).

Against HPDDM on the cluster (2026-12-26, PBS job 3237008, `~/code/fhhos4-cluster/results/3237008`): 8 nodes `par`
(be-par103, 143, 150, 151, 152, 155, 157, 161), one process per core (32 per node), one thread, OpenMPI 5.0.11 over ssh
(its `pml ucx` built, UCX listing `rc_mlx5`, `dc_mlx5`: the pml chosen not printed). The tree
`v1.6.0-19-gd8feffd1-aster` (env `aster-env-a959234a`); everything as above, best of 2. `STAT_NON_LINE` (s), then
PETSc's `PCSetUp` / `KSPSolve` (rank 0, maximum over the processes; iterations). fhhos4's adapter tested the symmetry
with PETSc's `MatIsSymmetric()` (`MatCreateSubMats` in the events), which on MPIAIJ fetches on each process all the
rows of the other processes: the column "without" subtracts it (not measured). The adapter tests nothing since: the
command file declares the symmetry (`-pc_fhhos4_symmetric`; at 167k on 4 processes, laptop: 17 iterations, 4.91 s).

| 1.3M DoFs, processes | fhhos4 (its `MatIsSymmetric()`) | fhhos4 without | fhhos4 `PCSetUp` / `KSPSolve` | HPDDM, 30 modes | HPDDM `PCSetUp` / `KSPSolve` |
|---|---|---|---|---|---|
| 8 | 17.98 (3.24) | 14.74 | 2.22 / 4.63 (18) | 97.17 | 59.25 / 34.86 (89) |
| 16 | 12.77 (4.06) | 8.71 | 1.40 / 2.69 (19) | 49.85 | 28.92 / 18.33 (100) |
| 32 | 8.79 (4.11) | 4.68 | 0.87 / 1.39 (18) | 22.61 | 13.44 / 7.52 (89) |
| 64 (2 nodes) | 8.20 (5.27) | 2.93 | 0.74 / 0.77 (20) | 10.22 | 6.74 / 2.51 (56) |
| 128 (4 nodes) | 9.95 (7.64) | 2.31 | 0.95 / 0.41 (18) | 5.70 | 3.54 / 1.52 (60) |
| 256 (8 nodes) | 15.85 (12.40) | 3.45 | 2.06 / 0.61 (17) | 4.05 | 2.32 / 1.47 (57) |

- fhhos4 without the symmetry test against HPDDM, the time ratio (x0.5: twice faster): x0.15 / x0.17 / x0.21 on 8 /
  16 / 32 processes (one node), x0.29 / x0.41 / x0.85 on 64 / 128 / 256; the solve alone x0.13 / x0.15 / x0.18 / x0.31
  / x0.27 / x0.41. At 256, 5100 DoFs per process: both at the end of their strong scaling, fhhos4's `PCSetUp` 2.06 s of
  which 1.23 s in `MatCreateSubMat` (the preconditioner's extraction of the 3 blocks).
- With `MatIsSymmetric()`, fhhos4 was slower than HPDDM on 128 and 256 processes: the test took 3.2 s on 8 processes,
  12.4 s on 256 (100% of the bytes sent in the run).
- Weak scaling (~40k DoFs per process): HPDDM 10.57 s (46 iterations) on 4 processes at 167k, 22.61 s (89) on 32 at
  1.3M, 39.21 s (209) on 256 at 10.3M; fhhos4 2.71 s (17, without the test), 4.68 s (18), then crashed (below).
- 10.3M DoFs: HPDDM 91.35 s on 128 (32.51 / 56.14, 292 iterations), 39.21 s on 256 (16.14 / 21.18, 209); on 64 stopped
  by Code_Aster's CPU limit (1200 s per process, most of it before `STAT_NON_LINE`). fhhos4 crashed on 64, 128, 256
  in `MatIsSymmetric()` (`MatCreateSubMatrices`: `MPI_ERR_BUFFER`, then SEGV), the job's memory at its limit (2 TB).
- HPDDM's modes (1.3M on 32): 10: 34.41 s (355 iterations), 30: 22.61 s (89), 60: 32.09 s (49). 10.3M on 256 with 10
  modes: not converged in 10000 iterations (17.5 min); 60 modes cut by the walltime. MUMPS: 2.96 s at 167k on 4, 17.90
  s at 1.3M on 32 (its factorization 16.65 s).
- Code_Aster outside `STAT_NON_LINE` (the cube built and read distributed, `ParallelMesh.buildCube()`), both solvers:
  1.3M 10-13 s on one node, ~140 s on 64 processes (2 nodes), 55-90 s on 128, 20-25 s on 256; 10.3M 160-230 s on
  256, 310-380 s on 128, more than 1000 s on 64. OpenMPI's session directory was on GPFS (PRTE's warning: `/scratch`).
- The job: 3 h 01 of 3 h (killed by the walltime in the last run), the steps: `aster_build` 113 s, `aster_probe` 226 s,
  `aster_node` 808 s, `aster_nodes` cut after 2 h 40 (the 10.3M runs 4-8 min on 128-256 processes, 17-23 min on 64,
  of which fhhos4's two crashes 35 min).

Cook's membrane against HPDDM (2026-12-27, plugged in): Code_Aster's test `ssnp178i` (`bench.comm`, `CASE=cook`):
1058 tetrahedra, HHO k = l = 2, 77,190 DoFs; E = 70, ν = 0.4999 (`NU` varied below), von Mises plasticity with linear
hardening (tangent modulus 0.13474), clamped on `Encast`, `DZ = 0` on all the cells and faces (plane strain), a shear
load, 4 load steps of Newton's method (20-21 linear solves). 4 processes x 1 thread, `RESI_RELA` 1e-6, at most 3000
iterations per solve (`-ksp_max_it`). Iterations of the first solve (elastic) and of the last ones (plastic);
`STAT_NON_LINE`. MUMPS at ν = 0.4999: 15.7 s.

| ν | fhhos4: iterations, first -> last | fhhos4 `STAT_NON_LINE` | HPDDM (30 modes): iterations |
|---|---|---|---|
| 0.3 | 49 -> 300-335 | 97.5 s | 39-60 in the elastic steps, then not converged (3000) in the plastic ones; the steps cut by Code_Aster, cut at 600 s |
| 0.49 | 62 -> 430-480 | 115.7 s | 108 first, then not converged |
| 0.499 | 102 -> 660-760 | 178.4 s | not converged from the first solve |
| 0.4999 (the test's) | 283 -> 1840-2190 | 428.8 s (\|u\| within 3e-9 of MUMPS's) | not converged from the first solve (10000 iterations); 60 modes and a GMRES restart of 300: the same; 120 modes: a floating point exception in its setup |

- The identity rows of the fixed components cost nothing: on the first matrix at ν = 0.4999 (a dump, a random
  right-hand side), 3 components with the identity rows of DZ and 4 modes (the translations, the rotation about z): 372
  iterations; the system without the z component (2 components) and its 3 in-plane modes: 372; 3 components with all 6
  rigid body modes (the adapter's): 284.
- fhhos4 converges where HPDDM does not, but its iterations grow with ν (x5.8 on the first solve from 0.3 to 0.4999)
  and with the plasticity (x6-x8 from the first solve to the last: the plastic zones, nearly incompressible and with a
  tangent modulus 500 times smaller): the rigid body modes miss the near null space of a nearly incompressible
  material. MUMPS (15.7 s, measured at ν = 0.4999 only) is 6-27 times faster at this size.

The plate against HPDDM (2026-12-28, plugged in): `ssnv303e`'s plate refined twice (`bench.comm`, `CASE=beam`, 320,544
DoFs, refined then partitioned), 4 processes x 1 thread, `RESI_RELA` 1e-6. `STAT_NON_LINE` (its factorization +
solve), iterations, the peak summed over the processes: MUMPS 7.17 s (5.16 + 0.12), 3.5 GB; fhhos4 9.87 s (4.73 +
3.34), 37 iterations, 5.5 GB; HPDDM (30 modes) 24.49 s (18.06 + 4.45), 30 iterations, 4.2 GB. |u| of both within 8e-7
of MUMPS's. fhhos4's time x0.40 of HPDDM's (its setup: x0.26; its solve: x0.75), x1.38 of MUMPS's at this size.

`sslp116e` against HPDDM (2026-12-28, plugged in): Code_Aster's HHO test solved with HPDDM (`bench.comm`,
`CASE=sslp116`): the plate 10 x 10 x 0.25 (2500 HEXA8, one layer) bent by a temperature gradient (the thermal solve,
HPDDM as in the test, not timed), k = l = 1, 120,900 DoFs, one component fixed on each of its four sides (symmetry
planes, 200 faces partially fixed); 4 processes x 1 thread, `RESI_RELA` the test's 1e-9; all pass the test's check
(DZ within 1e-9 of its value). `STAT_NON_LINE` (factorization + solve), iterations: MUMPS 2.09 s (0.94 + 0.03);
fhhos4 3.16 s (1.28 + 0.77), 24 iterations; HPDDM 6.89 s (4.33 + 1.28), 45 iterations. fhhos4's time x0.46 of
HPDDM's, x1.51 of MUMPS's at this size. Two fixes first: the library saw the 50 faces with DX fixed (their first
column, the components interleaved) as having no cell (`CoarseningPass`: the cells of a face from all its columns
now); and the fixed DoFs off by 2e-11 (the coarse corrections) cost a Newton iteration (3.16 s against 6.12 s, 24
+ 26 iterations), until the adapter set them after the solve (`docs/clients.md`, Code_Aster). At `RESI_RELA` 1e-6,
fhhos4 and HPDDM both take two Newton iterations (5.33 s, 15 + 18; 11.87 s, 30 + 31): the linear residual is at
Newton's 1e-6. The adapter's work in each factorization (the fixed rows, the index sets, the blocks extracted): about
1 s of fhhos4's 1.28 s.

The clamped faces in the blocks (2026-12-29, plugged in): the library leaves the faces of no cell out of its coarse
levels (`docs/uamg.md`), the adapter no longer filters them out of the index sets. 4 processes x 1 thread,
`STAT_NON_LINE`, iterations, against the filtering (above): the cube at 167k 4.47 s, 16 (4.91 s, 17); the plate at
321k 10.11 s, 37 (9.87 s, 37); `sslp116e` (no clamped face) 3.38 s, 24 (3.16 s, 24), one Newton iteration, the test
passed. |u| as before (MUMPS's within 5e-10 on the cube, 7e-7 on the plate). On the cube's dump (`solve_dump.py`,
`RESI_RELA` 1e-9, the right-hand side zero on the fixed rows, without the adapter's post-solve), the clamped faces'
values stay exactly 0 (23 iterations): the coarse corrections don't reach them.

Against HPDDM on the cluster, 10.3M (2026-12-29, PBS job 3239055, `~/code/fhhos4-cluster/results/3239055`): 8 nodes
`par` (be-par054, 055, 113, 132, 133, 134, 135, 143), one process per core, one thread, OpenMPI 5 over UCX (`pml ucx`
selected, printed by the probe; its session directory in `/dev/shm`). The tree `v1.6.0-19-gd8feffd1-facecells-aster`
(the faces' cells from all their columns, the adapter's exact fixed DoFs, the symmetry declared:
`-pc_fhhos4_symmetric`), `RESI_RELA` 1e-6 (`sslp116e`: 1e-9, the test's), HPDDM with Code_Aster's defaults (30
modes); fhhos4 and HPDDM interleaved, best of 2. `STAT_NON_LINE` (s), Code_Aster's factorization / solve times
(rank 0), iterations; the time ratio fhhos4 / HPDDM (x0.5: fhhos4 twice faster).

| Case, processes | fhhos4 | HPDDM | Ratio |
|---|---|---|---|
| cube 10.3M, 256 | 8.95 (4.86 / 2.87, 20) | 38.97 (16.37 / 21.30, 209) | x0.23 |
| cube 10.3M, 128 | 11.41 (6.35 / 3.30, 19) | 91.65 (33.21 / 56.52, 292) | x0.12 |
| cube 1.3M, 256 | 2.85 (1.90 / 0.63, 17) | 3.96 (2.04 / 1.47, 57) | x0.72 |
| cube 1.3M, 128 | 1.86 (1.01 / 0.43, 18) | 5.70 (3.66 / 1.52, 60) | x0.33 |
| cube 1.3M, 64 | 2.67 (1.32 / 0.76, 20) | 10.22 (7.03 / 2.50, 56) | x0.26 |
| `sslp116e` refined twice, 6.6M, 256 | 4.45 (2.05 / 1.05, 23) | 11.64 (6.80 / 3.56, 78) | x0.38 |
| `sslp116e` refined twice, 6.6M, 128 | 7.07 (3.31 / 1.99, 24) | 21.73 (13.02 / 6.92, 82) | x0.33 |
| plate (`ssnv303e`) refined 3 times, 2.5M, 256 | 2.62 (1.37 / 0.83, 41) | not converged (10000 iterations) | |
| plate, 128 / 64 / 32 | 3.30 (40) / 5.38 (37) / 10.08 (39) | not converged at each (Code_Aster's `PETSC_5`) | |

- 10.3M: fhhos4 converges in 19-20 iterations (17-20 from 167k), HPDDM's grow (37 at 167k on 256, 57-60 at 1.3M,
  209-292 at 10.3M); HPDDM's times as in job 3237008 (91.35, 39.21 s). With 60 modes on 256: 44.57 s (31.76 / 11.54,
  73 iterations), slower than 30. Weak scaling (~40k DoFs per process, 4 / 32 / 256 processes): fhhos4 2.67 / 4.62 /
  8.95 s, HPDDM 10.57 / 22.61 / 38.97 s (job 3237008 for the first two).
- 1.3M: as estimated in job 3237008 without the symmetry test (2.93 / 2.31 / 3.45 s on 64 / 128 / 256), measured
  2.67 / 1.86 / 2.85. At 256 (5100 DoFs per process) both stop scaling. At 167k on 256 (650 DoFs per process, the probe,
  once): fhhos4 1.96 s (15 iterations), HPDDM 1.69 s (37): x1.16, the only case where HPDDM is faster.
- The plate: HPDDM converged on it at 321k on 4 processes (30 iterations, above), but not at 2.5M on 32-256 processes;
  each of its runs took 257-1451 s (1 h 44 of the job). fhhos4: 37-41 iterations, x0.26 of its time from 32 to 256.
- Code_Aster's peak virtual memory per process (`VmPeak`, the maximum over the processes), 10.3M: fhhos4 3.0-3.1 GB,
  HPDDM 12.8 GB on 256, 23.7 GB on 128 (60 modes: 23.8 GB on 256).
- `sslp116e`: one Newton iteration for both; |u| differs by 1.7e-4 between 128 and 256 processes, the same for both
  solvers (Code_Aster's problem depends on the partition).
- Code_Aster outside `STAT_NON_LINE`, its mesh (read or built, refined, partitioned): 10.3M 150-190 s on 256, 300-420 s on
  128; 1.3M 5-6 s on 256, 47-63 s on 128, 118-127 s on 64; the plate 16-17 s on 32, 211-252 s on 64, 81-82 s on 128,
  42-43 s on 256 (not monotonic in the processes: Code_Aster's).
- One node, fhhos4 alone (no symmetry test since): 167k on 4 processes 2.67 s (17 iterations); 1.3M on 8 / 16 / 32:
  14.59 / 8.61 / 4.62 s (18-19); job 3237008 with its test: 17.98 / 12.77 / 8.79 s.
- The job: 3 h 31 of 3 h 30, exit 0 (the last step ended 1 min past the walltime), 389 GB of memory at its peak; steps
  `aster_build` 86 s, `aster_probe` 65 s, `aster_nodes` 3 h 26 (of which HPDDM's plate 1 h 44), `aster_node` 181 s.

Against HPDDM on the cluster, scaling (2026-12-31, PBS job 3240744, `~/code/fhhos4-cluster/results/3240742-3240743-3240744`,
its `aster_solves.txt` by `~/code/fhhos4-cluster/aster_solves.py`): the 8 nodes of the round's job 3 (6 `par`, 2 `seq`:
one processor type; "Distributed memory (MPI)", 2026-12-31), 128 processes per node, one thread, OpenMPI 5 over UCX.
The tree `v1.6.0-28-g140f0042-diag`; the cube, `RESI_RELA` 1e-6, k = 1 (`LINEAIRE`) or 2 (`QUADRATIQUE`); fhhos4,
HPDDM (Code_Aster's defaults, 30 modes), fhhos4, HPDDM in one run on the same mesh, the best of each solver's two.
`STAT_NON_LINE` (s), Code_Aster's factorization / solve times (rank 0), iterations; the time ratio fhhos4 / HPDDM
(x0.5: fhhos4 twice faster).

| Case, processes | fhhos4 | HPDDM | Ratio |
|---|---|---|---|
| cube 167k, 2 | 4.46 (2.53 / 0.92, 17) | 18.58 (14.21 / 3.36, 32) | x0.24 |
| cube 167k, 4 | 2.68 (1.47 / 0.61, 17) | 10.52 (7.67 / 2.24, 46) | x0.25 |
| cube 1.3M, 16 | 8.60 (4.37 / 2.70, 19) | 49.95 (30.00 / 18.42, 100) | x0.17 |
| cube 1.3M, 32 | 4.61 (2.33 / 1.40, 18) | 22.51 (14.10 / 7.53, 89) | x0.20 |
| cube 1.3M, 64 | 2.63 (1.27 / 0.77, 20) | 10.45 (7.25 / 2.61, 56) | x0.25 |
| cube 1.3M, 128 | 1.80 (0.83 / 0.43, 18) | 5.76 (3.63 / 1.68, 60) | x0.31 |
| cube 1.3M, 256 | 2.65 (1.60 / 0.70, 17) | 4.32 (2.25 / 1.69, 57) | x0.61 |
| cube 1.3M, 1024 (the probe, once) | 5.38 (4.08 / 0.85, 16) | 14.49 (1.52 / 12.44, 43) | x0.37 |
| cube 10.3M, 128 | 11.80 (6.36 / 3.53, 19) | 92.85 (33.61 / 57.32, 292) | x0.13 |
| cube 10.3M, 256 | 10.01 (5.42 / 3.35, 20) | 39.71 (16.73 / 21.75, 209) | x0.25 |
| cube 10.3M, 512 | 8.07 (4.82 / 2.26, 18) | 20.28 (9.07 / 10.38, 117) | x0.40 |
| cube 10.3M, 1024 | 7.86 (5.48 / 1.78, 18) | 18.71 (4.59 / 13.42, 79) | x0.42 |
| k = 2, cube 358k, 4 | 9.51 (6.07 / 1.39, 14) | 43.13 (29.47 / 11.62, 68) | x0.22 |
| k = 2, cube 2.8M, 32 | 15.92 (9.80 / 3.05, 14) | 181.40 (386) | x0.09 |
| k = 2, cube 22.2M, 256 | 24.29 (15.28 / 5.10, 18) | cut by the run's time limit | |
| cube 82M, 1024 | killed in its setup (below) | not reached | |

- fhhos4's iterations 16-20 from 167k to 10.3M, 14-18 at k = 2; HPDDM's 32-292, 68-386 at k = 2.
- 10.3M from 128 to 1024: fhhos4 flat from 512 (its factorization 4.8-5.5 s, of which fhhos4's own setup 1.8-2.4 s at
  1024; the rest Code_Aster's conversion and the adapter), HPDDM still gaining (20.28 -> 18.71 s). Against job 3239055
  (the tree d8feffd1): fhhos4 11.41 -> 11.80 s on 128, 8.95 -> 10.01 on 256 (its factorization 4.86 -> 5.42).
- Weak scaling, ~40k DoFs per process (4 / 32 / 256): fhhos4 2.68 / 4.61 / 10.01 s, HPDDM 10.52 / 22.51 / 39.71; ~80k
  (2 / 16 / 128): fhhos4 4.46 / 8.60 / 11.80, HPDDM 18.58 / 49.95 / 92.85.
- fhhos4's second solve on the same processes is faster at 1024 (10.3M 10.57 -> 7.86 s; fhhos4's setup 2.42 -> 1.77 s),
  barely at 128 (12.02 -> 11.80): the connections opened by the first ("Distributed memory (MPI)", 2026-12-31).
- 82M on 1024: Code_Aster's mesh 72 min, then a process killed (exit 137) in fhhos4's setup (the blocks inferred, the
  levels not printed), the job at its memory limit (`resources_used.mem` 4.0 TB = 8 x 512 GB, `round.sh`'s `MEM`): 4 GB
  per process is too little for Code_Aster and fhhos4 at 80k DoFs per process. 22.2M at k = 2 on 256: mesh 37 min,
  fhhos4 24.29 s, HPDDM still running at the run's limit (2400 s of CPU + 300).
- Code_Aster's mesh (read or built, refined, partitioned): 10.3M 98 s on 128, 2078 s on 256 (2241 s at k = 2), 140 s on
  512, 107 s on 1024; 1.3M 7-14 s on 16-128, 145 s on 256 (150-190 s for 10.3M on 256 on 2026-12-29).

### PETSc

The default of the preconditioner (2026-12-05): one K-cycle per application (`-pc_fhhos4_krylov none`), against one
iteration of the library's FCG preconditioned by the cycle (`-pc_fhhos4_krylov fcg -pc_fhhos4_max_it 1`), inside
PETSc's FCG (`KSP_NORM_UNPRECONDITIONED`, 1e-8). `examples/petsc_preconditioner.cpp` (2D, 512 x 512 squares, k = l),
build `build-python-petsc`, 2 processes x 1 thread, on mains power, best of 3. With the cells eliminated exactly, the
FCG iteration from zero only scales the cycle's face correction by its optimal step, which PETSc's FCG computes anyway:
the same iterations (the residuals differ from the third digit), plus a product by the condensed matrix and its
reductions per application.

| k | Iterations (both) | `KSPSolve`: one cycle, FCG(1) | `PCApply`: one cycle, FCG(1) |
|---|---|---|---|
| 1 | 13 | 2.12 s, 2.25 s (x0.94) | 1.63 s, 1.77 s (x0.92) |
| 2 | 15 | 3.81 s, 4.09 s (x0.93) | 2.70 s, 3.02 s (x0.90) |

Ratios: the time of one cycle over that of FCG(1) (below 1: one cycle faster). One cycle stays the default. The
options `-pc_fhhos4_krylov` and `-pc_fhhos4_rtol` removed since, `-pc_fhhos4_max_it` renamed `-pc_fhhos4_cycles`:
the Krylov method is PETSc's.

### QuickPEM++

Through `--solver fhhos4` in its diffusion schemes (2026-12-18; `docs/clients.md`; the integration and the benchmark
scripts outside the repository): the library at 9183c250 with the near-null-space tolerance 1e-6, its defaults (FCG +
K-cycle, 1e-8), against QuickPEM's solvers on its condensed system (the same unknowns), HArDCore3D's meshes, k = l,
8 threads (PaStiX's too), on mains power, each run under 5 GB. Ratios: fhhos4's time over that of PaStiX 6.4's
Cholesky, the fastest direct solver in nearly every case (below 1: fhhos4 faster). Setup + solve (QuickPEM's timer,
10 ms resolution; fhhos4's includes the client's interpolation of the constant, 13-28% of it, measured), on the
largest mesh of each case, best of 2 runs:

| scheme, cells | unknowns | fhhos4's iterations | setup + solve | solve alone |
|---|---|---|---|---|
| `hho-laplace`, hexahedra (48^3 k=0, 32^3 k=1, 16^3 k=2-3) | 77k-336k | 14 / 9 / 13 / 10 | x0.12-0.23 | x0.68-0.98 at k=0-1, x2.4-2.5 at k=2-3 |
| prisms (gdual 40/30/20/15) | 173k-356k | 23-30 | x0.14-0.22 | x1.6-5.4 |
| Voronoi (voro-16/16/12/8) | 36k-108k | 12-14 | x0.11-0.17 | x1.1-3.7 |
| distorted hexahedra (Random-Hexahedra) | 28k-286k | 27-40 | x0.28-0.54 | x2.0-7.5 |
| tetrahedra (Tetgen-Cube-0 cube.6) | 6k-61k | 28-38 | x0.28-0.48 (6k: 1.0) | x3.4-7.4 |
| tetrahedra (Voro-Tets-1 voro.6, voro.4 at k=3) | 25k-151k | 72-175 | x0.38-0.59 | x7.7-34 |
| hexahedra and Voronoi, 1 thread | 77k-301k | 9-15 | x0.09-0.25 | x1.4-3.0 |
| `hho-diffusion` (constant anisotropic tensor), hexahedra, Voronoi | 30k-301k | 18-36 | x0.16-0.40 | x2.0-7.4 |
| `hho-diffusion`, prisms (gdual 20) | 37k-221k | 48-67 | x0.29-0.43 | x3.3-9.3 |
| `hho-variable-diffusion` | 28k-289k | 9-28 | x0.11-0.29 | x0.88-4.2 |

The iterations grow with refinement on Voro-Tets-1 only: k=0 45, 82, 118 (voro.2, .4, .6), k=1 73, 77, 118, k=2 94,
86, 175. On the linear solution (`-s 1`: the right-hand side from the boundary conditions alone), the iterations of
the 24 meshes of `hho-laplace` stay within -6 and +3. Within 5 GB, only fhhos4 solves 6 cases, e.g. prisms gdual 35 at
k=1 (575k unknowns, 24 iterations, 2.45 s) or voro-16 at k=2 (217k, 14 iterations, 1.83 s). The other solvers: SuperLU
and Eigen's SparseLU take 1-3 minutes at 50k-120k unknowns; UMFPACK (Eigen's 32-bit interface) fails from 68k-300k;
Eigen's BiCGSTAB with ILUT (Eigen's defaults, stopped at 1e-8) x0.003-0.17, its ILUT setup being nearly a complete
sequential LU (136 s at 301k unknowns).

The integration through QuickPEM's uncondensed assembly (2026-12-18, the same day: its monolithic matrix,
`ExtractBlocksSym()`, `SplitVector()`/`JoinVector()`) against the blocks assembled beside its condensed assembly (the
runs above), both with QuickPEM's parallel assembly by reference (patch 7), `hho-laplace`, 8 threads, 1 run each: the
same iterations and errors, the library's setup and solve unchanged. Ratios: the uncondensed assembly's time (or
memory) over the blocks' (above 1: slower, or more memory):

| mesh, k | assembly | setup + solve (QuickPEM's timer: with the extraction) | max resident memory |
|---|---|---|---|
| hexahedra 32^3, k=1 | 6.0 s, 7.2 s (x1.20) | 0.68 s, 0.87 s (x1.28) | 1621 MB, 1896 MB (x1.17) |
| hexahedra 16^3, k=3 | 5.6 s, 7.3 s (x1.30) | 0.69 s, 1.02 s (x1.48) | 1863 MB, 2429 MB (x1.30) |

The final integration (2026-12-19: fhhos4 a `LinearSolver` solver on QuickPEM's uncondensed assembly; the library at
ee6b07b0) against PaStiX 6.4's Cholesky and MKL 2026.2's Pardiso (`PardisoLU`, the only Pardiso of QuickPEM: Eigen's
LU wrapper), 8 threads (Pardiso's set by `MKL_NUM_THREADS`, a benchmark patch: QuickPEM gives it all the logical
cores), the solvers interleaved case by case, best of 2, on mains power. Pardiso needs a build with MKL, in another env
(conda-forge's `mkl` replaces the OpenMP runtime with LLVM's), where PaStiX was rerun: its BLAS calls then go to MKL,
run on one thread like OpenBLAS (with MKL's default threads inside PaStiX's: 15 s instead of 0.3 s on voro-8, k=1).
Ratios: fhhos4's time over PaStiX's (main env), then over Pardiso's (below 1: fhhos4 faster); assembly: QuickPEM's
uncondensed over its condensed one; Pardiso's setup + solve over PaStiX's in the same build; the peak memory of
fhhos4's process over PaStiX's:

| case | unknowns | fhhos4's iterations | setup + solve | assembly + setup + solve | assembly | Pardiso / PaStiX | memory |
|---|---|---|---|---|---|---|---|
| hexahedra 48^3, k=0 | 336k | 14 | x0.13, x0.13 | x0.53, x0.50 | x0.85 | x1.27 | x0.82 |
| hexahedra 32^3, k=1 | 301k | 9 | x0.14, x0.09 | x0.65, x0.53 | x1.07 | x1.49 | x0.93 |
| hexahedra 16^3, k=3 | 128k | 10 | x0.24, x0.17 | x0.82, x0.73 | x1.21 | x1.17 | x1.43 |
| prisms gdual 30, k=1 | 356k | 24 | x0.17, Pardiso OOM | x0.57 | x1.10 | OOM | x0.79 |
| prisms gdual 20, k=2 | 221k | 28 | x0.24, x0.11 | x0.70, x0.46 | x1.16 | x1.81 | x1.08 |
| Voronoi voro-16, k=1 | 108k | 12 | x0.13, x0.06 | x0.50, x0.32 | x1.01 | x1.60 | x0.71 |
| Voronoi voro-8, k=3 | 50k | 13 | x0.22, x0.13 | x0.67, x0.52 | x1.09 | x1.40 | x0.99 |
| distorted hexahedra gcube.4, k=0 | 286k | 39 | x0.30, x0.35 | x0.83, x0.86 | x1.08 | x1.09 | x0.97 |
| distorted hexahedra gcube.3, k=2 | 210k | 40 | x0.49, x0.36 | x0.90, x0.81 | x1.09 | x1.18 | x1.28 |
| tetrahedra cube.6, k=2 | 37k | 38 | x0.50, x0.57 | x0.89, x0.92 | x1.03 | x0.93 | x1.36 |
| tetrahedra Voro-Tets-1 voro.6, k=1 | 76k | 118 | x0.57, x0.31 | x0.78, x0.53 | x1.09 | x1.44 | x0.69 |
| `hho-diffusion`, hexahedra 32^3, k=1 | 301k | 25 | x0.23, x0.14 | x0.66, x0.50 | x1.04 | x1.51 | x0.94 |
| `hho-variable-diffusion`, voro-16, k=1 | 105k | 16 | x0.13, x0.07 | x0.57, x0.36 | x1.11 | x1.59 | x0.72 |

The errors of all the runs of a case agree to 3.4e-6 (relative). fhhos4's setup + solve is x1.04-1.32 that of the
blocks' integration (12-18, the 7 cases of both). Pardiso's process takes 1.2-1.8 times PaStiX's memory (an LU against
a Cholesky) and exceeds 5 GB on prisms gdual 30, k=1. PaStiX in the MKL build: x0.78-1.28 its time in the main env
(MKL's BLAS against OpenBLAS).

The split of the matrix (2026-12-22, the same builds): QuickPEM numbers the unknowns of the faces first, then those of
the cells (each face's and cell's together, in the order of its basis), so `LinearSolver` can split its matrix by the
number of cell unknowns: Eigen's blocks copied (`topLeftCorner()`, `topRightCorner()`, `bottomRightCorner()`; the upper
triangular parts of $A_{FF}$ and $A_{TT}$; sequential) and the vectors by `head()`/`tail()`, instead of the lists of
the unknowns of each cell and face, `ExtractBlocksSym()` (parallel) and `SplitVector()`/`JoinVector()`. The 13 cases
above, 8 threads, the two interleaved case by case, best of 2. The extraction: QuickPEM's setup timer minus the
library's (the blocks and the split of the near null space). Ratios: Eigen's blocks over the lists (below 1: Eigen's
faster):

| case | extraction, lists | Eigen's blocks |
|---|---|---|
| hexahedra 48^3, k=0 | 0.041 s | x0.48 |
| hexahedra 32^3, k=1 | 0.136 s | x0.72 |
| hexahedra 16^3, k=3 | 0.238 s | x0.80 |
| prisms gdual 30, k=1 | 0.195 s | x0.67 |
| prisms gdual 20, k=2 | 0.292 s | x0.85 |
| Voronoi voro-16, k=1 | 0.107 s | x0.70 |
| Voronoi voro-8, k=3 | 0.161 s | x0.78 |
| distorted hexahedra gcube.4, k=0 | 0.038 s | x0.53 |
| distorted hexahedra gcube.3, k=2 | 0.217 s | x1.01 |
| tetrahedra cube.6, k=2 | 0.015 s | x0.94 |
| tetrahedra Voro-Tets-1 voro.6, k=1 | 0.065 s | x0.40 |
| `hho-diffusion`, hexahedra 32^3, k=1 | 0.146 s | x0.71 |
| `hho-variable-diffusion`, voro-16, k=1 | 0.110 s | x0.68 |

The same iterations and errors, the same peak memory (within 5 MB); the split and join of the vectors in `solve()`
take 1-9 ms in both. The parallel `ExtractBlocksSym()` is slower than Eigen's sequential copy of contiguous blocks.

The blocks assembled by a system class for fhhos4 (2026-12-23; the maintainer's design: `globalSystemFhhos4Class`, since renamed `globalSystemAsBlocksClass`,
derived from QuickPEM's `globalSystemClass`, assembles $A_{TT}$ and $A_{FF}$ by their upper triangular part and
$A_{FT}$ from the local systems of the cells, with the boundary conditions; no monolithic matrix, no split) against the
split by the number of cell unknowns above. `hho-laplace`, 8 threads; the class built on QuickPEM's HEAD with patches
3, 4, 7 only, the split from the benchmark tree (patches 2-10). The same iterations and errors in 5 cases (voro-8 k=3,
cube.6 k=2, voro.6 k=1, hexahedra 32^3 k=1 and 16^3 k=3); PaStiX through the unchanged path, the same errors. Ratios:
the class over the split (below 1: faster, or less memory):

| case | peak memory | assembly | setup + solve |
|---|---|---|---|
| Voronoi voro-8, k=3 | 1585 MB, x0.57 | | |
| tetrahedra cube.6, k=2 | 356 MB, x0.63 | | |
| tetrahedra Voro-Tets-1 voro.6, k=1 | 786 MB, x0.66 | 2.75 s, x0.85 | 1.80 s, x1.01 |
| hexahedra 32^3, k=1 | 1896 MB, x0.69 | | |
| hexahedra 16^3, k=3 | 2428 MB, x0.57 | | |

The times: voro.6 only, the two executables interleaved, 2 runs each (the other cases' single runs were compared with
the previous day's, a faster machine state: not comparable). The library's setup and solve are unchanged (the same
blocks).

Where the time and the memory of that path go (2026-12-24, the class, timers and `/proc/self/status` added to a copy,
8 threads for fhhos4, QuickPEM's assembly on its 16 threads): the assembly's wall time, its slowest thread (each:
the local systems of its cells, QuickPEM's own computations; then their permutation and triplets), the rest after the
threads (QuickPEM's sequential merge of the threads' triplet lists and `setFromTriplets()`), the peak memory during the
assembly and the resident memory after it (the triplets freed), and the interpolation of 1 (the near null space) at
QuickPEM's default quadrature degree ($2k+2$) and at degree $k$ (exact for a constant: the same iterations):

| case | assembly | slowest thread (local systems, permutation + triplets) | merge + `setFromTriplets()` | triplets | peak in, after the assembly | interpolation of 1: $2k+2$, $k$ |
|---|---|---|---|---|---|---|
| hexahedra 16^3, k=3 | 4.53 s | 3.14 s (2.81 s, 0.13 s) | 1.39 s | 13.1 M | 1310 MB, 1073 MB | 0.178 s, 0.033 s |
| prisms gdual 20, k=2 | 6.74 s | 5.09 s (4.74 s, 0.15 s) | 1.65 s | 14.9 M | 1520 MB, 542 MB | 0.320 s, 0.047 s |
| Voronoi voro-8, k=3 | 2.82 s | 2.06 s (1.67 s, 0.16 s) | 0.76 s | 8.9 M | 835 MB, 710 MB | 0.187 s, 0.018 s |

The triplets cost about 65 bytes each at their peak (lists, then their copy into one vector), about 5 times the blocks
they build (142, 162 and 98 MB): the peak of the whole run on gdual (1520 MB); on the others, the peak comes at
fhhos4's setup (1405, 920 MB), the memory freed after the assembly not being given back to the system.

The near null space computed when the solver asks for it (2026-12-24: `nearNullSpace()`, called by `compute()`)
instead of in the assembly: the same iterations, errors and peak memory in the 5 cases above; the interpolation of 1
moves from QuickPEM's assembly timer to the solve's.

HHO Stokes (`hho-stokes`, 2026-12-24), by a prototype outside the repository: FGMRES(100) to 1e-8 (the relative
residual of the whole system) on QuickPEM's uncondensed system (`-c 0`: the velocity of the cells and faces, the
pressure in $P^k$ of the cells, a Lagrange multiplier for its mean; the matrix $\begin{bmatrix}A & B^T\\ -B & 0\end{bmatrix}$),
right preconditioned by the block lower triangular $\begin{bmatrix}\hat A & 0\\ -B & \hat S\end{bmatrix}$: $\hat A$ one
cycle of the library (`Krylov::None`, `MaxIterations = 1`, its other defaults: the K-cycle) on the velocity block, set up
by `SetupSym()` with `VectorComponents = 3` (the unknowns of each face and cell renumbered to the library's interleaved
order while the blocks are extracted) and the three constants as near null space; $\hat S$ the identity (the pressure
bases are L2-orthonormal: the pressure mass matrix), with the row and column of the multiplier. Against Eigen's LU (the
scheme's default) and PaStiX 6.4's LU, both on QuickPEM's default system (`-c 2`: the cell velocities and the pressure
of degree >= 1 condensed); the library at 1ae2a7ee, HArDCore3D's meshes, 8 threads, one run each, under 5 GB. The errors
are those of the direct solvers to the 6 printed digits in every case. Ratios: the prototype's time over the solver's
(below 1: the prototype faster), for the solve (QuickPEM's timer; the prototype's includes the extraction of the blocks,
the near null space and the setup), then for the assembly + the solve (the uncondensed assembly costs 1.0-1.5 times the
condensed one). "The velocity exact": the velocity block solved by the library's FCG to 1e-10 at each iteration,
which leaves only the error of $\hat S$:

| mesh, k | cells | unknowns: uncondensed, condensed | iterations: one cycle, the velocity exact | prototype: solve, memory | Eigen's LU (ratios: solve; assembly + solve) | PaStiX's LU (same ratios) |
|---|---|---|---|---|---|---|
| hexahedra 4^3, 1 | 64 | 3041, 2081 | 22 | 0.05 s, 64 MB | 0.09 s, 93 MB (x0.56; x0.77) | 0.06 s, 47 MB (x0.83; x0.91) |
| hexahedra 8^3, 1 | 512 | 23169, 15489 | 25, 22 | 0.32 s, 355 MB | 6.26 s, 739 MB (x0.05; x0.10) | 47.93 s, 291 MB (x0.01; x0.01) |
| hexahedra 16^3, 1 | 4096 | 180737, 119297 | 27 | 2.92 s, 2056 MB | over 5 GB | 172.12 s, 2726 MB (x0.02; x0.04) |
| Voronoi voro-4, 1 | 125 | 8976, 7101 | 42 | 0.30 s, 257 MB | 2.37 s, 636 MB (x0.13; x0.21) | 0.32 s, 244 MB (x0.94; x0.93) |
| Voronoi voro-8, 1 | 729 | 56800, 45865 | 32, 23 | 1.95 s, 1312 MB | over 5 GB | 5.60 s, 2202 MB (x0.35; x0.53) |
| Voronoi voro-12, 1 | 2197 | 177353, 144398 | 32 | 7.24 s, 4263 MB | over 5 GB | over 5 GB |
| tetrahedra cube.2, 1 | 216 | 7705, 4465 | 80, 37 | 0.16 s, 105 MB | 0.17 s, 145 MB (x0.94; x1.04) | 0.10 s, 71 MB (x1.60; x1.26) |
| tetrahedra cube.3, 1 | 408 | 14440, 8320 | 90, 39 | 0.35 s, 182 MB | 0.53 s, 270 MB (x0.66; x0.83) | 0.13 s, 123 MB (x2.69; x2.12) |
| tetrahedra cube.4, 1 | 816 | 28762, 16522 | 107, 42 | 0.85 s, 337 MB | 2.25 s, 544 MB (x0.38; x0.50) | 0.25 s, 233 MB (x3.40; x2.51) |
| tetrahedra cube.5, 1 | 1504 | 52613, 30053 | 111, 42 | 1.53 s, 615 MB | 7.77 s, 1012 MB (x0.20; x0.27) | 0.52 s, 428 MB (x2.94; x1.89) |
| hexahedra 4^3, 2 | 64 | 6593, 4097 | 41 | 0.19 s, 202 MB | 0.47 s, 333 MB (x0.40; x0.62) | 0.12 s, 146 MB (x1.58; x1.67) |
| hexahedra 8^3, 2 | 512 | 50433, 30465 | 53 | 1.86 s, 1113 MB | 46.15 s, 2811 MB (x0.04; x0.07) | 22.20 s, 1071 MB (x0.08; x0.15) |
| Voronoi voro-4, 2 | 125 | 18951, 14076 | 60 | 1.64 s, 963 MB | 17.58 s, 2421 MB (x0.09; x0.16) | 1.40 s, 856 MB (x1.17; x1.17) |
| Voronoi voro-8, 2 | 729 | —, 91000 | over 5 GB | over 5 GB | — | over 5 GB |
| tetrahedra cube.2, 2 | 216 | 17137, 8713 | 153 | 0.86 s, 369 MB | 1.20 s, 535 MB (x0.72; x0.83) | 0.22 s, 245 MB (x3.91; x2.20) |
| tetrahedra cube.3, 2 | 408 | 32143, 16231 | 179 | 2.18 s, 671 MB | 4.36 s, 1016 MB (x0.50; x0.59) | 0.43 s, 440 MB (x5.07; x2.88) |
| tetrahedra cube.4, 2 | 816 | 64051, 32227 | 196 | 4.43 s, 1085 MB | 22.56 s, 2111 MB (x0.20; x0.26) | 0.92 s, 896 MB (x4.82; x2.87) |

- The iterations do not grow with the mesh on hexahedra (22, 25, 27) and Voronoi cells (42, 32, 32); with the velocity
  exact, 22-23: $\hat S$ alone costs about 20 iterations. On tetrahedra they grow (k = 1: 80 to 111; k = 2: 153 to 196)
  while those with the velocity exact stay at 37-42: the growth comes from the cycle on the vector Laplacian of
  tetrahedra, not from $\hat S$.
- PaStiX's time on hexahedra (48 s on 15,489 unknowns, 172 s on 119,297, against 0.5 s on 30,053 of tetrahedra) is not
  that of a factorization of this size: QuickPEM sets it up with up to 2000 iterations of refinement, a likely cause
  (unchecked: its output is turned off). UMFPACK: 3.6 s on hexahedra 8^3 at k = 1; at k = 2 its factorization fails
  (Eigen's `NumericalIssue`, at 2.8 GB).
- The prototype's memory is mostly QuickPEM's uncondensed matrix and the copies of its blocks (Voronoi voro-8 at k = 2
  over 5 GB): assembling the blocks directly, as `globalSystemAsBlocksClass` does for the scalar schemes, avoids both.
