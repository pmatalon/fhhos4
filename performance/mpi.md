# Distributed memory (MPI)

Part of the log of `PERFORMANCE.md` ("Rules", "Machine", "Current profile", "Next ideas" are its sections): several
processes, the cluster's rounds, each with its date. Search it; don't read it whole. How the code works: `docs/mpi.md`.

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

## From Next ideas (2027-01-02)

PERFORMANCE.md's Next ideas answered since, or whose history moved here when they were trimmed there, as they were
written (the rounds of 2026-12-31 and 2027-01-01 as they stood at the end of the second: its answers, the questions it
left, the walltime's lessons).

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
  Committed since (noted 2027-01-02): ba83c648.
- **The NUMA follow-ups** — after the round of 2026-12-23 ("Distributed memory (MPI)"), on one node, the trees
  numafix and its next version: the pre-smoother's block inverses written first by the static split; the work vectors
  in fresh memory (`GLIBC_TUNABLES=glibc.malloc.mmap_threshold=1048576`, an environment variable: no code); Lanczos
  with `MultiplyInto()` and `scripts/perf`'s micro-benchmark of Eigen's product on 32 threads; `perf stat` with the
  events' names fixed, for the k=0 gap that the interleave leaves (1.53 times on 1 x 32). The round of 2026-12-31 (one
  process on a whole node): from 64 threads to 128 (the second processor) the weak scaling's work doubles and its
  times x3.5 (the condensation x5.7, the smoothing x4.4), and on 128 threads the strong scaling is slower than on 64.
- **The smoothers' setup on 32 threads** — profiled (2026-12-23): Lanczos's products, 0.105 of 0.122 s at k=0 n=64 on 1
  x 32 (32 x 1: 0.013), level 0's ten products of Eigen's `Ap.noalias() = A * p` at ~20 GB/s. `SparseMatrixOps::
  MultiplyInto()` there instead (bit for bit), and the micro-benchmark of Eigen's product against it on the cluster's 32
  threads, to find why.
- **The coarse solve on more MUMPS processes** — the default since 2026-12-26 (`CoarseSolverMaxRowsPerProcess` = 20000,
  Done) rests on coarse matrices of at most 12k rows over TCP. Measured over InfiniBand on 2026-12-31 (`coarsesweep`,
  "Distributed memory (MPI)"): R = 1000 against 20000 at every point of 256-1024 processes, setup x0.47-0.83, solve
  x0.57-0.95; on one node (2026-12-31, the round of the coarse levels on rank 0) x0.96-1.01 / x0.94-1.07: costs
  nothing. With `MinRowsPerProcess` = 20 the candidate defaults (the round of 2026-12-31, question 1).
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
