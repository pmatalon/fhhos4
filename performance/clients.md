# The client codes and the other solvers

Part of the log of `PERFORMANCE.md`: NGSolve, Code_Aster, PETSc, QuickPEM++, moved from CLAUDE.md on 2026-10-26 as
they were written there, then extended (Disk++ and HArDCore3D: `performance/done.md`).

## NGSolve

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

## Code_Aster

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
- **Code_Aster against HPDDM on several nodes** — answered by the round of 2026-12-29 (job 3239055; Code_Aster,
  "Against HPDDM on the cluster, 10.3M"): fhhos4 x0.12-x0.23 of HPDDM's time at 10.3M on 128-256 processes (19-20
  iterations against 209-292), x0.26-x0.72 at 1.3M on 64-256, x0.33-x0.38 on `sslp116e` at 6.6M; HPDDM does not
  converge on the plate at 2.5M (32-256 processes), which fhhos4 solves in 37-41 iterations. Open: why HPDDM fails on
  the plate at 2.5M when it converged at 321k on 4 processes (more modes, or the same size on more processes, to tell
  the size from the subdomains' shape); a round on it would cost little only with a cap on its iterations
  (`-ksp_max_it`), its failures having taken 1 h 44 of this one.

## PETSc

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

## QuickPEM++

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
