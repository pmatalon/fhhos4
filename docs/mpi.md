# MPI: how it works in the code

Read before changing anything distributed (`ENABLE_MPI`, off by default). Decisions: `docs/adr/0011-mpi-design.md`.
Open work: `.scratch/mpi/`. Measurements: `performance/mpi.md`.

## Build and environment

MPI and MUMPS from the conda env `fhhos4` (`conda/environment.yml`: `mpich`, `mumps-mpi` and `_openmp_mutex=*=*_gnu`:
the pin keeps GNU's OpenMP, which MUMPS's build with OpenBLAS would replace by LLVM's; MUMPS then uses BLIS and
netlib's LAPACK: with several threads per process, set `BLIS_NUM_THREADS=1`, since BLIS takes `OMP_NUM_THREADS` and
creates its threads at each of MUMPS's small calls, see `PERFORMANCE.md`). Build directories: `build-mpi-lib`
(`-DENABLE_PROGRAM=OFF -DENABLE_MPI=ON -DENABLE_TESTS=ON`, ~1 min: the library and `fhhos4_mpi_tests`, the fast loop),
`build-mpi` (the program too: `-DENABLE_PROGRAM=ON`).

## Code

- `Utils/Communicator.h`: the MPI calls, the only file with `#ifdef MPI_ENABLED` but `Solver/LibraryUAMG.cpp` (the
  library's `Comm`; public macro: `FHHOS4_MPI` in `fhhos4_version.h`, `library/Solver.cpp`). `Communicator`
  (reductions, `AllToAll` for the setups, `Neighbours` for the halos, `GatherV`/`ScatterV` on one process,
  `FortranHandle()` for MUMPS), `CollectiveCheck()` (an error on one process raised on all of them),
  `Communicator::Current()` (the communicator of
  the reductions of the solvers: `MPI_COMM_WORLD` in the program, the solver's in a library call, `CallScope`),
  `Parallel::Dot/Norm/SquaredNorm` (the sum of the processes' sums; on a process, by blocks of rows: `docs/uamg.md`,
  "Krylov methods"), `MPIEnvironment` (main(); `MPI_Finalize()` at exit only in the initializing process, not in GTest's
  death-test forks; after an error, `AllReach()`: all the processes there within 2 s end normally, otherwise those
  there end all of them by `Abort()`, which can cut the output mpiexec has not delivered yet).
- `Parallelism::SharingProcesses()`: the processes of a node with the same affinity (mpiexec without binding) divide
  the default threads (OpenMP and solvers; the library: per `Comm`).
- On one process, nothing distributed is built: the sequential code runs (same results). On several:
  `Utils/IndexMap.h` (contiguous ownership in rank order, ghosts in any order, halo: `UpdateGhosts`,
  `AddGhostsToOwners`, `Forward/ReverseExchange`), `Utils/DistributedMatrix.h` (rows owned, `Diag` + `Offd` (ghost
  columns): the smoothers work on `Diag`; `MultiplyTransposed` for the restriction; `FetchGhostRows`, `RowsWithGhosts` (the rows of the ghosts fetched, the columns of another map;
  `RowsWithGhostsView` reads them in place, the owned rows in `Diag` and `Offd`: `LocalMatrices::Decompose()`),
  `AssembleFromLocalRows` (the rows of the ghosts added to their owners'; from a local matrix, or from rows given one
  at a time, computed by the fill: the condensed matrix's owned rows, `DistributedStaticCondensation`),
  `FromLocalColumns` (one pass, in the precision of the matrix), `PermuteColumns` (in place: the renumbering of the
  passes).
- Global numbers: `GlobalNumber` (`int64_t` whatever the index type, ADR-0022), local ones `BigNumber`. The rows with
  global columns are `GlobalColumnsMatrix` (`FromGlobalColumns()`, `GlobalColumns()`, `FetchGhostRows()`, MUMPS's
  input, the program's `DistributedHybridSystem::GlobalRows()`), built by `SparseMatrixOps::BuildByRows<T, Index>()`.
- Solvers: `Solver::Distributed`, `Setup(const DistributedMatrix&)` (FatalError unless overridden: FCG, GCR, Multigrid,
  Chebyshev, block Jacobi, (block) Gauss-Seidel = Gauss-Seidel in the process, Jacobi between them (`SweepRhs()`: not
  a contraction in the energy norm when the couplings between the processes are strong, e.g. 3D k=2, where FCG
  stagnates; the default smoother is Chebyshev, ADR-0017; the l1 Gauss-Seidel of the rows coupled to other processes,
  `l1hbgs` (the default for a non-symmetric matrix), makes it one: `docs/uamg.md`, Smoothers),
  Cholesky/LU by MUMPS (ADR-0021; `Solver/Direct/MUMPS.h`: on one OpenMP thread (`ICNTL(16)`: its BLAS calls from
  several threads, each threaded by BLIS, oversubscribed the cores; MUMPS sets OpenMP's threads to 1 during its calls,
  which OpenBLAS's OpenMP build follows, unless its own were set by `openblas_set_num_threads()` (from 0.3.34): its
  products then hang, the parallel region having one thread; `OpenBLASOnOneThread` sets OpenBLAS's count to 1 around
  MUMPS's factorization and solves, only when OpenBLAS's exported flag `blas_is_num_threads_set_explicitly` says the
  client set it: setting it marks it set for good); each process gives its rows of the matrix and of the
  right-hand side; the solution, as MUMPS distributes it, goes to the owners of its rows by an `IndexMap` whose ghosts
  are the rows held for other processes, built at the first solve; MUMPS on `ceil(N_c / MaxRowsPerProcess)` processes
  (`MUMPSProcesses()`; the library's `CoarseSolverMaxRowsPerProcess`, the program's `-coarse-solver-max-rows-per-proc`,
  default 1000 in the library, 20000 in the program; 0: all of them): the processes split into as many groups of
  consecutive ones (`MPI_Comm_split()`), the rows of each group gathered on its root by `GatheredOnRoot` (its
  constructor with a group), MUMPS on the roots'
  communicator, each solve's right-hand side gathered on the roots and its solution scattered back;
  `INFOG(1) = -9`, its estimate of its working space
  too small, e.g. MUMPS 5.7.3 on 3 processes: `ICNTL(14)` doubled and the factorization again, up to 4 times; not
  deterministic on several processes, the solutions differ at the rounding level from run to run)), but in the
  reproducible modes (ADR-0024; `EigenSparseCholesky`/`EigenSparseLU` created with `gathered` from
  `args.Solver.Reproducibility` in `AlgebraicSolverFactory::CreateSolver()`): `Solver/Direct/GatheredOnRoot.h`, the
  rows of `GlobalColumns()` (MUMPS's input) gathered on rank 0 in rank order (`Communicator::GatherV()`), factorized
  there by the code of one process (its errors on all the processes: `CollectiveCheck()`), each right-hand side
  gathered and the solution scattered to the owners of its rows (`ScatterV()`); `CoarseSolver::MUMPS` refused there;
  `IterativeSolver::SetDistributedMatrix()`; the blocks setup `Setup(A, A_T_T, A_T_F (local
  columns), A_F_T (empty if symmetric), faceMap, interps)`; `Level::DistributedOperator`, `DistributedP`. FCG applies the full matrix (not the lower
  triangle) on several processes.
- U-AMG: `UncondensedLevel::CoarsenInDistributedPasses()` with `DistributedPass.h`: each process aggregates its cells,
  remote cells/aggregates of the interface faces exchanged by the faces' halo, coarse faces between two processes owned
  by the smaller rank (numbered by request/reply), passes renumbered (owned, then ghosts), prolongations chained
  locally (interface faces are kept: injection rows known on both sides), operator assembled once per level. Only the
  default options (flat passes, chained prolongation, no `A_F_F`). Non-symmetric: `A_F_T` on the rows of all the local
  faces and the columns of the cells of the process (what its cells read: couplings, `P^T A_F_T Q_T`), the downwind
  order of the faces of each process (`Diag`; Jacobi between the processes). Ghost faces may belong to no local cell
  (couplings of `A_FF`): `CoarseningPass::NOwnedFaces`. All global decisions (coarsening ratio, errors) reduced. The
  coarsening stops at `MatrixMaxSizeForCoarsestLevel` rows in total or `CoarseLevelMinRowsPerProcess` per process on
  average (`Multigrid::CoarseLevelNeeded()`; the library's `CoarseMatrixMaxRows`, `CoarseLevelMinRowsPerProcess`): the
  aggregates stay within each process and the faces between processes are kept, so on many processes the total is out
  of reach.
  `Multigrid::RedistributeCoarseLevels` (`MultigridArguments`; the library's `RedistributeCoarseLevels`, the program's
  `-redistribute-coarse-levels`: on by default in the library, off in the program; ADR-0026): where the coarsening on the processes stops, the coarse level, if an h-level, gathered on the
  process 0, which coarsens it on as one process. Before each h-coarsening the loop gives the level its rule
  (`Level::RedistributeCoarseLevel`: `!CoarseLevelNeeded()` of the coarse size on the level's processes, the same on
  all of them, then the transfer, null if not); if it says stop, the end of `CoarsenInDistributedPasses()` gathers on the process 0, in rank order, through the
  first process of each node (`Level::CoarseLevelGather`, below), the local matrices of the coarse cells (`LocalMatrices::GatherOnRoot()`, their faces in global numbers: the owned faces are
  contiguous in rank order) and their blocks (`GatherRowsOnRoot()`: `A_T_Tc`, `A_T_Fc`, `A_F_Tc` by its transpose,
  the faces and cells in global numbers, no coefficient summed; the other processes keep none), and assembles the
  operator there as on one process (`Ac`, in the precision of the level), instead of `_distributedAc`. The near null
  space beyond the constants needs nothing more (on the h-levels, the constants of the m components), nor the kernel
  of a singular matrix. The coarse level (`Level::Redistributed`) keeps on all the processes its `FaceMap` (the layout
  of the finer level's coarse vectors); on the process 0 it is a level of one process (`IsDistributed()` false),
  coarsened there by the code of one process (the flat passes, the smoothers, the coarse solver) down to
  `MatrixMaxSizeForCoarsestLevel` (`CoarseLevelNeeded()` applies `CoarseLevelMinRowsPerProcess` to the levels on the
  processes only), never permuted in the downwind order (its rows: the finer level's gathered vectors); the other
  processes stop at it, their coarsest level, without an operator. `Multigrid::SetupLevels()`: `createCoarseLevels()`
  builds the levels on all the processes up to the gathered one, then those under it on the process 0 inside
  `CollectiveCheck()` (its errors raised on all) and a communicator of that process alone (`CurrentCommunicator`: the
  passes' decisions, Chebyshev's estimate, the logs' sums); `NumberOfLevels()` is the process 0's on all (`Max`). The
  setup's other loops reach the levels of the process 0 there only, without collective calls: the K-cycle rule computes
  each level's bytes once (a sum over the processes on the levels on the processes), the complexities add local counts
  there, the kernels of its levels (`UncondensedAMG::InitializeCoarseSolver()`) are normalized on it alone, and
  `SetupCoarseSolver()` sets up the coarse solver of its last level (Eigen's, or MUMPS on `MPI_COMM_SELF` with
  `CoarseSolver::MUMPS`; a singular matrix: `SingularSolver`, pinned there) inside a `CollectiveCheck()` of all the
  processes. Each visit (V, W, K alike: `Multigrid::GatheredCoarseCorrection()`): rc gathered on the process 0 in rank
  order, then there, on its communicator alone, `CoarseCorrectionOnTheSameProcesses()` (the compatibility condition of
  the gathered level and the switch of precision, which read its kernel and its precision there; its cycles, or the
  K-cycle's Krylov iterations on it, down to the coarse solve), ec scattered back to the owners of its rows
  (`GatheredOnRoot::SolveWith()` with `Level::CoarseLevelGather`, in the precision of the level); the gather and the
  scatter are timed as the coarse solve of the gathered level (its cycles time their own phases); the other processes
  wait. The gathers of the setup and of each visit go in two hops (`GatherOnRootByNodes`, `Communicator.h`, made by
  the level that gathers, kept for its visits): within each group of consecutive processes of a node onto its first
  process, then from those to the process 0, which exchanges with one process per node instead of all of them (fewer
  messages, and fewer connections to open on the networks that open them at the first message). The groups are runs
  of consecutive ranks (`MPI_Comm_split_type()` by node, then split where the ranks have a gap), so the values arrive
  in rank order as with `Communicator::GatherV()`: the results are those of a gather in one hop, whatever the mapping
  of the processes onto the nodes (a round-robin one makes groups of one process, the gather in one hop). With at
  most `MatrixMaxSizeForCoarsestLevel` rows the gathered level stays the coarsest there too. A p-level where the
  coarsening stops, or a stop the rule doesn't predict (the aggregation of the next level stalled), keeps the coarsest
  level on the processes.
  `Multigrid::RedistributeCoarseLevelsOnFirstNode` (`MultigridArguments`; the library's
  `RedistributeCoarseLevelsOnFirstNode`, the program's `-redistribute-coarse-levels-on-first-node`: off in both; acting
  only with `RedistributeCoarseLevels`; ADR-0026, amended): at that stop, the coarse level redistributed first onto processes
  of the node of the process 0, one per node, if it would still be coarsened on them (`CoarseLevelNeeded()` of its rows
  on as many processes), otherwise onto the process 0 as above. The rule's transfer (`GatherOnRootByNodes`, its groups
  those of the nodes, or of `Multigrid::RedistributionGroupSize` consecutive ranks: the tests' hook, several groups on
  one machine) has as targets the first P' processes of the group of the process 0, P' = min(groups, processes of that
  group) (P' = 1: the process 0, the two hops above, the same results); the group k goes to the target k P' / groups
  (rounded down), so each target receives consecutive groups in rank order and owns a range of the global numbering,
  unchanged. Its second hop is split by target (the target, then the first processes of its groups), with the same
  `GatherV()`, `ScatterV()` and `IsRoot()` (a target): the gathers of the setup and `GatheredOnRoot::SolveWith()` keep
  their code; it also makes the targets' communicator (`Targets()`), the level's, and owns it (the finer level's
  `CoarseLevelGather` outlives the coarser levels: `~Level` deletes them first; `~Multigrid` deletes the coarse solver
  before the levels). On a target, `UncondensedLevelOf::AssembleOnTargets()` builds the level distributed on the
  targets: its `FaceMap` (owned: the faces of its processes; ghosts: the other faces of its cells, by global number, as
  `IndexMap` builds them), the gathered local matrices and blocks renumbered into it
  (`DistributedMatrix::RenumberColumns()`), its operator by `AssembleFromLocalRows<T>()`, as the distributed branch; the finer level keeps
  `_coarseFaceMap`, the layout on its processes (the columns of its prolongation, the level's `FaceMap` on the
  processes that don't hold it). The targets coarsen it in distributed passes, their reductions scoped to their
  communicator, all their exchanges within the node, down to the next stop: the rule again on their processes
  (`CoarseLevelNeeded()` reads the level's, `Multigrid::ProcessesOf()`), on one node, so onto the process 0.
  `Level::OnThisProcess()`: whether a process holds a level (not one redistributed onto others). `SetupLevels()` runs
  stage 1's step at each redistributed level (`underRedistributedLevel()`: `CollectiveCheck` on the finer level's
  processes, `CurrentCommunicator` of the level's); `GatheredCoarseCorrection()`, `SetupCoarseSolver()` (a coarsest
  left on the targets, by a stalled aggregation: the distributed coarse solver on their communicator) and
  `UncondensedAMG::InitializeCoarseSolver()` (the kernels) scope to the targets; the K-cycle rule and the complexities
  need nothing more (each level's sums on its own processes, reached by all of them). The results depend on the groups,
  so on the mapping of the processes onto the nodes, unlike stage 1's (ADR-0024).
  Mixed precision as on one process: `DistributedMatrixOf<float>` (`Cast<float>()`; the constructions in double
  but `AssembleFromLocalRows<T>()`, its sums in double), `Level::SingleDistributedOperator`/`SingleDistributedP`; the
  finest level's float copy of the caller's matrix, the p-levels' operators in double until the end of the setup, the
  h-levels' assembled in float (`LocalOp->AssembledDistributed` designates it: their local matrices come from the
  finer level's last pass), the coarsest cast back to double for MUMPS (`Multigrid::_coarseDistributedOperator`).
  Block CSR (`docs/uamg.md`) as on one process, for `Diag`: `Level::BlockOperator`/`SingleBlockOperator` next to the
  distributed operator (its `Offd`, maps), the products `Multiply(x, diagBlocks)`, `BlockChebyshev::PassBlocks()` with
  the rows of `Offd` (the sums in the order of CSR: the same results), the Gauss-Seidel sweeps on `Diag` after
  `SweepRhs()` (`b - Offd x`, in the precision of the level); the float copies of the finest and p-levels'
  operators without `Diag` (`Cast<float>(false)`), the h-levels' keep theirs (assembled).
- Library: `Solver::Comm` (not set: one process, no MPI call; `MUMPS` then needs MPI initialized; forgotten on several
  processes: `ForgottenComm()` ends the errors of distributed inputs, ghosts or `A_FF` with more columns than rows; the
  discretization not set inferred from the blocks of each process, one gather: `docs/library.md`),
  `SetupSym(..., GhostGlobalNumbers faceGhostGlobalNumbers)` (local columns: own faces then
  ghosts, one numbering for `A_TF` and `A_FF`, `A_FF` in full: a triangular one refused, `CheckTriangles()`),
  the near null space on the own cells and faces (beyond the constants: its coefficients on the ghost faces from
  their owners, `docs/uamg.md`), `SetupNonSym(..., faceGhostGlobalNumbers, cellGhostGlobalNumbers)`
  (`A_FT`: rows of the own faces, columns own cells then ghost cells; turned once by the setup into the rows of all
  the local faces, the columns of the own cells: `RowsWithGhosts`, kept by the condensation, which then runs as the
  symmetric one), `DistributedStaticCondensation.h`, `CollectiveCheck()` (errors of the inputs on all the processes;
  not around the setup, whose collective calls a process that throws would leave the others waiting in: its own checks
  reduce their condition before raising, e.g. `BlockChebyshev::SetupBlocks()`). A process may own nothing (NGSolve
  6.2.2608's rank 0; its block CSR matrices empty, of the block size of the faces). `SingularMatrix`: the kernel on
  the own faces, the dot products global, each pinned DoF of the coarsest level (one per vector of the kernel) on one
  process (`docs/uamg.md`).
  `ApplyCondensedMatrix()`: `DistributedA * x`. Not yet: `CondensedMatrix()` (its columns may reach beyond
  `faceGhostGlobalNumbers`: those of the received rows). `MergeOffDiag()`: the blocks of a process in
  two parts (PETSc's MPIAIJ, hypre's ParCSR) merged into the local columns of the setups, the ghosts by increasing
  global number (`docs/library.md`). Python: `docs/python.md`.
- Program (`Program_Diffusion_HHO_Impl.h`, `Program/DistributedHybridSystem.h`): GMSH meshes only. The mesh of each
  process is its part (`GMSHMesh`, built when `Communicator::Current()` is distributed). The partition (`OpenPart()`:
  METIS, `Mesh.PartitionCreateGhostCells`, GMSH's split files `part_<rank + 1>.msh`) is kept in the cache directory
  (`-cache-dir`; shared by the nodes, unlike the temporary one), `<mesh cache name>_<P>parts`: read by the next runs on
  P processes (rank 0 then doesn't load the model); otherwise rank 0 loads the whole model (cache or generation),
  partitions it, writes it in `..._tmp<pid>` and renames it (atomic: no run reads an incomplete partition; if another
  run renamed first, its partition is kept), or deletes it after all have read their part (`-no-cache`). Collective
  checks: a partition with another number of parts, a part not found (the directory not shared). Each process opens
  its part, and keeps the ghost cells of GMSH (those sharing a node with a cell of the part) that share a face with one
  (`KeepGhostsOfFaces()`, `removeElements()` before `Build()`); in a part, the nodes are on entities of all dimensions,
  the entities of other parts empty. `ExchangeGhosts()` (after `Build()`, one request/reply to the processes of the
  ghosts, by GMSH tag): the global numbers of the cells (`ElementGlobalNumbers`, `ElementRanks`), the physical part of
  the ghosts (none in the files), and which of their faces with one cell in the part are on the boundary of the domain
  (with their boundary part): the others lie between the ghost and a cell of another part (interior faces with no
  `Element2`). Faces are identified between processes by the GMSH tags of their vertices (`FaceKey`), and oriented by
  them in a part (`OrientAlikeOnAllProcesses()`: the sign of the odd functions of the face bases, otherwise set by the
  first cell of the face, which differs between processes). `GlobalFaceNumbers()` (after the numbering of the faces
  by the problem, before the assembly): the faces of the system owned by the smaller rank of their cells, numbered
  by exclusive scan; the others asked to their process, first those of the cells of the process (both cells of such a
  face are in the part), then those of ghosts only, to the process of the ghost. `Diffusion_HHO::Restrict()`: the
  local matrices on all the cells of the part (the rows of its cells and faces complete, no exchange), the
  post-processing on its cells (`OwnElements()`), the sums reduced (L2 error, `HHOCellSpace`/`HHOReconstructSpace` and
  its measure, `HHOBoundarySpace::Integral()` on the boundary faces of its cells, `ZeroMeanEnforcer`,
  `NumericImageEnforcer`: the full Neumann right-hand side of the program's U-AMG projected on the rows of the
  process); `H()`, the regularity, the average h: of the whole mesh. `DistributedHybridSystem`: its rows in the global
  numbers; the solution of the faces of its rows (among which those of its cells) by a ghost update of `FaceMap`
  (`Local()`). `CheckDistributedArguments()` lists what is refused. `-uamg-nonsym`: `A_F_T` from the rows of
  the faces (`FromGlobalColumns()`: the ghost cells), local columns for the library, `RowsWithGhosts()` for the
  program's U-AMG.

## Tests

`fhhos4_mpi_tests` (`tests/MPI`, own `main()`, `ctest -R MPI_np`: 1-4 processes, also in the release workflow;
`tests/support/PartitionedSystem.h`;
`MUMPSTest.cpp`: the coarse solver alone, with an empty first process, MUMPS's host, and after the client set
OpenBLAS's threads (`ClientSetOpenBLASThreads`: skipped unless the BLAS is OpenBLAS, e.g. the env `code-aster`'s, whose
OpenMP build hangs without `OpenBLASOnOneThread`); `LibraryTest.cpp`'s
`EmptyProcess`: the library with an empty first process, NGSolve's, in block CSR; `InferredDiscretization`: the
discretization inferred from the blocks of the processes, with an empty first process too, in the iterations of all
set; `NearNullSpaceBeyondTheConstants`: a third function on 2 components, the iterations of one process within 1 when
the level of the functions is the coarsest, an empty first process; singular, the kernel of the 3 functions mixed,
also with the finest level as the coarsest; `ReproducibleModes`: repeated setups and solves bit for bit in both
reproducible modes, symmetric, non-symmetric and singular, `l1bgs` = `l1hbgs` on one thread per process, MUMPS refused;
`UAMGTest.cpp`'s `CoarsestLevelGatheredOnRoot`: `RedistributeCoarseLevels` with the gather at the coarsest level against
the coarse matrix gathered by the coarse solver of the reproducible mode, the same levels and iterations, symmetric,
non-symmetric, singular, in mixed precision, with an empty first process; `CoarseLevelsOnRoot`: the gather at the
first h-level (a large `CoarseLevelMinRowsPerProcess`), several levels on the process 0, against the switch off: the
same solution, more levels, as many on all the processes, a few more iterations (the V-cycle, which loses the exact
solve of the gathered level, against the same depth on the processes), symmetric, non-symmetric, singular, V and K
(with and without its rule), mixed precision, an empty first process, bit for bit from run to run in `OnFixedNThreads`;
`CoarseLevelsOnRootWithNearNullSpace`: the same under the level of 3 near null space functions, singular too, then
`RedistributeCoarseLevelsOnFirstNode` (k = 1) against stage 1 as below; `CoarseLevelsOnTargets`:
`RedistributeCoarseLevelsOnFirstNode`, the groups forced to 1, 2 and 4 processes (2 targets from 3 processes), against
stage 1: the redistributed level's operator gathered in rank order equal up to the order of the sums, the same
solution, the iterations within 2, symmetric, non-symmetric, singular, the K-cycle rule, mixed precision, an empty
first process, bit for bit from run to run in `OnFixedNThreads`, one target stage 1's results bit for bit (8 processes:
`mpiexec -n 8`, by hand, two groups per target); `CoarsestLevelOnTargets`: the redistribution at the coarsest level
(groups of 2, from 3 processes), the coarse solver distributed on the targets, against stage 1: the same levels and
iterations, symmetric, non-symmetric, singular, mixed precision, the reproducible mode, an empty first process;
`GatherAndScatterOnRoot`: `GatheredOnRoot::SolveWith()` in rank order, by `Communicator` and by
`GatherOnRootByNodes`, its groups those of the nodes and forced to 2 and 1 processes, several groups on one node;
`GatherAndScatterOnTargets`: onto several targets, each the rows of its processes in rank order);
`ctest -R ProgramMPI` (the program under `mpiexec`, L2 errors; 3D k=2 also the iterations of one process; 3D k=0
`-uamg-nonsym` its 28 iterations on 4 processes, 200 without the l1 terms of the scalar sweeps, and in
`-reproducibility on-any-nthreads`; MUMPS refused in a reproducible mode; `ProgramMPI_PartitionCache_*`: a partition written,
read by the next run, refused for another number of processes, in `build-mpi/test_partition_cache`); in an MPI build, `fhhos4_tests` uses
`tests/MPI/main.cpp` (MPI initialized), `ToySolver()` without `Comm`.
