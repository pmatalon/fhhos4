[← The fhhos4 library](../../README_library.md)

# Performance

The time of the setup and of the solve on a cluster, on up to 1024 processes (MPI) and on the threads of one node
(OpenMP), and on a linear elasticity problem against another solver.

- [The test](#the-test)
- [MPI: weak scaling](#mpi-weak-scaling)
- [MPI: strong scaling](#mpi-strong-scaling)
- [OpenMP, on one node](#openmp-on-one-node)
- [MPI processes and OpenMP threads](#mpi-processes-and-openmp-threads)
- [Linear elasticity](#linear-elasticity)

## The test

- **Problem**: the Poisson equation $-\Delta u = f$ on the unit cube, homogeneous Dirichlet conditions, discretized by
  HHO of degree $k = 0, 1, 2$ on unstructured tetrahedral meshes (GMSH). The mesh size $n$ divides each edge of the
  cube into $n$ segments: about $4.7 n^3$ tetrahedra.
- **Solver**: FCG preconditioned by U-AMG, residual reduced by $10^{-8}$, the library's parameters by default (mixed
  precision included). **Setup**: the time of `SetupSym()`, static condensation included; **solve**: the time of
  `Solve()`. The best of two runs.
- **Machine**: nodes of two AMD EPYC 9534 (2 x 64 cores, 768 GB or 1.5 TB), connected by InfiniBand. MPI: one process
  per core, 128 per node. OpenMP: one process on one node, one thread per core.
- fhhos4 1.6.0, December 2026, with its defaults on several processes: `MinRowsPerProcess` 50 and
  `CoarseSolverMaxRowsPerProcess` 20000, since then `CoarseLevelMinRowsPerProcess` 20 and 1000, faster from 256
  processes.

## MPI: weak scaling

The mesh grows with the processes ($n \approx n_0 P^{1/3}$), so that each process keeps about 36,000 faces: 36,000
unknowns of the condensed system per process at $k = 0$ and 109,000 at $k = 1$ ($n_0 = 16$, up to 112 million
unknowns on 1024 processes), and 15,600 faces at $k = 2$ ($n_0 = 12$: 94,000 unknowns per process, 96 million on 1024
processes). Ideal weak scaling: flat lines.

![MPI weak scaling](img/mpi_weak.svg)

- The iterations grow slowly with the size: from 26 to 30 at $k = 1$, from 1 to 512 processes. On 1024 processes,
  $k = 1$ and $k = 2$ ran one iteration of the K-cycle on the second level instead of two (a defect of fhhos4 1.6.0 on
  matrices of more than $2^{31}$ non-zeros, fixed in the next version): 32 and 37 iterations instead of 30 and 35.
- Up to one node (128 processes), the times grow because the processes share the node's memory bandwidth.
- From 256 processes, the coarsest level takes a growing part of the time: on 1024 processes at $k = 1$, the
  factorization of the coarsest matrix (33,000 rows) takes half of the setup, and its solves half of the solve.
  Factorizing it on more processes, or fewer processes with several threads each, reduces it (see
  [below](#mpi-processes-and-openmp-threads)).
- $k = 0$ on 1024 processes: no measurement (the run failed in the factorization of MUMPS, the coarse solver).

## MPI: strong scaling

The same problem on more and more processes: $n = 102$ at $k = 0$ (9.6 million unknowns) and $k = 1$ (28.8 million),
$n = 60$ at $k = 2$ (12.0 million, from 64 processes). The speedup of each curve is over its first point, the dashed
lines are the ideal speedup.

![MPI strong scaling](img/mpi_strong.svg)

The solve keeps scaling up to 1024 processes at $k = 1$ (10.5 s on 32 processes, 0.90 s on 1024: 12 times faster on 32
times the cores), with 28,000 unknowns per process at the end. The setup is fastest on one node (128 processes): beyond
it, the factorization of the coarsest matrix grows with the processes it is gathered from (7,000 rows, 0.24 s on 256
processes, 1.2 s on 1024: two thirds of the setup).

## OpenMP, on one node

One process, its threads on the node's 128 cores: the 64 cores of its first processor, then the 64 of the second.
Strong scaling (top): $n = 64$ at $k = 0$ (2.4 million unknowns), $n = 51$ at $k = 1$ (3.7 million), $n = 40$ at $k = 2$
(3.7 million): the speedup over one thread, the dashed line the ideal one. Weak scaling (bottom): the mesh grows with
the threads, about 100,000 unknowns per thread at $k = 1$ and $k = 2$.

![OpenMP strong and weak scaling](img/openmp.svg)

On 64 threads, the solve is 16 times faster than on one at $k = 1$, the setup 14 times. Past 64 threads, on the second
processor, the times grow again. Within a node, MPI processes are faster than threads on many cores: on 128 cores,
128 processes take 0.51 s for the setup and 1.22 s for the solve at $k = 1$, against 4.0 s and 10.8 s on 128 threads;
on 8 cores the solves are the same (0.72 s and 0.74 s).

## MPI processes and OpenMP threads

The same cores split into MPI processes of 8 OpenMP threads each (16 processes per node), against one process per
core, on the meshes of the weak scaling. Times in seconds (setup / solve):

| Cores | Mesh | Processes x threads | $k = 0$ | $k = 1$ | $k = 2$ |
|---|---|---|---|---|---|
| 128 (1 node) | $n = 81$, $60$ ($k = 2$) | 128 x 1 | 0.32 / 0.51 | 0.51 / 1.22 | 0.44 / 1.41 |
| | | 16 x 8 | 0.29 / 0.49 | 0.56 / 1.17 | 0.46 / 1.38 |
| 256 (2 nodes) | $n = 102$, $76$ | 256 x 1 | 0.71 / 0.74 | 0.88 / 1.47 | 0.79 / 1.69 |
| | | 32 x 8 | 0.41 / 0.55 | 0.68 / 1.31 | 0.54 / 1.55 |
| 512 (4 nodes) | $n = 128$, $96$ | 512 x 1 | 1.57 / 1.41 | 1.70 / 2.23 | 1.32 / 2.01 |
| | | 64 x 8 | 0.50 / 0.61 | 0.80 / 1.39 | 0.62 / 1.71 |
| 1024 (8 nodes) | $n = 161$, $121$ | 1024 x 1 | – | 2.51 / 2.94 | 2.45 / 2.89 |
| | | 128 x 8 | 0.73 / 0.82 | 1.18 / 1.74 | 0.81 / 1.86 |

On one node, both are the same. On several nodes, processes of several threads are faster: on 1024 cores, the setup
2.1 to 3 times and the solve 1.6 to 1.7 times, because the coarsening goes further on fewer processes (a coarsest matrix
of 1,900 rows instead of 33,000 at $k = 1$). The coarsest matrix factorized on more processes also helps: on 1024
processes at $k = 1$, `CoarseSolverMaxRowsPerProcess = 1000` (MUMPS on 34 processes instead of 2) gives a setup of
2.00 s and a solve of 1.91 s, and $k = 0$ runs there (1.89 s and 1.03 s) ([the parameters](parameters.md)).

## Linear elasticity

- **Problem**: HHO linear elasticity, assembled by code_aster (its HHO mechanics, a linear static step), on a cube of
  hexahedra refined uniformly, clamped on one face and loaded on the opposite one. HHO of degree $k = 1$ (12 unknowns
  per cell, 9 per face) and $k = 2$; the unknowns counted below are those of the cells and of the faces.
- **Solvers**: through PETSc, the library's preconditioner (`-pc_type fhhos4`, one cycle per application, the rigid
  body modes given) in PETSc's FCG, against HPDDM (GenEO, code_aster's settings: 30 modes per subdomain, FGMRES).
  Relative residual reduced by $10^{-6}$. **Time**: the linear solver's, setup and solve together, as code_aster
  measures them. The best of two solves.
- **Machine**: the same nodes, one process per core (OpenMPI).

Weak scaling: about 40,000 unknowns per process at $k = 1$ (167,000 on 4 processes, 1.3 million on 32, 10.3 million on
256) and 88,000 at $k = 2$ (358,000, 2.8 million, 22.2 million). Strong scaling: 1.3 million unknowns from 16 to 256
processes, 10.3 million from 128 to 1024, at $k = 1$.

![Linear elasticity, against HPDDM](img/elasticity.svg)

- The library's iterations stay between 14 and 20 in every run; HPDDM's grow with the size in the weak scaling (from 46
  to 209 at $k = 1$, from 68 to 386 at $k = 2$) and reach 292 on 10.3 million unknowns.
- Weak scaling: the library is 4.4 to 5.8 times faster at $k = 1$, 5.5 and 14 times at $k = 2$. At $k = 2$ on 256
  processes, HPDDM was not measured (the run reached its time limit), and the library's time is that of one solve.
- Strong scaling, 10.3 million unknowns: the library is 9.2 times faster on 128 processes (9.9 s against 90.9 s) and 2.5
  times on 1024 (7.3 s against 18.0 s), its time no longer decreasing from 512 processes (20,000 unknowns per process).
