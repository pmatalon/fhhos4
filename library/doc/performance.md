[← The fhhos4 library](../../README_library.md)

# Performance

The time of the setup and of the solve on a cluster, on up to 1024 processes (MPI) and on the threads of one node
(OpenMP).

- [The test](#the-test)
- [MPI: weak scaling](#mpi-weak-scaling)
- [MPI: strong scaling](#mpi-strong-scaling)
- [OpenMP, on one node](#openmp-on-one-node)
- [MPI processes and OpenMP threads](#mpi-processes-and-openmp-threads)

## The test

- **Problem**: the Poisson equation $-\Delta u = f$ on the unit cube, homogeneous Dirichlet conditions, discretized by
  HHO of degree $k = 0, 1, 2$ on unstructured tetrahedral meshes (GMSH). The mesh size $n$ divides each edge of the
  cube into $n$ segments: about $4.7 n^3$ tetrahedra.
- **Solver**: FCG preconditioned by U-AMG, residual reduced by $10^{-8}$; the library's parameters by default, except
  the levels in double precision (`MixedPrecision = false`), the prolongation `Prolongation::Reconstruction` and
  `KCycleMinimumOperatorReduction = 0`. **Setup**: the
  time of `SetupSym()`, static condensation included; **solve**: the time of `Solve()`. The best of two runs.
- **Machine**: nodes of two AMD EPYC 9534 (2 x 64 cores, 768 GB), connected by InfiniBand. MPI: one process per core,
  32 per node; from 512 processes, part of the nodes are of another type. OpenMP: one process on one node, one thread
  per core.
- fhhos4 1.6.0, December 2026.

## MPI: weak scaling

The mesh grows with the processes ($n \approx n_0 P^{1/3}$), so that each process keeps about 36,000 faces: 36,000
unknowns of the condensed system per process at $k = 0$ and 109,000 at $k = 1$ ($n_0 = 16$, up to 112 million
unknowns on 1024 processes), and 15,600 faces at $k = 2$ ($n_0 = 12$: 94,000 unknowns per process, 96 million on 1024
processes). Ideal weak scaling: flat lines.

![MPI weak scaling](img/mpi_weak.svg)

- The iterations grow slowly with the size: from 26 to 30 at $k = 1$, from 1 to 1024 processes.
- Up to one node (32 processes), the times grow because the processes share the node's memory bandwidth.
- From 256 processes, the coarsest level takes a growing part of the time: at 1024 processes and $k = 1$, the
  factorization of the coarsest matrix (31,000 rows) takes half of the setup, and its solves half of the solve. Fewer
  processes with several threads each reduce it (see [below](#mpi-processes-and-openmp-threads)).
- $k = 0$ on 1024 processes: no measurement (the run failed in the setup of MUMPS).

## MPI: strong scaling

The same problem on more and more processes: $n = 102$ at $k = 0$ (9.6 million unknowns) and $k = 1$ (28.8 million),
$n = 60$ at $k = 2$ (12.0 million, from 64 processes). The speedup of each curve is over its first point, the dashed
lines are the ideal speedup.

![MPI strong scaling](img/mpi_strong.svg)

The solve keeps scaling up to 1024 processes at $k = 1$ (15.4 s on 32 processes, 1.0 s on 1024: 15 times faster on 32
times the cores), with 28,000 unknowns per process at the end. The setup stops scaling at 128-256 processes: from 512
processes, half of it is the factorization of the coarsest matrix, whose cost grows with the processes it is gathered
from (7,000 rows, 0.3 s on 256 processes, 1.1 s on 1024).

## OpenMP, on one node

One process, its threads on 96 of the node's 128 cores: the 64 cores of its first processor, then 32 of the second.
Strong scaling (top): $n = 64$ at $k = 0$ (2.4 million unknowns), $n = 51$ at $k = 1$ (3.7 million), $n = 40$ at $k = 2$
(3.7 million): the speedup over one thread, the dashed line the ideal one. Weak scaling (bottom): the mesh grows with
the threads, about 100,000 unknowns per thread at $k = 1$ and $k = 2$.

![OpenMP strong and weak scaling](img/openmp.svg)

On 64 threads, the solve is 19 times faster than on one at $k = 1$, the setup 12 times. Past 64 threads, on the second
processor, the times grow again. The weak scaling of the setup is the weaker one: at equal cores within a node, MPI
processes are faster (32 processes: setup 0.41 s and solve 1.46 s at $k = 1$, against 0.91 s and 2.17 s on 32 threads).

## MPI processes and OpenMP threads

The same cores split into MPI processes of 8 OpenMP threads each (4 processes per node), against one process per
core, on the meshes of the weak scaling. Times in seconds (setup / solve):

| Cores | Mesh | Processes x threads | $k = 0$ | $k = 1$ | $k = 2$ |
|---|---|---|---|---|---|
| 32 (1 node) | $n = 51$, $38$ ($k = 2$) | 32 x 1 | 0.21 / 0.31 | 0.41 / 1.46 | 0.40 / 2.09 |
| | | 4 x 8 | 0.25 / 0.34 | 0.48 / 1.47 | 0.46 / 2.18 |
| 256 (8 nodes) | $n = 102$, $76$ | 256 x 1 | 0.72 / 0.69 | 0.95 / 2.14 | 0.83 / 2.55 |
| | | 32 x 8 | 0.38 / 0.51 | 0.66 / 1.88 | 0.58 / 2.53 |
| 1024 (32 nodes) | $n = 161$, $121$ | 1024 x 1 | – | 3.09 / 3.81 | 2.80 / 4.97 |
| | | 128 x 8 | 0.70 / 0.74 | 1.02 / 2.24 | 0.81 / 2.90 |

On one node, one process per core is slightly faster. On many nodes, processes of several threads are faster: on 1024
cores, the setup 3 times and the solve 1.7 times, because the coarsening goes further on fewer processes. On many
processes, the coarsest matrix factorized on more processes also helps: on 1024 processes at $k = 1$,
`CoarseSolverMaxRowsPerProcess = 1000` (MUMPS on 32 processes instead of 2) gives a setup of 2.33 s and a solve of 2.55
s ([the parameters](parameters.md)).
