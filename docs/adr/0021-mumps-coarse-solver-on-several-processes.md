# MUMPS for the coarsest level on several processes

On several processes the coarsest level of U-AMG is factorized and solved by MUMPS, distributed (2026-10-26, the
user: gathering the whole matrix on every process, each factorizing it, "is unacceptable if we want to achieve good
scaling on thousands of ranks"). The matrix, the right-hand side and the solution stay distributed: each process gives
its rows and gets back those of the solution.

- MUMPS is mandatory with `ENABLE_MPI` and optional without (`ENABLE_MUMPS`, off): ADR-0012 holds, since both options
  are off by default. MUMPS is CeCILL-C (LGPL-compatible) and the library links it privately (ADR-0001: still no GPL
  dependency). Its own dependencies depend on its build: conda-forge's `mumps-mpi` brings ParMETIS, whose license
  forbids commercial use; a MUMPS built without ParMETIS (with PT-Scotch) avoids it.
- `CoarseSolver::Cholesky` and `LU` keep their meaning: on several processes they are MUMPS's (`SYM=1`, `SYM=0`).
- On one process Eigen stays the default (the papers' results unchanged in every build); MUMPS is an explicit choice:
  `CoarseSolver::MUMPS`, `-coarse-solver mumpsch|mumpslu`.
- In the reproducible modes (ADR-0024, opt-in), MUMPS's solutions varying from run to run on several processes, the
  coarse matrix is gathered on the process 0 and factorized there by Eigen: the serial step this decision avoids by
  default.

## Amended 2026-12-26: MUMPS on fewer processes

MUMPS runs on `ceil(N_c / R)` processes of the coarsest matrix's N_c rows, not on all of them: the library's
`CoarseSolverMaxRowsPerProcess` (R, default 20000: one process up to 20000 rows), the program's
`-coarse-solver-max-rows-per-proc`; 0 gives back MUMPS on all the processes. The processes are split into groups of
consecutive ones, each group's rows gathered on its root, MUMPS on the roots. Measured on 4 nodes (PERFORMANCE.md,
2026-12-26): on all 128 processes MUMPS's coarse solve took 66% of the solve, latency-bound (a solve per visit of the
coarse level); on one process the solve was 2.5 times faster, and one process beat 2 to 4 up to the largest coarse
matrix measured (12k rows). The decision's point holds: no copy of the matrix on every process, and above R rows MUMPS
spreads over more processes. The trade-off: each solve gathers the right-hand side on the roots and scatters the
solution, whose cost grows with the processes of a group (measured up to 128). In the reproducible modes the coarse
matrix is still gathered on the process 0 and factorized by Eigen, now close to the default (MUMPS on one process).

## Amended 2026-12-31: the coarse levels on the process 0

With `RedistributeCoarseLevels` (program `-redistribute-coarse-levels`, off by default; ADR-0026), the level that would
be the coarsest is gathered on the process 0, which coarsens it alone and solves its coarsest level there with the
coarse solver of one process (Eigen's, or MUMPS on that process with `CoarseSolver::MUMPS`): MUMPS on several
processes and `CoarseSolverMaxRowsPerProcess` are not used. The coarsest matrix that grows with the processes is no
longer factorized, but the process 0 receives `CoarseLevelMinRowsPerProcess` rows per process: the serial step this
decision avoided, now opt-in, whose cost the cluster measures before it becomes a default. Off, this decision holds.

## Amended 2027-01-01: MUMPS on a process per 1000 rows

The library's default R is 1000 (the program's stays 20000, ADR-0008), with `CoarseLevelMinRowsPerProcess` 20 instead of
50 (the user, after the round of 2026-12-31 in `PERFORMANCE.md`): on 8 nodes, against R = 20000 and 50, setup x0.50-0.88
and solve x0.43-0.91 from 256 to 1024 processes (times over times; k=2 at 256: solve x1.04), and k=0 at 1024 no longer
fails in MUMPS; on one node the same. Against 2026-12-26's "one process beat 2 to 4": each root gathers from a group of
consecutive processes, mostly within a node, not from all of them across the nodes, whose first messages open the
connections (~1.3 ms per process outside the root's node over InfiniBand) and whose gathers at each solve grow with the
processes. The coarsest matrix still grows with the processes, and its solves with it: ADR-0026's wall, moved beyond
1024 processes.

## Amended 2027-01-02: the coarse levels on the process 0 by default in the library

`RedistributeCoarseLevels` is the library's default (ADR-0026, amended): on several processes a coarsest h-level is
gathered on the process 0 and MUMPS is not called. MUMPS and R remain for a coarsest level left on the processes: with
`RedistributeCoarseLevels = false` (the program's default), a coarsest p-level, or a coarsening that cannot go further.
