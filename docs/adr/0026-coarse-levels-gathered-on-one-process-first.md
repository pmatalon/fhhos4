# The coarse levels on one process first

On several processes, the coarse levels of U-AMG are redistributed onto the process of rank 0 alone, in one step
(2026-12-30, the user): `fhhos4::Solver::RedistributeCoarseLevels` (program `-redistribute-coarse-levels`), off by
default. The first level with at most `CoarseLevelMinRowsPerProcess` rows per process, an h-level, is gathered there
(its cells' local matrices and blocks, their faces in global numbers, in rank order) instead of being the coarsest, and
that process coarsens it alone down to `CoarseMatrixMaxRows` rows with the code of one process, the other processes
waiting at each visit. The problem: each process aggregates its own cells (ADR-0011), so the coarsest matrix keeps some
25-30 rows per process, and its factorization and solves by MUMPS dominated the times at 1024 processes
(`PERFORMANCE.md`, 2026-12-30).

One process first because it is the smallest change: the gathered level is a level of one process, so the sequential
code runs from there (the flat passes, the smoothers, the coarse solver), with no collective call on a
sub-communicator; it is the last step of PETSc's GAMG. Its limit: gathering onto one process grows linearly with the
processes (Reisner et al.), since that process receives some `CoarseLevelMinRowsPerProcess` rows per process and runs
its levels at each visit. Several processes, in stages (each level on N / T processes, as GAMG does), would bound that
cost whatever the number of processes, at the price of all the distributed code of the levels on a sub-communicator: a
later step, if the measurements on the cluster need it.

## Considered Options

- Shrinking the coarsest matrix by the parameters (`CoarseLevelMinRowsPerProcess` smaller, MUMPS on more processes,
  `CoarseSolverMaxRowsPerProcess`; several threads per process): it still grows linearly with the processes; the wall
  moves, it doesn't go.
- Several processes from the start (sub-communicators, stage 2 of the design): about the same size again as the
  gather to one; after it, if needed.
- "Agglomeration" as the name: it already means the agglomeration of the cells of the coarsening; "redistribution" is
  Reisner et al.'s ("coarse-grid redistribution").

## Consequences

- With the V-cycle the iterations increase: the exact solve of the gathered level becomes a cycle over the levels under
  it (as many iterations as a hierarchy of the same depth on the processes). The K-cycle, the library's default, keeps
  them (+0-1). The program's default cycle is V.
- `CoarseLevelMinRowsPerProcess` decides where the gather happens (how many rows the process of rank 0 receives),
  `CoarseMatrixMaxRows` where it stops coarsening; `CoarseSolverMaxRowsPerProcess` is not used (ADR-0021, amended).
- Reproducible (ADR-0024): the gather in rank order, the renumbering on the process of rank 0 deterministic.
- Off by default until the cluster measures it; then the library's default if it pays (ADR-0008), the program's
  staying off (the papers' counts). One process: unchanged.

## Amended 2027-01-02: on by default in the library

The cluster measured it (the round of 2027-01-01 in `PERFORMANCE.md`), with the gathers in two hops (through the first
process of each node): against it off at the same `CoarseLevelMinRowsPerProcess` 20, setup x0.77-0.97 and solve
x0.84-0.98 from 256 to 1024 processes (times over times), the same iterations; with 8 threads per process x0.75-1.00 and
x0.81-1.00; on one node the same (setup x0.95-1.01, solve x0.83-1.03, 2026-12-31). So `RedistributeCoarseLevels` is
`true` by default in the library (the user); the program's `-redistribute-coarse-levels` stays 0 (ADR-0008: the
papers' counts). The limit stated above holds: the process 0's levels double with the processes (0.15-0.52 s of the
solve at 1024), not measured beyond 1024. A library user with the V-cycle on several processes gets more iterations
by default than before (Consequences).
