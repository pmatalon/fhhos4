# fhhos4

Solvers for hybrid discretizations of diffusion problems, centred on algebraic multigrid: a research program that
reproduces the papers, and a library that gives the multigrid to other codes.

## Discretization

**HHO** (Hybrid High-Order):
A discretization whose unknowns are polynomials on the cells and on the faces of the mesh.

**Cell unknowns**, **face unknowns**:
The coefficients of the polynomial of a cell, of a face, in its basis.
_Avoid_: element DoFs, facet DoFs, skeleton unknowns

**Face degree** (k), **cell degree** (l):
The polynomial degrees of the face and cell unknowns.
_Avoid_: order

**Polynomial space**:
The space the bases span: P (total degree) or Q (largest partial degree).

**Hierarchical basis**:
A basis whose first functions span the polynomials of lower degree, the constant first.

**Vector components**:
The scalar fields of a vector-valued unknown (e.g. the n components of a displacement). Each cell and face block holds
the scalar basis times each unit vector, interleaved by component: phi_i e_c is the DoF n i + c of the block.

**Interpolation of 1**:
The coefficient c of each cell and each face such that the constant function 1 = c phi_0, phi_0 being the first basis
function. Inside the multigrid, one coefficient per cell and per face; given to the library on all the DoFs (the other
coefficients zero), as its near null space.
_Avoid_: scaling, constant value

**Near null space**:
The functions that the operator almost cancels, which the multigrid must keep on its coarse levels, given to the
library interpolated on the bases of the cells and of the faces (one column per function, one row per DoF): the
function 1 (a scalar unknown), the constant of each component (a vector-valued one), the rigid body modes (elasticity).
_Avoid_: kernel (the null space of a singular matrix), near-kernel

**Rigid body modes**:
The displacements without deformation, the near null space of elasticity: the translations (the constants of the
components) and the rotations (of degree 1); 3 in 2D, 6 in 3D.

**Blocks**:
The four parts of the uncondensed system: `A_TT` (cell-cell, block-diagonal), `A_TF` (cell-face), `A_FT` (face-cell),
`A_FF` (face-face).

**Uncondensed system**:
The linear system on the cell and face unknowns, given by its blocks.
_Avoid_: interface 1, full system

**Monolithic matrix**:
The uncondensed system as a single matrix of all its cell and face unknowns, in the client's numbering, instead of its
four blocks.
_Avoid_: global matrix (ambiguous: also said of a distributed matrix), whole matrix

**Static condensation**:
The elimination of the cell unknowns, cell by cell, which leaves a system on the face unknowns.

**Condensed system**:
The system on the face unknowns that static condensation gives (the Schur complement).
_Avoid_: interface 2, global matrix, Schur system

**Boundary face**:
A face of a single cell that stays in the system (Neumann, Robin conditions). Dirichlet faces are not in the system.

**Dirichlet lifting**:
Moving the known Dirichlet values to the right-hand side; always the caller's job.

**Full Neumann problem**:
A pure Neumann problem: its system is singular, its solution defined up to a constant.

## Multigrid

**U-AMG**:
The uncondensed algebraic multigrid: an aggregation multigrid on the condensed system, built from the blocks of the
uncondensed system, whose coarse levels are again hybrid (cells and faces).
_Avoid_: UAMG, fhhos4_AMG

**Level**:
One operator of the multigrid hierarchy, with its smoother and its transfers to the next.

**p-level**:
A level on the same mesh with a lower face degree.

**h-level**:
A level on a coarser mesh, whose cells are aggregates.

**Aggregate**:
A set of cells of a level that becomes one cell of the next h-level.

**Coarsening pass**:
One pairwise aggregation of cells; an h-level results from several passes.
_Avoid_: round, sweep

**Coupling**:
The strength of the connection of two cells through a face, measured on the blocks, which drives the aggregation.

**Coarse face**:
A face of an h-level: the fine faces between two aggregates, collapsed into one (interface collapsing).

**Removed face**:
A fine face that is not part of any coarse face: interior to an aggregate, or a boundary face.

**Coarsening prolongation**:
The map from the coarse faces of a pass to its fine faces.

**Multigrid prolongation**:
The map from a level to the next finer one: the product of the coarsening prolongations of its passes.

**K-cycle**:
A multigrid cycle with Krylov iterations on the coarse levels, which makes the multigrid a non-linear preconditioner.

**Smoother**:
The iterative method applied on each level before and after the coarse correction.

**Downwind order**:
An order of the faces that follows the flow, used by the Gauss-Seidel sweeps of a non-symmetric system.

**Mixed precision**:
The multigrid levels stored and applied in single precision, the outer Krylov method in double.

## Parallelism

**Hybrid smoother**:
Gauss-Seidel within the rows of each thread, Jacobi between the threads.

**l1 Gauss-Seidel** (l1 smoother, Baker et al. 2011):
Gauss-Seidel whose rows coupled to other threads or processes (with which it is Jacobi) have their l1 term, theta
times the sum of the absolute values of these couplings, added to their diagonal, and times the old value to their
right-hand side.

**l1 block Gauss-Seidel** (`l1bgs`):
l1 Gauss-Seidel sequential within each process: the l1 terms on the rows coupled to other processes only. Its results
don't depend on the number of threads; the l1 hybrid one (`l1hbgs`) is it on one thread per process.

**Reproducibility mode**:
The reproducibility of the solution that the solver guarantees, the same solution bit for bit from run to run for a
fixed number of processes: none, for a fixed number of threads per process, or whatever the number of threads
(ADR-0024).

**Redistribution** (of the coarse levels):
On several processes, a level moved onto fewer processes, which go on coarsening it while the others wait at each
visit: onto the process of rank 0 (`RedistributeCoarseLevels`, ADR-0026), first onto processes of its node with
`RedistributeCoarseLevelsOnFirstNode`. Reisner et al.'s "coarse-grid redistribution".
_Avoid_: agglomeration (the cells' agglomeration of the coarsening)

**Owner**:
The process that holds a face's row in a distributed system: the smaller rank among its cells' processes.

**Ghost face**:
A face that a process uses without owning it.

**Global number**:
The number of a cell or face among those of all the processes: those of each process contiguous, in rank order.

**Local number**:
The number of a cell or face on a process: its own ones first, then its ghosts.

**Distributed matrix**:
A matrix split by rows among the processes: each holds the rows of its own cells or faces, its columns in local
numbers, with the global numbers of its ghosts. Its blocks or its monolithic matrix may each be distributed.
_Avoid_: global matrix (ambiguous: also said of a monolithic matrix)

**Diagonal part**, **off-diagonal part** (`Diag`, `Offd`):
The two parts of the rows of a process in a distributed matrix, as PETSc (MPIAIJ) and hypre (ParCSR) store them: the
columns of its own entities, and the others, compressed, with their global numbers. `MergeOffDiag()` merges them
into the local numbers.

## Project

**Program**:
The executable `fhhos4`: the research test bed, which reproduces the papers.

**Library**:
`libfhhos4`: U-AMG for other codes.
_Avoid_: fhhos4_AMG

**Client code**:
A code that calls the library: HArDCore3D, Disk++, NGSolve (through the adapter).
_Avoid_: binding

**Adapter**:
The NGSolve operator `UAMG(a)` that wraps the library, outside the repository.

**Papers' iteration counts**:
The iteration counts of `reproducibility/*.md`, which the tests check and the default options of the program must keep.
