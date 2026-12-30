[← The fhhos4 library](../../README_library.md)

# PETSc

`fhhos4` is also a preconditioner of [PETSc](https://petsc.org), `-pc_type fhhos4`, for its Krylov methods on the
uncondensed system.

- [Installation](#installation)
  - [Loading in PETSc](#loading-in-petsc)
- [How to use](#how-to-use)
  - [The operator](#the-operator)
  - [The discretization](#the-discretization)
  - [The near null space](#the-near-null-space)
  - [Symmetric or not](#symmetric-or-not)
  - [The Krylov method](#the-krylov-method)
  - [Options](#options)
- Common to the three interfaces: [The system to give](system.md), [Several processes (MPI)](mpi.md),
  [Parameters](parameters.md)

## Installation

You'll need what the [C++ library](cpp.md#install-from-source) needs for distributed memory (MPI and MUMPS), and the
PETSc of your code (real scalars in double precision), built with the same MPI and found by `pkg-config` (its
`PETSc.pc`).

```bash
git clone https://github.com/pmatalon/fhhos4.git
cd fhhos4
git checkout $(git describe --tags --abbrev=0)    # the latest release
export PKG_CONFIG_PATH=$PETSC_DIR/$PETSC_ARCH/lib/pkgconfig:$PKG_CONFIG_PATH   # where PETSc.pc is
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DENABLE_PETSC_PC=ON -DENABLE_MPI=ON
cmake --build build
cmake --install build --prefix <prefix>    # lib/libfhhos4_petsc.so, lib/libfhhos4.so, include/fhhos4_petsc.h
```

Without installing, the preconditioner is `build/lib/libfhhos4_petsc.so`. With a PETSc built without MPI: no
`-DENABLE_MPI=ON` (nor MUMPS). The other build options: see [C++](cpp.md#install-from-source).

### Loading in PETSc

PETSc must load the library before `-pc_type fhhos4` can be used.
Two ways are possible:

- **On the command line**, without recompiling your code: add the PETSc option `-dll_append` with the path of the
  library (it also works in `PETSC_OPTIONS` or in the arguments of `petsc4py.init()`):

  ```bash
  ./my_code -dll_append <prefix>/lib/libfhhos4_petsc.so -pc_type fhhos4
  ```

- **In your code**: link to `fhhos4::petsc` (CMake: `target_link_libraries(my_code PRIVATE fhhos4::petsc)` after
  `find_package(fhhos4 REQUIRED)`, see [C++](cpp.md#link)), then register the preconditioner once, after
  `PetscInitialize()`:

  ```cpp
  #include <fhhos4_petsc.h>

  PetscCall(PetscInitialize(&argc, &argv, nullptr, nullptr));
  PetscCall(PetscDLLibraryRegister_fhhos4_petsc());
  ...
  PetscCall(PCSetType(pc, PCFHHOS4)); // or -pc_type fhhos4
  ```

## How to use

```bash
mpiexec -n 4 ./my_code -dll_append <prefix>/lib/libfhhos4_petsc.so -ksp_type fcg -pc_type fhhos4 \
    -pc_fhhos4_vector_components 1
```

Complete examples: 
- [`examples/petsc_preconditioner.cpp`](../../examples/petsc_preconditioner.cpp) (C++, linked to `fhhos4::petsc`)

- [`examples/petsc_preconditioner.py`](../../examples/petsc_preconditioner.py) (petsc4py, loading the library by `-dll_append`).

### The operator

The operator is the uncondensed system: its unknowns are the DoFs of the cells ($T$) and those of the faces ($F$).
fhhos4 must know which rows are which. Give the operator in one of two ways: as its four blocks, or as a monolithic
matrix with the list of its cell rows and face rows.

**1. A `MATNEST` of four AIJ blocks**, the cells first:

```math
A = \begin{pmatrix} A_{TT} & A_{TF} \\ A_{FT} & A_{FF} \end{pmatrix}
```

Assemble each block as usual (`MatSetValues()` of the local matrices of each cell, then `MatAssemblyEnd()`), then:

```c
Mat blocks[4] = { A_TT, A_TF, A_FT, A_FF };
PetscCall(MatCreateNest(PETSC_COMM_WORLD, 2, NULL, 2, NULL, blocks, &A));
```

**2. A monolithic matrix**: one AIJ matrix, the cells and faces in your own numbering (e.g. by node), with two index
sets: the rows of the cells and the rows of the faces. Give them to the preconditioner before `KSPSetUp()` or
`KSPSolve()`:

```c
IS cells, faces;
PetscCall(ISCreateGeneral(PETSC_COMM_WORLD, nCellRows, cellRows, PETSC_COPY_VALUES, &cells));
PetscCall(ISCreateGeneral(PETSC_COMM_WORLD, nFaceRows, faceRows, PETSC_COPY_VALUES, &faces));
PetscCall(PCFHHOS4SetIS(pc, cells, faces));
```

In petsc4py: `pc.compose("fhhos4_cells", cells)` and `pc.compose("fhhos4_faces", faces)`. The index sets
may leave out rows of the matrix that are not cell or face DoFs, e.g. the Dirichlet DoFs that `MatZeroRowsColumns()`
replaced by a row with 1 on the diagonal. On these rows, the preconditioner returns the residual unchanged, the exact
solve of such a row. They may also stay in the index sets: a face whose rows are all such rows belongs to no cell,
and the preconditioner leaves it out of its coarse levels (at degree 0, the zeros that `MatZeroRowsColumns()` stores
make it a face as the others).

**In both cases:**

- **The order of the DoFs**: cell by cell (all the DoFs of a cell, then those of the next one), and face by face. In the
  blocks of the `MATNEST`, it is the order of the rows; with a monolithic matrix, the order in which the index sets list
  the rows (`cellRows`, `faceRows`: global row numbers). Inside each cell and face, the DoFs follow your basis, which
  must meet the requirements of [Inputs](system.md#inputs) (hierarchical, a constant first function; several components
  interleaved).
- **On several processes**: each cell and each face belongs to one process, with all its DoFs, and a face to a
  process that owns one of its cells ([Several processes](mpi.md)). Each process gives its own rows (in the index
  sets: only its own).
- **The vectors**: those of `MatCreateVecs()` of the operator. With a `MATNEST`, they are nested vectors (`VECNEST`,
  the cells then the faces); plain vectors are accepted too.
- **Memory**: at the setup, the preconditioner reads your matrices in place where it can and keeps a copy of the others
  (on several processes: all the blocks but $A_{TT}$). With a monolithic matrix, it first extracts the four blocks
  (`MatCreateSubMatrix()`), and frees them at the end of the setup.

### The discretization

Give its options (the table below); or, to try the preconditioner, only
`-pc_fhhos4_vector_components` (`1` for a scalar unknown): the others are then inferred from the blocks, under the
assumptions of [Inputs](system.md#inputs), and an ambiguity names the option to give. With the dimension and the degrees
given, the space too is read from the blocks, unless P and Q have the same DoFs (e.g. at degree 0); P if the blocks
don't tell.

### The near null space

The near null space of the operator (no default), `MatSetNearNullSpace()`: the vectors of [Inputs](system.md#inputs), on
all the DoFs (a scalar unknown: the interpolation of 1 on your bases; a vector-valued one: of the constant of each
component; elasticity: the rigid body modes interpolated on your bases, orthonormalized as PETSc requires: any
basis of their span is accepted. Not `MatNullSpaceCreateRigidBody()`, whose vectors are nodal values).
At degree 0 on one component, it can be the constant vector (`MatNullSpaceCreate(comm, PETSC_TRUE, 0, NULL, ...)`).

### Symmetric or not

The symmetric setup if the operator is known to be symmetric
(`MatSetOption(A, MAT_SYMMETRIC, PETSC_TRUE)`, or `MAT_SPD`) or with `-pc_fhhos4_symmetric`, the non-symmetric one
otherwise: the coefficients are not tested. The rigid body rotations in the near null space need the symmetric
setup; the errors of the non-symmetric setup recall how to get it.

### The Krylov method

> [!IMPORTANT]
> Use a flexible Krylov method: `-ksp_type fcg` (for a symmetric matrix), `fgmres` or `gcr` (for a non-symmetric matrix). Since the default K-cycle is non-linear, non flexible methods like PETSc's default GMRES, or `cg` could cause divergence.

`-ksp_view` shows the setup. PETSc's FCG tests
the preconditioned residual by default, far from the true one on badly conditioned systems (elasticity of thin
structures): use `-ksp_norm_type unpreconditioned` for `-ksp_rtol` on $b - Ax$, as the library's own solve.

### Options

| Option | Default | Description |
|---|---|---|
| `-pc_fhhos4_vector_components <n>` | none: required if the dimension or a degree is not given; `1` otherwise | Number of components of the unknown, interleaved in each cell and face block (see [Inputs](system.md#inputs)): `1` for a scalar unknown (diffusion), the dimension for a vector-valued one (elasticity) |
| `-pc_fhhos4_dimension 2\|3` | inferred from the blocks | Dimension of the mesh |
| `-pc_fhhos4_face_degree <k>` | inferred from the blocks | Degree k $\geq 0$ of the polynomials on the faces |
| `-pc_fhhos4_cell_degree <l>` | inferred from the blocks | Degree of the polynomials in the cells: k - 1, k or k + 1 |
| `-pc_fhhos4_polynomial_space p\|q` | inferred from the blocks | Space of the cell and face bases: <ul><li>`p`: degree at most k</li><li>`q`: degree at most k in each variable (quadrilaterals, hexahedra)</li></ul> |
| `-pc_fhhos4_symmetric [true\|false]` | from the operator | `true`: the symmetric setup; `false`: the non-symmetric one (see [Symmetric or not](#symmetric-or-not)) |
| `-pc_fhhos4_cycle k\|v\|w` | `k` | Multigrid cycle: <ul><li>`k`: K-cycle, each coarse level solved by a Krylov method (FCG with the symmetric setup, GCR otherwise); non-linear: PETSc's Krylov method must be flexible</li><li>`v`: V-cycle</li><li>`w`: W-cycle</li></ul> |
| `-pc_fhhos4_cycles <n>` | `1` | Number of cycles in each application |
| `-pc_fhhos4_reproducibility none\|on-fixed-nthreads\|on-any-nthreads` | `none` | The same solution, bit for bit, from run to run (see [Parameters](parameters.md)): <ul><li>`none`: no guarantee, the fastest</li><li>`on-fixed-nthreads`: on the same number of threads per process</li><li>`on-any-nthreads`: whatever the number of threads</li></ul> Shown by `-ksp_view` when not `none` |
| `-pc_fhhos4_verbosity 0\|1\|2\|3` | `0` | fhhos4's printouts: <ul><li>`0`: silent</li><li>`1`: one line per setup and per application</li><li>`2`: also the iterations of each application</li><li>`3`: all messages, with the time of each phase of the setup and of the applications</li></ul> |
