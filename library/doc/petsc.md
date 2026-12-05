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

The preconditioner for PETSc comes with version 1.6, not released yet: until then, build it from `master`:

```bash
git clone --depth 1 https://github.com/pmatalon/fhhos4.git
cd fhhos4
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
    -pc_fhhos4_vector_components 1 -pc_fhhos4_dimension 3 -pc_fhhos4_face_degree 1 -pc_fhhos4_cell_degree 1
```

Complete examples, an HHO discretization of degree 1 or 2 assembled cell by cell, its interpolation of 1, and the
solve: [`examples/petsc_preconditioner.cpp`](../../examples/petsc_preconditioner.cpp) (C++, linked to `fhhos4::petsc`), and
[`examples/petsc_preconditioner.py`](../../examples/petsc_preconditioner.py) (petsc4py, loading the library by `-dll_append`).

### The operator

A `MATNEST` of 2 x 2 AIJ blocks `[[A_TT, A_TF], [A_FT, A_FF]]`, the cells first, assembled as usual
(`MatSetValues()` of the local matrices of each cell, `MatAssemblyEnd()`); or one AIJ matrix in your numbering, with
the rows of its cells and of its faces, `PCFHHOS4SetIS(pc, cells, faces)` before the setup (petsc4py:
`pc.compose("fhhos4_cells", cells)` and `pc.compose("fhhos4_faces", faces)`), listed cell by cell and face by face,
the DoFs of each in the order of [Inputs](system.md#inputs) (the components interleaved). The rows in neither index set (e.g.
Dirichlet DoFs eliminated by `MatZeroRowsColumns()`) get the identity. On several processes, each process owns the
DoFs of whole cells and faces (and gives its own rows in the index sets). The setup copies the blocks into the format
of the library (`MergeOffDiag()`, see [Other matrix formats](system.md#other-matrix-formats)) but $A_{TT}$, read in place; from
one AIJ matrix, it first extracts them (`MatCreateSubMatrix()`, freed after the setup). The vectors: plain
(`MatCreateVecs()` of the operator) or, with a MATNEST, nested (`VECNEST`, the cells then the faces).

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
otherwise.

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
| `-pc_fhhos4_verbosity 0\|1\|2` | `0` | fhhos4's printouts: <ul><li>`0`: silent</li><li>`1`: one line per setup and per application</li><li>`2`: all messages</li></ul> |

The other parameters keep the library's defaults.
