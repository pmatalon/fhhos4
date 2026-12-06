# Packaging and release

Read before a release or a change of the conda recipe, the release workflow or the CMake package. Version rules:
`CLAUDE.md` "Version". Open work: `.scratch/release/`.

## Release

Change the version in `project()`, commit, then push an annotated tag `vX.Y.Z` (the tags before 1.3.0 are
`Release_X.Y.Z`). The installations of `library/doc/` check out the latest tag (`git describe`): nothing to change
there, except at 1.6, the first release with the preconditioner for PETSc: `petsc.md` (which clones `master` until
then) then checks out the latest tag as `cpp.md` does, and its sentence about 1.6 is removed.
`.github/workflows/release.yml` checks the tag against the version, builds, runs `ctest`, the
installation and the library alone with 64-bit indices (`ENABLE_64BIT_INDEX=ON`) and the conda test client, the library
with MPI (`ENABLE_MPI`) and its tests on 1-4 processes (`MPI_np*`), and in parallel jobs the conda package with its
tests and the library alone on macOS (`library-macos`: both index types, each with the conda test client), then
creates the GitHub release "Release X.Y.Z" (notes: the message of the tag, which must not mention HArDCore3D). It pins
GMSH, Eigen, CGAL, the compiler, MPICH, MUMPS and rattler-build to the versions the tests were validated with: update
them with the local environment (envs `fhhos4` and `rattler`). After a change of
`release.yml` or of its pins, run it by hand on master (Actions > Release > Run workflow: no release) before pushing
the tag; otherwise push the tag directly. After the release, conda-forge's bot updates the feedstock; the Spack package
needs a PR to spack-packages (`spack checksum --add-to-package fhhos4 X.Y.Z`, then `spack install --test=root` and
`spack test run`).

## Conda package

The library alone (`conda/recipe/recipe.yaml`, rattler-build v1 recipe; `rattler-build build -r conda/recipe -c
conda-forge --experimental`, ~1 min; rattler-build is in the conda env `rattler`, not `fhhos4`).
- `ENABLE_PROGRAM=OFF`, LGPL (`license_file`: `COPYING.LESSER` and `COPYING`, the LGPL needs both). The program is not
  packaged: the name `fhhos4` is the library's, the clients install it.
- Three builds, conda-forge's convention for MPI packages (`variants.yaml`: `mpi`): `nompi` (the default: build number
  + 100, so conda prefers it), `mpich` and `openmpi` (`ENABLE_MPI`, MUMPS from `mumps-mpi`; MPI and MUMPS come in the
  run dependencies through their `run_exports`). The build string starts with `nompi_`, `mpi_mpich_` or
  `mpi_openmpi_`, which users select (`fhhos4=*=mpi_mpich_*`). `run_exports` also pins a client to the same build:
  `fhhos4::Solver` has members only with MPI, and `MPI_Comm` differs between MPICH and Open MPI.
- Run dependencies: Eigen >= 3.4 (ADR-0013) and the compiler's runtime (`libstdcxx`, `libgcc`; the overlinking warning
  on `libgomp` is normal on conda-forge). `run_exports` pinned to major.minor, the SOVERSION.
- Linux and macOS (`llvm-openmp` on osx: OpenMP with clang). conda-forge's CI builds and tests the package natively on
  linux-64, linux-aarch64, osx-64 and osx-arm64 (`conda-forge.yml`: `provider`). Not Windows: MSVC needs changes in the sources
  (`FHHOS4_API` is a GCC attribute, `reduction(min:...)` needs OpenMP 3.1, `__builtin_prefetch`).
- Its tests: `conda/recipe/test`, a CMake client (version, a solve on a lowest-order hybrid system), compiled as is,
  with `-march=native` (a client with other alignment settings than conda-forge's baseline) and with Eigen 3.4.
- The source is the clone (`path: ../..`, without the gitignored files). The version is read from `project()` with
  `load_from_file` (rattler-build `--experimental`). `variants.yaml`: local builds only (the feedstock has its own,
`mpi` alone, the versions from conda-forge's pinning); a local build makes the three builds (~5 min).

## conda-forge

The feedstock `conda-forge/fhhos4-feedstock` (its maintainer: the author) holds its own recipe: this one
with the version written out (no experimental feature there) and the archive of the release tag as source (url and
sha256; its bot updates them at each release). Both take the test client from the sources (`files: source:
conda/recipe/test/`): its changes reach conda-forge with the release; any other change of `recipe.yaml` goes to the
feedstock too, by a pull request from a fork (a branch pushed to the feedstock itself is built and uploaded).

The build number is computed (`build_base`, + 100 for `nompi`), which the bot cannot increment: its pull requests
replace the expression `build:` by a plain number (a migration, e.g. "Rebuild for mpich 5": `build: 1` for the three
builds, `nompi` no longer preferred). Before merging one, push to its branch the expression restored and `build_base`
set instead: + 1 for a rebuild of the same version, 0 for a new version.

## Spack

The library alone too, in Spack's builtin repository (`spack/spack-packages`,
`repos/spack_repo/builtin/packages/fhhos4/package.py`; PRs 7139, 7517), not in this repository. `CMakePackage`,
`ENABLE_PROGRAM=OFF`, `ENABLE_NATIVE_ARCH=OFF` (Spack sets the target's flags), `ENABLE_TESTS=OFF` (the default from
1.6; up to 1.5.0, with MPI, the tests need GoogleTest), `eigen@3.4:`. Variants: `openmp` (default on); from 1.5.0
(64-bit indices do not compile in 1.4.0)
`int64` (`ENABLE_64BIT_INDEX`), `mpi` (default on: `mpi`, `mumps+double+mpi`) and `mumps`, defined twice: always on
with `+mpi` (`conflicts("~mumps", when="+mpi")`), default off with `~mpi` (`mumps+double~mpi`). Its stand-alone test (`spack test run fhhos4`) builds and runs the conda test client
`conda/recipe/test`, cached from the sources: moving it changes the package too (per version).
