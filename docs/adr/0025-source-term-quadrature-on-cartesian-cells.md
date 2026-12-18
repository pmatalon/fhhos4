# The source term on Cartesian cells: the Gauss rule exact for degree 2k+2

On the Cartesian cells (`CartesianShape`: the in-house `cart` meshes, GMSH's rectangles and hexahedra), the source term
$(f, \varphi)_T$ of the HHO diffusion problem is integrated by the tensor Gauss-Legendre rule exact for polynomials of
degree 2k+2, k the degree of the cell basis (k+2 points per direction), instead of the shape's rule for a
non-polynomial function, 20 points per direction (8000 per cell in 3D) (2026-12-18, the user).

The 20 points made the source term 87% of the assembly at k=1, 73% at k=2 (3D Cartesian, `PERFORMANCE.md`). With 2k+2, the papers' iteration counts and the 3 digits of the L2 errors they print stay the same, the convergence
orders too (`PERFORMANCE.md`, Done, 2026-12-18). It changes the right-hand side at the level of the quadrature error:
a change of the numerical method, which `PERFORMANCE.md` would make opt-in. The default instead, because every run on a
Cartesian mesh (the tests, the papers' runs) pays the 20 points, and the change of the results is below what the papers
report.

Only the source term: the boundary data (Dirichlet, Neumann), the L2 error and the other shapes (the quadrilaterals,
also integrated on the reference square) keep their rules.

## Considered Options

- The degree of the cell mass matrix, 2k (k+1 points per direction): at k=0 it is the midpoint rule, whose error is of
  the order of the discretization's: the L2 error grows by 23% (2D) to 38% (3D), at every h.
- An option, 20 points by default: the speedup only for those who ask for it, and the tests keep the slow path.
