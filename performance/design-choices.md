# U-AMG's design choices

Part of the log of `PERFORMANCE.md`: the measurements behind U-AMG's choices, moved from CLAUDE.md on 2026-10-26 as
they were written there (some repeat entries of `performance/done.md` in another form).

- **Condensation by cells, completed rows**: computing `A` in the pattern of `A_FF`, completed only where `A_FF` lacks
  couplings, vs all the rows completed: 1.3x (1 thread) to 1.8x (8 threads) slower when all are completed.
  HArDCore3D 32^3, k = 1 (285,696 face DoFs, 9.2 M non-zeros in `A`): setup from the blocks 0.71-0.80 s vs 0.38-0.50 s
  from `A` on 1 thread, 0.25-0.35 s vs 0.17-0.29 s on 8; same solve. The products of a row of `A_FT W` gathered per
  cell (2026-10-24): the former scattered accumulation cost 3 ns per multiply-add, 2.3x slower. What remains (24^3
  hexahedra k = 2, 1 thread: 0.07 s constructor, 0.2 s values pass, 0.1 s transpose vs 0.15-0.2 s for a client's local
  Schur complements) is memory traffic; reordering the rows, prefetching, register blocking: no gain
  (`build/bench_cond/`).
- **Boundary faces, collapsed (`-uamg-bfc`) / removed** (2026-10-24, `build/bench_neumann/`): program 2D cart and tri
  equal or +1; HArDCore3D Cartesian equal, Tetgen tetrahedra +10..+17% (k=0 44 / 38), Voronoi +1..+2 (once 28 / 20);
  Disk++ (structured meshes) equal or -1..-2. HArDCore3D pure Neumann through the former condensed interface + the
  client's pin: errors = BiCGSTAB.
- **Full Neumann test case** (`-tc fullneumann`, 2D): fine at the default tolerance up to n=32 (`fcguamg` =
  `fcglibuamg`), but `fcglibuamg` erratic beyond (tri n=64 k=2: 198 iterations vs 21 for `fcguamg`; with
  `-coarse-solver lu`, not converged, L2 error 0.22), `fcguamg` unaffected by luck of the rounding.
  With the kernel handling (`SingularMatrix`, 2026-10-27, `build/bench_lib/neumann/`): tri k=2 n=64 21 iterations
  through the library (198 before), = `fcguamg`; n=128 21 (default tolerance). At tolerance 1e-12, before the
  projection of the cycle's output, the library's true residual grew from 3.7e-12 (x1.5 per iteration: the kernel
  component of the iterates) and the solve stopped at 200 iterations (n=128); with it, a plateau at 1.3e-12 (146
  iterations; 28 at 1e-11), the attainable accuracy of the true residual there (the program's FCG follows its
  recurrence residual: 30), both at the L2 error of the direct solver. n=64 at 1e-11: the same iterations in the
  program and the library (tri k=0/1/2: 27/21/28, cart k=0/1: 23/15; `mg` 11/16/20, 12/10). The toy system of
  `UAMGLibrary.SingularMatrix` (n=64, pure Neumann): NaN residual without it. On 1 to 4 processes (`build-mpi`, tri
  GMSH n=64 k=2, 1e-11, `-smoothers` default bgs,rbgs): 28 iterations, L2 error 3.31e-10 = direct, through the library
  (before: refused, the program condensed the full Neumann system itself) and the program. The toy system distributed
  (`DistributedLibrary.SingularMatrix`, n=60): Reconstruction 18 on one process, 19 on 2 and 4, 15 on 3;
  HarmonicExtension 14 on one and 3, 18-19 on 2 and 4 (the regular system: 18-19).
- **HArDCore3D pure Neumann** (`hho-diffusion -b N -c 1 2`, 4 threads, 2026-10-27, `build/bench_lib/clients_1027/neumann/`):
  fhhos4 (1e-12) vs HArDCore3D's BiCGSTAB (DoF 0 pinned): gcube16 k0/1/2, k1l0: 24/17/26/20 vs 183/295/370/302 iterations;
  tet4 k0/1/2: 39/53/66 vs 258/396/526; voro10 k1: 20 vs 282. Its discrete Neumann data are incompatible (relative
  component along the kernel: gcube k0 3.9e-4, k1 1.9e-7, k2 < 1e-10; tet4 k0 7.9e-3, k1 6.1e-5): fhhos4 projects, the
  pin puts it on one equation, so the errors differ where it is large (gcube k0 L2 0.0044 vs 0.022, tet4 k0 0.043 vs
  0.35; tet4 k1 0.0108 vs 0.0097, energy equal) and are equal where it is not (gcube k2: 0.00142038 both).
- **Disk++ pure Neumann** (`poisson_solver`, all boundaries Neumann, u = exp(x) sin(pi x) sin(pi y) [sin(pi z)], 1e-10,
  4 threads, 2026-10-30, `~/code/diskpp/build/bench/logs_neumann_1030/`; its direct solver has no pure Neumann
  treatment, so against the Dirichlet problem of the same u): iterations Neumann / Dirichlet, triangles level 4 k0/1/2
  2/18/21 vs 2/18/21, quadrangles k1 11 vs 11, hexagons k1 14 vs 9, tetrahedra level 2 k0/1/2 2/29/42 vs 2/25/33.
  Energy errors of the same order as the Dirichlet ones (triangles k2 2.92e-4 vs 2.86e-4, tetrahedra k2 2.55e-2 vs
  2.09e-2), and of order k+1 under refinement (triangles level 4 -> 5: k1 ratio 3.98, k2 7.98; tetrahedra level 2 ->
  3, k1: 4.08). Relative component of the data along the kernel removed: triangles k0 7.9e-5, k1 6.7e-8; tetrahedra
  k0 1.6e-3, k1 2.0e-4, k2 2.1e-6.
- **Disk++ vector Laplacian** (`vector_laplacian -s fhhos4`: `VectorComponents = Dimension`, the library's defaults,
  1e-10, the default threads, on AC, 2026-10-31, `~/code/diskpp/build/bench_vector/`; structured meshes of the unit square,
  n^2 squares of 2 triangles, and of the unit cube, n^3 cubes of 6 tetrahedra; the app's u, Dirichlet everywhere): the
  L2 errors of its direct solver (sequential MUMPS on the condensed system) to the printed digits, of order k+2
  (triangles k1: ratios 8.1-8.3, k2: 15.8-16.0). Iterations, triangles n=16/32/64/128: k0 17/18/25/23, k1 17/18/18/18, k2 19/20/20/21; tetrahedra
  n=4/8/12/16: k0 15/22/25/26, k1 22/26/27/28, k2 29/33/35 (n=16 k=2 not run: memory). Disk++'s solver time (setup and
  solve) and peak RSS against the direct solver: triangles n=64 k2 0.20 s / 281 MB vs 0.27 s / 413 MB; tetrahedra n=8
  k1 0.25 s / 268 MB vs 1.00 s / 796 MB, k2 0.99 s / 1.04 GB vs 4.78 s / 2.13 GB.
- **Disk++ linear elasticity, translations only** (`linear_elasticity -s fhhos4`: `VectorComponents = Dimension`, the
  coarse levels without the rotations, the library's defaults, 1e-10, at most 200 iterations, the default threads,
  2026-11-14, `~/code/diskpp/build/bench_vector/logs_elast/before_1114.txt`; mu = 1; the meshes of the vector
  Laplacian above, and beams [0,8]x[0,1] (triangles) and [0,4]x[0,1]^2 (tetrahedra), n elements per unit length; the
  L2 errors, or the norm of the solution on the beams, of its direct solver to the printed digits). The baseline
  before the rigid body modes on the coarse levels. Iterations:
  - Dirichlet everywhere (the app's u), lambda = 1: triangles n=16/32/64/128 k1 30/33/34/36, k2 31/34/36 (n=128 not
    run); tetrahedra n=4/8 k1 29/34, k2 35/40. Disk++'s solver time (setup and solve): triangles n=64 k1 0.27 s, k2
    0.35 s; tetrahedra n=8 k1 0.33 s, k2 1.13 s.
  - Dirichlet everywhere, lambda = 1000: triangles n=16 k1 192, all the others not converged; tetrahedra n=4 k1 133,
    k2 135, n=8 not converged.
  - Beam clamped at x = 0, free elsewhere, under its weight, lambda = 1: not converged on any mesh (triangles n=8/16/32,
    tetrahedra n=2/4, k1 and k2; relative residual 7e-10 on triangles n=8 k1, 4e-10 on tetrahedra n=2 k1).
  - Degree 1 kept on all the h-levels (no p-level; a temporary switch in the library, removed; the same day,
    `logs_elast/hp_h_*`), still translations only, k1, against the lines above: no better. Dirichlet, lambda = 1:
    triangles n=16/32/64 36/55/62 (30/33/34), tetrahedra n=4/8 26/42 (29/34), slower (tetrahedra n=8: 0.60 s vs
    0.33 s). Beam: not converged, but tetrahedra n=2 (114). lambda = 1000, triangles n=32: not converged.
  - With the rigid body modes in the near null space (`linear_elasticity -r`: the rotations about the origin,
    2026-11-14, the library's implementation, its levels in double precision; `logs_elast/after/times_double_1114.txt`,
    best of 3, the default threads, on AC). Iterations and time of the setup + the solve, translations only -> with
    the rotations (x: the time ratio, below 1 = faster with the rotations; -: not converged in 200 iterations).
    - Beam, triangles, to 1e-6: k1 n=16 155 -> 21 (0.40 s -> 0.19 s, x0.47), n=32 120 -> 21 (1.31 -> 0.77, x0.59),
      n=64 145 -> 23 (5.86 -> 3.81, x0.65); k2 n=16 110 -> 17 (0.46 -> 0.26, x0.56), n=32 138 -> 17 (2.12 -> 1.15,
      x0.54). The iterations no longer grow with n.
    - Beam, tetrahedra n=4, to 1e-8: k1 178 -> 34 (0.77 s -> 0.65 s, x0.85), k2 - -> 33 (2.28 s without converging
      -> 1.77 s).
    - Dirichlet everywhere, lambda = 1, to 1e-8: fewer iterations but slower. Triangles n=64: k1 28 -> 21 (0.19 s ->
      0.38 s, x2.0), k2 29 -> 15 (0.28 -> 0.52, x1.9); tetrahedra n=8: k1 28 -> 22 (0.26 -> 0.98, x3.7), k2 32 -> 21
      (0.92 -> 2.54, x2.8).
    - Why slower per unknown: the setup costs 3.5 to 6 times more (the copies of the blocks in the other bases,
      triangles n=64 k1 0.047 s -> 0.18 s, tetrahedra n=8 k1 0.076 -> 0.48), and an iteration about 2 (2D) to 3.4
      (3D) times more: 3 or 6 DoFs per face on the h-levels instead of 2 or 3, in double precision, and the Krylov
      method recomputes A x (no residual from the cycle).
    - Single precision on the levels (the first implementation, as the prototype): the beam of triangles n=64 k1
      diverges (relative residual 185 after 200 iterations; 23 iterations in double), and n=32 k1 takes 37 iterations
      instead of 21. The true residual on the 2D beams stalls around 1e-7 to 1e-9 with or without the rotations, in
      double too (n=32 k1: 4.9e-8 after 200 iterations): hence 1e-6 above; not investigated (conditioning of the
      beam?). The counts "to 1e-8" of the prototype read FCG's recurrence residual, 8 times below the true one at
      the recomputation: discarded.
  - Larger problems, against Disk++'s direct solver (sequential MUMPS LU on the condensed system; 2026-11-15, one
    run each, 8 threads, on AC, runs killed under 4 GB of available memory, about 5 GB of RSS: "killed";
    `build/bench_vector/run_large.sh`, `logs_elast/large/summary.txt`). Disk++'s solver time (setup and solve) and
    peak RSS of the whole run: MUMPS / translations only (iterations) / with the rotations (iterations); x: the time
    ratio against MUMPS, below 1 = faster than MUMPS.
    - Beam, triangles, to 1e-6: n=64 k1 (395k unknowns) 1.78 s, 1.1 GB / 6.94 s (145), 0.95 GB, x3.9 / 4.41 s (23),
      1.5 GB, x2.5; n=64 k2 (593k) 3.14 s, 2.3 GB / 10.3 s (157), 2.2 GB, x3.3 / 6.80 s (18), 3.5 GB, x2.2; n=128 k1
      (1.58M) 7.91 s, 4.5 GB / 24.0 s (135), 3.7 GB, x3.0 / 19.6 s (25), 5.8 GB, x2.5.
    - Beam, tetrahedra, to 1e-8: n=8 k1 (230k) 5.01 s, 2.6 GB / 7.62 s (188), 1.1 GB, x1.5 / 7.83 s (34), 2.1 GB,
      x1.6; n=8 k2 (461k) killed / 18.4 s (193), 4.5 GB / killed; n=12 k1 (767k) killed / 24.3 s (188), 3.8 GB /
      killed.
    - Dirichlet everywhere, lambda = 1, to 1e-8: triangles n=128 k1 (196k) 0.84 s, 0.76 GB / 1.01 s (30), 0.48 GB,
      x1.2 / 2.35 s (21), 0.77 GB, x2.8; k2 (293k) 1.92 s, 1.2 GB / 2.01 s (32), 1.1 GB, x1.05 / 3.57 s (16), 1.8 GB,
      x1.9; tetrahedra n=12 k1 (179k) 5.19 s, 2.3 GB / 1.51 s (29), 0.91 GB, x0.29 / 5.35 s (23), 1.7 GB, x1.03;
      n=12 k2 (358k) killed / 4.41 s (34), 3.6 GB / killed; n=16 k1 (429k) killed / 3.22 s (30), 2.2 GB / 11.6 s
      (23), 3.9 GB.
    - Reading: in 2D MUMPS wins everywhere at these sizes (as on diffusion). In 3D with the translations only,
      fhhos4 wins on Dirichlet (x0.29, 2.5 times less memory) and runs where MUMPS no longer fits. With the
      rotations, the iterations stay flat (23-25 in 2D, 34 in 3D) but the setup dominates (triangles n=128 k1: 9.9 s
      of setup for 9.75 s of solve; 3.8 s of setup with the translations only) and the memory is 1.5 to 1.8 times
      that of the translations only: the copies of the blocks in the other bases (ADR-0003's exception) are the
      first thing to remove.
  - Without the copies (2026-11-15: the blocks read in place, the levels of degree >= 1 in the given bases, the
    functions as the prolongation of the last p-level; the same runs, with the rotations only,
    `logs_elast/large_nocopy/summary.txt`). Disk++'s solver time, peak RSS (iterations), with the copies -> without
    (x: the time ratio, below 1 = faster without the copies).
    - Beam, triangles, to 1e-6: n=64 k1 4.41 s, 1.5 GB (23) -> 3.13 s, 1.1 GB (24), x0.71; n=64 k2 6.80 s, 3.5 GB
      (18) -> 4.11 s, 2.3 GB (18), x0.60; n=128 k1 19.6 s, 5.8 GB (25) -> 13.5 s, 4.3 GB (25), x0.69.
    - Beam, tetrahedra, to 1e-8: n=8 k1 7.83 s, 2.1 GB (34) -> 5.56 s, 1.5 GB (34), x0.71; n=8 k2 killed -> 11.0 s,
      4.7 GB (33); n=12 k1 killed -> 20.5 s, 4.8 GB (35).
    - Dirichlet everywhere, to 1e-8: triangles n=128 k1 2.35 s, 0.77 GB (21) -> 1.52 s, 0.57 GB (21), x0.65; k2
      3.57 s, 1.8 GB (16) -> 2.11 s, 1.2 GB (16), x0.59; tetrahedra n=12 k1 5.35 s, 1.7 GB (23) -> 3.06 s, 1.2 GB
      (23), x0.57; n=12 k2 killed -> 6.04 s, 3.8 GB (20); n=16 k1 11.6 s, 3.9 GB (23) -> 7.53 s, 2.8 GB (23), x0.65.
    - The library's setup (`Verbosity` 1): triangles n=128 k1 beam 2.65 s (9.9 s with the copies), n=64 k1 0.60 s,
      k2 1.01 s; tetrahedra n=8 k1 0.83 s, n=12 k1 3.49 s. The iterations are those of the copies (within 1). The
      memory is that of the translations only plus 5 to 30% (the levels in double precision, 3 or 6 DoFs per face
      on the h-levels). Against MUMPS (time ratio, above 1 = slower than MUMPS): the beam of tetrahedra
      n=8 k1 x1.1 (5.01 s), the two others run where MUMPS is killed; the 2D beams still lose (n=128 k1: x1.7).
    - Where the time of an iteration goes (2026-11-15, the two largest beams at k1, the solve time / the iterations;
      translations only with the levels in single precision, the same in double (`MixedPrecision` false,
      `logs_elast/precision_single|double`), with the rotations (double)): triangles n=128 0.145 s / 0.222 s /
      0.352 s; tetrahedra n=12 0.110 s / 0.191 s / 0.418 s. Double precision costs x1.5 (2D) to x1.7 (3D) per
      iteration at the same levels; the rest of the gap, 0.13 s (2D) and 0.23 s (3D), more than half of the
      iteration in 3D, comes with the levels of the functions (3 or 6 DoFs per face instead of 2 or 3). Not
      profiled by level. Single precision on the levels of degree >= 1 alone would save at most the first part,
      about 0.08 s per iteration: x0.78 (2D), x0.81 (3D) on the solve.
    - Done (2026-11-15, `logs_elast/large_mixed`, one run each at `Verbosity` 2): single precision on the levels of
      degree >= 1, double on those of the functions. Less than that bound. Disk++'s solver time, all levels in
      double -> mixed (x: the time ratio, below 1 = faster mixed), the iterations unchanged (within 1). Beams:
      triangles n=64 k1 3.13 -> 2.86 s (x0.91), k2 4.11 -> 3.73 (x0.91), n=128 k1 13.5 -> 13.4 (x0.99); tetrahedra
      n=8 k1 5.56 -> 5.01 (x0.90), k2 11.0 -> 9.30 (x0.85), n=12 k1 20.5 -> 18.7 (x0.91). Dirichlet: triangles n=128
      k1 1.52 -> 1.39 (x0.92), k2 2.11 -> 1.91 (x0.90); tetrahedra n=12 k1 3.06 -> 2.79 (x0.91), k2 6.04 -> 5.66
      (x0.94), n=16 k1 7.53 -> 6.73 (x0.89). Peak RSS 1 to 3% higher (the operator of the finest level in single
      precision, beside the matrix in double). The beams that single precision on all the levels broke converge:
      triangles n=64 k1 24 iterations (diverged), n=32 k1 21 (37).
    - By level (2026-11-15, the setup logs at `Verbosity` 2, `logs_elast/large_mixed` and `levels_constants`).
      Non-zeros of the levels in millions, finest first. Beam of tetrahedra n=12 k1: translations only 47.1, 5.2,
      3.2, 0.92, 0.19, 0.02; with the rotations 47.1, 20.9, 13.0, 3.6, 0.78, 0.09. Beam of triangles n=128 k1:
      31.5, 7.9, 2.0, 0.32, 0.06 and 31.5, 17.7, 4.2, 0.83, 0.13. The first aggregation divides the faces by 3.9
      (3D) but the non-zeros by 1.6 only (the stencil densifies), on both paths; the K-cycle visits a level up to
      twice per visit of the finer one: its work is bounded only if the non-zeros decrease by more than 2. The
      model non-zeros x visits x bytes gives the rotations 4.0 (3D) and 2.6 (2D) times the cost of the translations
      per iteration; measured 3.8 and 2.4. In 3D with the rotations: the finest level about 15% of the bytes moved,
      the level of the functions 26%, the first h-level 32%, the second 18%.
    - Prototype (2026-11-15, temporary switch `FHHOS4_PROTOTYPE_KCYCLE`, `Multigrid::KrylovForKCycle()`, not a
      parameter; `logs_elast/kcycle/summary.txt`, one run each): one inner iteration of the K-cycle instead of up
      to two on the levels with less than R times fewer non-zeros than the finer level (R = 2 or 3), or on the
      level under the finest ("first"). The library's solve time and (iterations): today / first / R=2 / R=3.
      - With the rotations: beam of triangles n=128 k1 8.37 s (24) / 5.71 (25) / 5.51 (25) / 5.65 (25); beam of
        tetrahedra n=12 k1 12.8 (35) / 8.06 (36) / 9.74 (35) / 6.95 (39); Dirichlet tetrahedra n=16 k1 4.03 (23) /
        2.52 (25) / 3.32 (23) / 2.50 (27). R=2: x0.66, x0.76, x0.82; R=3: x0.68, x0.54, x0.62.
      - Constants only (Dirichlet elasticity): tetrahedra n=16 k1 1.64 s (30) / 1.61 (36) / 1.56 (31) / 1.54 (31);
        triangles n=128 k1 0.55 (30) / 0.57 (39) / 0.62 (30) / 0.59 (30): "first" costs iterations, R within the
        noise of sub-second runs.
      - Diffusion, the program (`-s fcguamg -smoothers bgs`, `build/kcycle`): iterations today / R=2 / R=3: Cube-tet
        n=16 k0 26/26/26, k1 33/33/33, n=8 k2 32/32/32; Square-tri n=256 k0 23/23/27, n=128 k1 16/16/17; the work
        (MFlops) and the times within 2%, but Square-tri k0 at R=3 (-8% of work, 4 more iterations, no time gain).
        There the second inner iteration is seldom run (the first one reduces the residual by 4).
    - Implemented (2026-11-15): `KCycleMinimumOperatorReduction` (library default 2; program
      `-kcycle-min-reduction`, default 0), on the bytes of the values only (no indices: independent of the storage),
      the levels decided at the setup, which skip the residual update and its norms (not measurable). The
      elasticity runs below again (`logs_elast/kcycle_final`): the same iterations and times (5.62, 5.69 s (25);
      6.83, 6.74 (39); 2.63, 2.47 (27); constants 1.56, 1.54 (31); 0.61, 0.61 (30)). The reductions that trigger it:
      1.13 (level of the functions) and 1.61 on the beam of tetrahedra, 1.93 with the constants on tetrahedra, 1.75
      and 1.73 on the program's Cube-tet n=32 k0 and k1 (24 -> 25, 26 -> 27 iterations). A level just under the
      threshold can cost more: the toy system of `UAMGLibrary.VectorComponents` (two face functions not coupled,
      the level of degree 0 1.14 times smaller than the finest) takes 13-14 iterations instead of 8-9.
    - The measurements before it, with the prototype of the same rule on the bytes of the operators (the values, and
      one index per non-zero in CSR), R = 2 (`FHHOS4_PROTOTYPE_KCYCLE=b2`, removed; 2026-11-15, plugged in, 8 threads, today / rule interleaved, twice;
      a counter per level tells where the rule stops the inner iterations). Solve times, (iterations); ratios
      rule / today, below 1 = faster.
      - Elasticity with the rotations (`logs_elast/kcycle_bytes`): beam of triangles n=128 k1 9.11, 8.51 s (24) ->
        5.61, 5.75 (25): x0.64; beam of tetrahedra n=12 k1 13.2, 12.9 (35) -> 6.82, 6.74 (39): x0.52; Dirichlet
        tetrahedra n=16 k1 3.97, 3.87 (23) -> 2.58, 2.49 (27): x0.65. The rule stops the level of the functions
        (in double under the finest in single precision) and, in 3D, the first aggregated level: what R = 3 did on
        the non-zeros.
      - Constants only: tetrahedra n=16 k1 1.63, 1.74 (30) -> 1.66, 1.54 (31) (the first aggregated level);
        triangles n=128 k1 0.59, 0.61 -> 0.59, 0.68 (30): the rule never applies.
      - HArDCore3D (`build/kcycle2`, `run.sh hardcore3d`): diffusion `-c 1 2` (gcube 32^3 k1, k2, 48^3 k1,
        tetrahedra cube.6 k1, Voronoi voro-16 k1) and convection-diffusion `1 2 3 0`, `1 1 5 0` (gcube 32^3 and
        48^3 k0, k1, cube.6 k1, voro-16 k1): the rule never applies (every level more than twice smaller in bytes),
        the same iterations, the times within the spread of the two runs (48^3 k1: diffusion 1.58, 1.60 -> 1.66,
        1.59 s; `1 2 3 0` 2.39, 2.43 -> 2.31, 2.39 s; `1 1 5 0` 0.81, 0.85 -> 0.80, 0.91 s).
      - The program, diffusion (`-s fcguamg`, default smoothers, `run.sh program`): Square-tri n=256 k1 0.79, 0.74
        -> 0.80, 0.77 s (14); n=128 k3 0.32, 0.32 -> 0.30, 0.31 (8); n=512 k0 1.40, 1.39 -> 1.39, 1.40 (22);
        Square-cart n=256 k1 0.29, 0.30 -> 0.30, 0.31 (10); Cube-tet n=32 k0 0.52, 0.53 (24) -> 0.50, 0.51 (25);
        n=16 k2 0.98, 0.96 -> 0.97, 0.92 (32); n=32 k1 2.91, 2.69 (26) -> 2.94, 2.82 (27); Cube-cart n=32 k1 0.27,
        0.26 -> 0.26, 0.25 (9); n=64 k0 0.91, 0.91 -> 0.93, 0.89 (15). One more iteration on the two largest
        Cube-tet cases, no time gained or lost beyond the spread.
- **Disk++ linear elasticity, pure traction** (`linear_elasticity -s fhhos4 -t`: the traction of the manufactured
  solution on the whole boundary, no Dirichlet face, `SingularMatrix` with the rigid body modes; against `-r`, the
  same solution imposed on the whole boundary, the same modes in the near null space; 2026-11-16, the library's
  defaults, 1e-10, one run each, the default threads; `~/code/diskpp/build/bench_vector/logs_elast/traction_summary.txt`;
  lambda = mu = 1). Iterations Dirichlet / pure traction (Disk++'s solver time: setup and solve), L2 errors (pure
  traction: after the removal of the rigid motion, its L2 projection on the modes):
  - Triangles n=16/32/64/128: k1 24/26, 26/27, 27/27, 27/29 (n=128: 1.13 s / 1.30 s, x1.15); k2 18/21, 18/21, 19/21,
    19/not converged (21 since the compatibility condition, below). L2 errors within 10% of Dirichlet's, the same
    rates (k1 n=128 3.62e-6 / 3.67e-6, k2 1.320e-8 / 1.324e-8).
  - Tetrahedra n=4/8/12/16: k1 23/35, 29/38, 32/39, 34/40 (n=16: 5.85 s / 7.91 s, x1.35; 3.0 GB of RSS); k2 n=4/8/12
    25/36, 27/35, 26/35 (n=12: 6.34 s / 8.27 s, x1.30; 4.2 GB). L2 errors 3 to 30% above Dirichlet's (the most on the
    coarsest mesh: k1 n=16 1.06e-3 / 1.14e-3, k2 n=12 1.22e-4 / 1.27e-4).
  - The iterations are flat in h, 2-3 above Dirichlet in 2D, 6-12 in 3D. The right-hand side's component along the
    modes removed by the library (quadrature of the traction): at most 8e-7 relative (tetrahedra n=12 k1).
  - Triangles n=128 k2 stalled (before 2026-11-17): the true residual 2.3e-10 from iteration 21 on, 200 iterations
    (10.4 s), the L2 error that of Dirichlet. With a V-cycle (`FHHOS4_TEST_VCYCLE`, a PROTOTYPE switch of the app) 43
    iterations to 8.7e-11 (Dirichlet: 44); one level (`FHHOS4_TEST_COARSE`, the Cholesky of the condensed matrix
    pinned on the modes) 4.5e-12, the attainable accuracy (eps |A| |x| / |b| = 2.5e-12). Not the cause: the single
    precision (2.29e-10 with all the levels in double), the cycle's A e of the unprojected e, the kernel (|A q| / |A| =
    1.6e-15 on the orthonormalized modes).
  - The cause (2026-11-17): the kernel component of the outer residual, the rounding of A x (eps |A| |x|, constant as
    the residual decreases), sent down the levels. Its share of the residual restricted into the level of the
    functions: 2e-16 at the first iteration, x30 every 3 iterations (the rate of the residual), 3e-3 from the 20th (5e-2
    two levels below); the same with all the levels in double. Fixed by the compatibility condition (the right-hand
    side of each cycle and the restricted residuals of the levels in double projected onto Im(A), `docs/uamg.md`): 21
    iterations to 7.1e-11 (2.34 s; Dirichlet 19, 1.92 s on 2026-11-16), and 26 iterations to 9.8e-13 at the tolerance
    1e-12. Each part alone fixed it in a prototype (the right-hand side of the cycle; the restricted residuals; or the
    iterates of the levels in double projected after the post-smoothing instead), with the same iterations on the
    table; recomputing the K-cycle's A c after a projection changed nothing. Elsewhere the same iterations (triangles
    n=128 k1 29 -> 28) and L2 errors; the 3D gap to Dirichlet unchanged (another cause). Triangles k3 (a p-level of
    degree 1 in single precision, with inner K-cycle iterations): Dirichlet / before / after, n=64 15/19/19, n=128
    16/23/19. The scalar pure Neumann: Disk++'s `poisson_solver` (the 11 runs of `build/bench/logs_neumann_1030`,
    rerun with the library before and after) the same iterations and L2 errors, the residuals within rounding; the
    program's `-tc fullneumann -mesh tri -k 2 -n 128 -s fcglibuamg` reached 1e-12 in 23 iterations before the fix, in
    double and with `-uamg-mixed` (no floor). Logs: `logs_elast/final_traction_summary.txt`.
- **`PCoarsening::ToZero`** vs Minus2 (FCG, 2026-10-19; `bgs,rbgs` / `bcheb4`): Square-tri n=64 k=3 10 -> 19 / 14 -> 27,
  k=4 9 -> 21 / 14 -> 30, k=5 7 -> 23 / 11 -> 32; Cube-tet n=8 k=3 29 -> 37 / 50 -> 60.
- **Interpolation of 1**: without the rescaling of the constant modes, L2-orthonormal bases slow U-AMG down (Cube-tet
  n=16, k=0: 44 iterations instead of 26) or make it fail (graded meshes).
- **`HarmonicExtensionOrInject`** vs P_F: setup -3..-21% (1 thread), -2..-9% (8 threads), iterations within 1-2 mostly
  (up to +6 on Heterog1e8 n=256, -3 elsewhere); with ones for the cells, 0-4 more iterations at k=0 (P_F: up to x2.3).
- **Transfers by the prolongations of the passes**: with `-hp-cs h` at k=2, setup -32..-43%, transfers -26..-29%.
- **Non-symmetric couplings**: the couplings of the rows of the matrix (as AGMG's strong couplings) cost 20% more
  iterations than the averaged traces on HArDCore3D's diffusion-dominated convection-diffusion at k = 0, more without
  the downwind order. HArDCore3D convection-dominated 32^3, k = 1: 16 iterations, 4 with the downwind order.
- **Hybrid block Gauss-Seidel** (non-symmetric default on several threads): 0-6 more iterations than the block
  Gauss-Seidel with FCG (a few more with BiCGSTAB), but faster on 8 threads: 15-20% at k = 0, 35-45% at k = 1, 2
  (HArDCore3D cubes and Voronoi); BiCGSTAB or the multigrid alone 2-45% (earlier, non-deterministic version). GCR,
  HArDCore3D diffusion-dominated convection-diffusion 48^3, k = 1: 27 iterations on 4 threads (26 on 1), solve 3.3-3.5 s
  instead of 5.8 s.
- **Chebyshev smoothers**: faster than `hbgs` on 8 threads in the program (up to 2x on GMSH tetrahedra at k >= 1) and in
  Disk++ (1.1-2x at k >= 1), a tie in HArDCore3D (up to 1.2x on Voronoi meshes), slower on 1 thread.
- **Inverse diagonal blocks** in the Chebyshev smoother: solve -3..-17% per iteration, the same iterations; in the
  other block smoothers, program with `bgs,rbgs`: solve x0.87-0.88, the papers' iteration counts unchanged.
- **FCG near the attainable accuracy** (~1e-11 relative on Disk++'s 2D systems at k = 2): the recurrence drifts (8e-13
  for a true 1.4e-11).

