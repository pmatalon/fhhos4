#include <getopt.h>
#include <chrono>
#include <regex>
#include "fhhos4_version.h"
#include "Program.h"
#include "ProgramArgumentsDefaults.h"
#include "Solver/FixedPoint/BlockDiagonalSolver.h"
#include "Solver/FixedPoint/BlockChebyshev.h"
#include "Solver/FixedPoint/BlockGaussSeidel.h"
#include "Solver/Multigrid/SmootherFactory.h"
#include "Utils/FileSystem.h"
#include "Utils/Communicator.h"
using namespace std;


void print_usage() {
	cout << "Arguments:" << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << "                          Problem definition                          " << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << endl;
	cout << "-pb CODE" << endl;
	cout << "      Problem, i.e. to equation to discretize:" << endl;
	cout << "            diff              - Diffusion" << endl;
	cout << "            bihar             - Bi-harmonic (mixed BC)" << endl;
	cout << "            bihardd           - Bi-harmonic (Dirichlet BC on both Laplacian problems)" << endl;
	cout << endl;
	cout << "-geo CODE" << endl;
	cout << "      Geometry: in-house test cases, or imported from GMSH." << endl;
	cout << "            segment           - Unit segment (1D)" << endl;
	cout << "            square            - Unit square" << endl;
	cout << "            square4quadrants  - Unit square divided into 4 quadrants" << endl;
	cout << "            L_shape           - L-shape" << endl;
	cout << "            cube              - Unit cube" << endl;
	cout << "            <file>            - GMSH .geo or .msh file" << endl;
	cout << "                                Use relative or absolute path, or simply the file name if the file is stored in the meshes directory" << endl;
	cout << "                                (data/meshes in the sources, share/fhhos4/meshes in the installation, $FHHOS4_DATA_DIR/meshes if set)" << endl;
	cout << endl;
	cout << "-tc CODE" << endl;
	cout << "      Test case code. By default, it is defined as the geometry." << endl;
	cout << "      The test case defines the parameters of the problem (source function, diffusion field, boundary conditions...)." << endl;
	cout << "      By default, the test case's code is the same as the geometry." << endl;
	cout << "      When the geometry given is a GMSH file, a test case with same code as the file name should be defined in the source code. Alternatively, you can use" << endl;
	cout << "               default - discontinuous source function, homogeneous Dirichlet conditions" << endl;
	cout << "      Additional specific test cases:" << endl;
	cout << "               heterog - ('segment' geometry only) heterogeneous diffusion-specific analytical solution" << endl;
	cout << "               kellogg - ('square4quadrants' geometry only) heterogeneous diffusion-specific analytical solution (known benchmark)" << endl;
	cout << endl;
	cout << "-source CODE" << endl;
	cout << "      Code allowing to change the default source function defined in the diffusion test case." << endl;
	cout << "      For some, it also determines the analytical solution in the homogeneous isotropic case so that the L2 error can be computed." << endl;
	cout << "      The following test cases are predefined and available for the simple geometries listed in the -geo argument." << endl;
	cout << "               sine    - the source function and the analytical solution are a sine functions" << endl;
	cout << "               poly    - the source function is constant, the analytical solution is a polynomial of total degree 2*d" << endl;
	cout << "               zero    - the source function and the analytical solution are 0" << endl;
	cout << "               one     - the source function is 0, the analytical solution is 1" << endl;
	cout << "               x       - the source function is 0, the analytical solution is x" << endl;
	cout << endl;
	cout << "-bc CODE" << endl;
	cout << "      Boundary conditions, according to what the selected test case allows." << endl;
	cout << "            d          - Dirichlet (default)" << endl;
	cout << "            m          - Mixed Neumann-Dirichlet" << endl;
	cout << "            <other>    - Test case-specific boundary conditions" << endl;
	cout << endl;
	cout << "-heterog NUM" << endl;
	cout << "      Heterogeneity ratio for the diffusion problem." << endl;
	cout << "      Has an effect only if multiple physical parts are defined in the geometry." << endl;
	cout << "      Ex:       1             - homogeneous diffusion (default)" << endl;
	cout << "                0 < NUM < 1   - to be used with -tc heterog" << endl;
	cout << "                1e4           - allows to set the order of magnitude of the ratio" << endl;
	cout << endl;
	cout << "-aniso NUM" << endl;
	cout << "      Anisotropy ratio for the diffusion problem (valid across the whole domain)." << endl;
	cout << "      Example: 1e4" << endl;
	cout << endl;
	cout << "-aniso-angle NUM" << endl;
	cout << "      Anisotropy angle for the diffusion problem (valid across the whole domain), expressed in degrees." << endl;
	cout << "      Example: 45" << endl;
	cout << endl;
	cout << "-normalder" << endl;
	cout << "      Computes the L^2-error of the normal derivative on the boundary." << endl;
	cout << endl;
	cout << "-sch CODE" << endl;
	cout << "      Solution scheme for the bi-harmonic problem." << endl;
	cout << "            f   - Falk (1978)" << endl;
	cout << "            g   - Ciarlet & Glowinski (1974), Glowinski & Pironneau (1978)" << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << "                                  Mesh                                " << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << endl;
	cout << "-mesh CODE" << endl;
	cout << "      Type of mesh (default: unstructured simplicial)." << endl;
	cout << "            cart      - Cartesian" << endl;
	cout << "            stri      - Structured triangular" << endl;
	cout << "            tri       - Unstructured triangular" << endl;
	cout << "            quad      - Unstructured quadrilateral (see also argument -stretch)" << endl;
	cout << "            stetra    - Structured tetrahedral (embedded in a Cartesian mesh)" << endl;
	cout << "            tetra     - Unstructured tetrahedral" << endl;
	cout << "            poly      - Polygonal (by aggregation of an initial mesh, see -polymesh-init)." << endl;
	cout << "                        See also -polymesh-fcs and -polymesh-bfc." << endl;
	cout << endl;
	cout << "-mesher CODE" << endl;
	cout << "      Mesher used: in-house or imported file from GMSH." << endl;
	cout << "            inhouse   - in-house (default for geometries 'segment', 'square', 'cube')" << endl;
	cout << "            gmsh      - GMSH (default for imported files)" << endl;
	cout << endl;
	cout << "-n NUM" << endl;
	cout << "      Number of subdivisions in each cartesian dimension of the unit square/cube (default: 16)." << endl;
	cout << "      If used in conjonction with -ny or -nz, then the value is used for -nx." << endl;
	cout << endl;
	cout << "-nx NUM" << endl;
	cout << "      Number of subdivisions in the x dimension of the unit square/cube (default: 16)." << endl;
	cout << endl;
	cout << "-ny NUM" << endl;
	cout << "      Number of subdivisions in the y dimension of the unit square/cube (default: same as -n or -nx). Used only for the meshes 'cart', 'tri', 'quad'." << endl;
	cout << endl;
	cout << "-nz NUM" << endl;
	cout << "      Number of subdivisions in the z dimension of the unit square/cube (default: same as -n or -nx). Used only for the meshes 'cart', 'tri', 'quad'." << endl;
	cout << endl;
	cout << "-stretch NUM" << endl;
	cout << "      0 <= NUM < 1   stretching factor of the quadrilateral element used in the 'quad' mesh of the 'inhouse' mesher." << endl;
	cout << "      0 yields square elements. Default is 0.5: the top right corner is moved to the right 0.5 times the element's width." << endl;
	cout << endl;
	cout << "-polymesh-init CODE" << endl;
	cout << "      Initial mesh for the construction of the polygonal mesh (default: cart)." << endl;
	cout << "-polymesh-fcs CODE" << endl;
	cout << "      Face coarsening for the construction of the polygonal mesh (default: c)." << endl;
	cout << "              c   - Collapse interfaces made of multiple faces" << endl;
	cout << "              n   - None (fine faces are kept unchanged)" << endl;
	cout << endl;
	cout << "-polymesh-bfc CODE" << endl;
	cout << "      Face collapsing method used at the domain boundaries or physical parts boundaries, for the construction of the polygonal mesh." << endl;
	cout << "              d   - Disabled" << endl;
	cout << "              c   - Collinear only" << endl;
	cout << "              p   - By pairs" << endl;
	cout << "              m   - Maximum" << endl;
	cout << endl;
	cout << "-polymesh-n-pass NUM" << endl;
	cout << "      Number of aggregation passes to perform to build the polygonal mesh (default: 1)." << endl;
	cout << endl;
	cout << "-fc-coplanar-tol NUM" << endl;
	cout << "      Tolerance to consider that two faces are coplanar during the face collapsing process (default: 1e-12)." << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << "                             Discretization                           " << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << endl;
	cout << "-discr CODE" << endl;
	cout << "      Discretization method (default: hho)." << endl;
	cout << "               hho    - Hybrid High-Order" << endl;
	cout << "               dg     - Discontinuous Galerkin (Symmetric Interior Penalty)" << endl;
	cout << "               fem    - continuous piecewise linear Finite Element Method" << endl;
	cout << endl;
	cout << "-stab CODE" << endl;
	cout << "      Stabilization term (only used in HHO)." << endl;
	cout << "               hho    - HHO stabilization term" << endl;
	cout << "               hdg    - HDG stabilization term" << endl;
	cout << endl;
	cout << "-bihar-stab CODE" << endl;
	cout << "      Stabilization term for the biharmonic problem (only used in HHO)." << endl;
	cout << "               hho    - HHO stabilization term" << endl;
	cout << "               hdg    - HDG stabilization term (default)" << endl;
	cout << endl;
	cout << "-e-basis CODE" << endl;
	cout << "      Polynomial basis for the elements." << endl;
	cout << "               monomials" << endl;
	cout << "               legendre" << endl;
	cout << "               nlegendre (normalized Legendre)" << endl;
	cout << "               bernstein" << endl;
	cout << "               hemker" << endl;
	cout << "               lagrange (nodal basis)" << endl;
	cout << endl;
	cout << "-f-basis CODE" << endl;
	cout << "      Polynomial basis for the faces. Same values as for -e-basis." << endl;
	cout << endl;
	cout << "-e-ogb NUM" << endl;
	cout << "      Orthogonalization of the local bases against each element. Default: 1." << endl;
	cout << "               0 - no orthogonalization" << endl;
	cout << "               1 - orthogonalization, without normalization" << endl;
	cout << "               2 - double orthogonalization, without normalization" << endl;
	cout << "               3 - orthonormalization" << endl;
	cout << "               4 - orthonormalization with double orthogonalization" << endl;
	cout << endl;
	cout << "-f-ogb NUM" << endl;
	cout << "      Orthogonalization of the local bases against each face. Same value as -e-ogb." << endl;
	cout << endl;
	cout << "-p NUM" << endl;
	cout << "      Polynomial degree of approximation (default: 1). In HHO, k = p-1." << endl;
	cout << endl;
	cout << "-k NUM" << endl;
	cout << "      Polynomial degree on the faces for the HHO scheme. Note that setting this parameter does the same as setting p (p = k+1)." << endl;
	cout << endl;
	cout << "-kc {-1,0,1}" << endl;
	cout << "      Polynomial degree in the cells for the HHO scheme, compared to the degree in the faces." << endl;
	cout << "      The degree in the cells is k + kc, kc in {-1,0,1} (default: 0)." << endl;
	cout << endl;
	cout << "-poly-space CODE" << endl;
	cout << "      Polynomial space." << endl;
	cout << "               p - space P (default)" << endl;
	cout << "               q - space Q of tensor polynomials (when d=2 or 3). HHO: diffusion on Cartesian meshes," << endl;
	cout << "                   -kc 0 or -1; the reconstruction in Q^(k+kc) + P^(k+1)" << endl;
	cout << endl;
	cout << "-pen NUM" << endl;
	cout << "      Penalization coefficient in DG (default: -1 = automatic)." << endl;
	cout << endl;
	cout << "-no-static-cond" << endl;
	cout << "      Disables the static condensation in HHO." << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << "                             Linear solver                            " << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << endl;
	cout << "-s CODE" << endl;
	cout << "      Linear solver for the solution of the system." << endl;
	cout << "      If a preconditioner is used, this corresponds to the outer iteration (CG for instance)." << endl;
	cout << "      The preconditioner is defined using argument -prec." << endl;
	cout << "      - Direct methods:" << endl;
	cout << "              lu            - LU factorization (Eigen library; on several processes: MUMPS's, distributed)" << endl;
	cout << "              ch            - Cholesky factorization (Eigen library; on several processes: MUMPS's LDL^T, distributed)" << endl;
	cout << "              mumpslu       - LU factorization (MUMPS: compiled with ENABLE_MUMPS or ENABLE_MPI)" << endl;
	cout << "              mumpsch       - LDL^T factorization of a symmetric positive definite matrix (MUMPS)" << endl;
	cout << "      - Fixed-point iterative methods:" << endl;
	cout << "              [b]j          - [Block] Jacobi. Use argument -relax to change the relaxation parameter." << endl;
	cout << "              [b]j23        - [Block] Jacobi with 2/3 as relaxation parameter." << endl;
	cout << "              [r|s][b]gs    - [Reverse|Symmetric][Block] Gauss-Seidel" << endl;
	cout << "              [r|s][b]sor   - [Reverse|Symmetric][Block] SOR. Use argument -relax to change the relaxation parameter." << endl;
	cout << "        For the block solvers, the block size is set to the number of DOFs per cell (DG) or face (HHO)." << endl;
	cout << "      - Krylov methods:" << endl;
	cout << "              cg            - Conjugate Gradient" << endl;
	cout << "              eigencg       - Conjugate Gradient (Eigen library) with diagonal preconditioner" << endl;
	cout << "              fcg           - Flexible Conjugate Gradient (truncation-restart: FCG(1))" << endl;
	cout << "              gcr           - Generalized Conjugate Residual, restarted: GCR(10) (Notay's economical version, flexible," << endl;
	cout << "                              for non-symmetric matrices). Its K-cycle iterates with GCR." << endl;
	cout << "              bicgstab      - BiCGSTAB (Eigen library) with diagonal preconditioner" << endl;
	cout << "        'cg', 'fcg' and 'gcr' can be suffixed with another solver to use it as a preconditioner. Ex: fcgmg" << endl;
	cout << "      - Multigrid methods:" << endl;
	cout << "              agmg          - Yvan Notay's AGMG solver" << endl;
	cout << "              mg            - Custom multigrid for HHO" << endl;
	cout << "              p_mg          - p-Multigrid to be used on top of mg" << endl;
	cout << "              uamg          - Uncondensed AMG (for hybrid discretizations with static condensation)" << endl;
	cout << "              libuamg       - uamg called through the library fhhos4 (library/), as by an external code." << endl;
	cout << "                              Only the parameters of fhhos4::Solver apply (see library/include/fhhos4.h)." << endl;
	cout << "                              The program gives it the uncondensed system: the library condenses it and computes" << endl;
	cout << "                              the cell unknowns; for a full Neumann problem and the exports of the linear system" << endl;
	cout << "                              and of the algebraic error, the program condenses the right-hand side and the" << endl;
	cout << "                              library solves the condensed system (Solve(b, x))." << endl;
	cout << "                              'fcglibuamg' ('gcrlibuamg') uses the FCG (GCR) of the library (as fcguamg, gcruamg)." << endl;
	cout << "              aggregamg     - In-house implementation of AGMG, without the outer Krylov iteration. Meant to be used with K-cycle and with FCG." << endl;
	cout << "              hoaggregamg   - Algebraic p-multigrid on top of aggregamg" << endl;
	cout << endl; 
	cout << "-prec CODE" << endl;
	cout << "      Preconditioner." << endl;
	cout << "      Must be used in conjonction with an outer solver defined by the argument -s ('-s cg', '-s fcg' or '-s gcr' only)." << endl;
	cout << "      The possible preconditioners are the same as for -s." << endl;
	cout << endl;
	cout << "-initial-guess CODE" << endl;
	cout << "      Initial guess for the iterative solvers." << endl;
	cout << "              0        - zero vector (default)" << endl;
	cout << "              1        - all ones vector" << endl;
	cout << "              rand     - random" << endl;
	cout << "              smooth   - initial guess which generates a smooth error w.r.t. the multigrid prolongation" << endl;
	cout << endl;
	cout << "-stop CODE" << endl;
	cout << "      Stopping criterion (if the solver is iterative)." << endl;
	cout << "              tol      - tolerance on the residual norm (see -tol to set the value)" << endl;
	cout << "              stag     - stagnation of the residual (see -stag to set the value)" << endl;
	cout << endl;
	cout << "-tol NUM" << endl;
	cout << "      Tolerance for the normalized residual (default: 1e-8)." << endl;
	cout << endl;
	cout << "-tol2 NUM" << endl;
	cout << "      Tolerance for the second solver (default: same as -tol)." << endl;
	cout << endl;
	cout << "-stag NUM" << endl;
	cout << "      Stagnation coefficent for the asymptotic convergence rate (default: 0.90)." << endl;
	cout << endl;
	cout << "-max-iter NUM" << endl;
	cout << "      Maximum number of iterations for the iterative solver (default: 200)." << endl;
	cout << endl;
	cout << "-relax NUM" << endl;
	cout << "      Relaxation parameter used for Jacobi, Gauss-Seidel, SOR and their derived versions (default: 1)." << endl;
	cout << endl;
	cout << "-block-size NUM" << endl;
	cout << "      Forces a block size for the block verions of Jacobi, Gauss-Seidel, SOR." << endl;
	cout << "      By default, the value is adapted to the space dimension and the polynomial order of the discretization." << endl;
	cout << endl;
	cout << "-diag-block-solve CODE" << endl;
	cout << "      How the block versions of Jacobi, Gauss-Seidel, SOR solve the systems with the diagonal blocks, as smoothers" << endl;
	cout << "      and in the block Jacobi smoothing of the prolongations of U-AMG. By default, the smoothers multiply by the" << endl;
	cout << "      inverses, the prolongations use the LU factorizations. The Chebyshev smoothers always use the inverses." << endl;
	cout << "              lu  - solve with the LU factorizations of the blocks, computed in the setup." << endl;
	cout << "              inv - multiplication by the inverses of the blocks, computed in the setup." << endl;
	cout << "                    Faster, but less accurate if the blocks are ill-conditioned." << endl;
	cout << endl;
	cout << "-cheb-ratio NUM" << endl;
	cout << "      Ratio lambdaMax/lambdaMin of the interval of the Chebyshev smoothers of the 1st kind (cheb, bcheb). Default: 10." << endl;
	cout << endl;
	cout << "-gs-l1 NUM" << endl;
	cout << "      theta of the l1 Gauss-Seidel smoothers (l1bgs, l1rbgs, l1hbgs, l1hrbgs) on the rows coupled to other threads (hybrid sweeps)" << endl;
	cout << "      or processes, with which they are Jacobi: theta sum_j |a_ij| over these couplings added to the diagonal (and" << endl;
	cout << "      theta sum_j |a_ij| x_i to the right-hand side). From 1/2, convergent whatever the parts (symmetric matrix). No" << endl;
	cout << "      effect on one thread and one process; the library (-s *libuamg) keeps its default. Default: 0.5." << endl;
	cout << endl;
	cout << "-restart NUM" << endl;
	cout << "      Iteration period to restart the algorithm (bihar-cg), or the library's Restart (-s libuamg: the directions stored" << endl;
	cout << "      by FCG and GCR). Use 0 to disable (bihar-cg), or for the library's default." << endl;
	cout << endl;
	cout << "-iter-l2" << endl;
	cout << "      Computes the L2-error at each iteration of the solver (when the solution is known)." << endl;
	cout << endl;
	cout << "-bihar-solver CODE" << endl;
	cout << "      Iterative solver for the bi-harmonic problem." << endl;
	cout << "              cg       - Conjugate Gradient" << endl;
	cout << "              fcg      - Flexible Conjugate Gradient" << endl;
	cout << "              gd       - Gradient Descent" << endl;
	cout << endl;
	cout << "-bihar-prec CODE" << endl;
	cout << "      Preconditioner for the CG of the bi-harmonic problem." << endl;
	cout << "              no       - NO preconditioner" << endl;
	cout << "              j        - Jacobi (explicitly computes the matrix)" << endl;
	cout << "              bj       - Block Jacobi (explicitly computes the matrix)" << endl;
	cout << "              s        - Single face neighbourhood (see also -nbh-depth)" << endl;
	cout << "              ds       - Diagonal part of 's'" << endl;
	cout << "              p        - face Patch neighbourhood (see also -patch-size and -nbh-depth)" << endl;
	cout << "              dp       - Diagonal part of 'p'" << endl;
	cout << endl;
	cout << endl;
	cout << "-bihar-prec-solver CODE" << endl;
	cout << "      Linear solver for the preconditioning matrix given by '-bihar-prec [s|p]'. Default: bicgstab." << endl;
	cout << endl;
	cout << "-bihar-prec-solver-tol NUM" << endl;
	cout << "      Tolerance for the the -bihar-prec-solver. Set to 0 to use the tolerance of the solver." << endl;
	cout << endl;
	cout << "-bihar-prec-solver-max-iter NUM" << endl;
	cout << "      Max iterations for the the -bihar-prec-solver (default: 1000)." << endl;
	cout << endl;
	cout << "-bihar-reconstruct-bry {0|1}" << endl;
	cout << "      Reconstruct higher-order boundary during the iterative process of the bi-harmonic problem." << endl;
	cout << endl;
	cout << "-nbh-depth NUM" << endl;
	cout << "      Depth of the neighbourhood for the preconditioners '-bihar-prec [s|p]' and 'd[s|p]'." << endl;
	cout << endl;
	cout << "-patch-size NUM" << endl;
	cout << "      Controls the size of the boundary face patch for the preconditioners '-bihar-prec p' and 'dp'." << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << "                                 Multigrid                            " << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << endl;
	cout << "-cycle (V|W|K),NUM,NUM[,+-*NUM]" << endl;
	cout << "      Multigrid cycle." << endl;
	cout << "      Examples: \"V,1,0\", \"W,1,1\", \"K,1,1\"." << endl;
	cout << "      The third number defines the value of which the number of smoothing iterations is increased or decreased at each coarse level," << endl;
	cout << "      according to the arithmetic operation ('+', '-' or '*') that preceeds it." << endl;
	cout << "      Example: \"V,1,1,+1\" performs (1,1) smoothing steps at the finer level, then (2,2) on the next one, then (3,3), etc." << endl;
	cout << "      The K-cycle is usually meant to be used as a preconditioner for a Flexible Conjugate Gradient (or GCR)." << endl;
	cout << "      It iterates on the coarse levels with FCG, or with GCR under -s gcr." << endl;
	cout << "      Example: \"-s fgcmg -cycle K,1,1\"." << endl;
	cout << endl;
	cout << "-w NUM" << endl;
	cout << "      Number of loops in the multigrid cycle." << endl;
	cout << "               1     - V-cycle (default)" << endl;
	cout << "              >1     - W-cycle" << endl;
	cout << endl;
	cout << "-l NUM" << endl;
	cout << "      Number of multigrid levels." << endl;
	cout << "              0     - (default) automatic coarsening until the matrix dimension reaches 100 or less" << endl;
	cout << "              other - fixed number of levels" << endl;
	cout << endl;
	cout << "-coarse-size NUM" << endl;
	cout << "      Matrix size limit below which the automatic coarsening stops and a direct solver is used (default: 1000)." << endl;
	cout << "      On several processes: the rows of all of them." << endl;
	cout << endl;
	cout << "-coarse-level-min-rows-per-proc NUM" << endl;
	cout << "      On several processes, the automatic coarsening also stops when the matrix has at most NUM rows per process on" << endl;
	cout << "      average (0: only -coarse-size). Default: 50." << endl;
	cout << endl;
	cout << "-coarse-solver-max-rows-per-proc NUM" << endl;
	cout << "      On several processes, MUMPS (the coarse solver) runs on as few processes as keep at most NUM rows of the" << endl;
	cout << "      coarsest matrix on each, each gathering the rows of a group of consecutive processes (0: on all the" << endl;
	cout << "      processes). Default: 20000 (one process up to 20000 rows)." << endl;
	cout << endl;
	cout << "-redistribute-coarse-levels {0|1}" << endl;
	cout << "      On several processes (U-AMG), 1: the level that would be the coarsest (-coarse-size," << endl;
	cout << "      -coarse-level-min-rows-per-proc), if an h-level, is gathered on the process 0, and that process coarsens it" << endl;
	cout << "      alone down to -coarse-size rows (the coarse solver of one process: -coarse-solver-max-rows-per-proc unused); at" << endl;
	cout << "      each visit of that level, the other processes send it their residual and wait for its correction. The same" << endl;
	cout << "      iterations with the K-cycle (+0-1), more with the V-cycle (the gathered level's exact solve becomes a cycle over" << endl;
	cout << "      the levels under it). Default: 0." << endl;
	cout << endl;
	cout << "-redistribute-coarse-levels-on-first-node {0|1}" << endl;
	cout << "      With -redistribute-coarse-levels 1, on several nodes, 1: the level it gathers goes first onto the first" << endl;
	cout << "      processes of the node of the process 0, one per node, if it would still be coarsened on that many processes;" << endl;
	cout << "      they coarsen it further together, all their exchanges within that node, down to the gather onto the process 0." << endl;
	cout << "      Iterations slightly different from -redistribute-coarse-levels 1 alone, results that depend on the mapping of" << endl;
	cout << "      the processes onto the nodes; on one node, the same. Default: 0." << endl;
	cout << endl;
	cout << "-g {0|1}" << endl;
	cout << "      Coarse grid operator for the multigrid." << endl;
	cout << "              0    - discretized operator (default)" << endl;
	cout << "              1    - Galerkin operator" << endl;
	cout << endl;
	cout << "-smoothers CODE[,CODE]" << endl;
	cout << "      Pre-smoother,post-smoother: \"bgs,rbgs\" for example." << endl;
	cout << "      If only the pre-smoother is chosen, the post-smoother is its adjoint, which makes the cycle symmetric: the other direction" << endl;
	cout << "      for Gauss-Seidel and SOR (\"rbgs\" after \"bgs\", \"bgs\" after \"rbgs\"...), the pre-smoother itself if it is symmetric" << endl;
	cout << "      (Jacobi, symmetric Gauss-Seidel, Chebyshev). For the alternating ones, it depends on the number of smoothing steps:" << endl;
	cout << "      if the pre-smoother is \"ags\", the post-smoother will also be \"ags\" if the number of smoothing steps is even, or \"rags\" if odd." << endl;
	cout << "      Default: \"bcheb4\" for U-AMG on a symmetric matrix (the library's: its results don't depend on the numbers of threads" << endl;
	cout << "      and processes), with the cycle K,2,2 if -cycle is not given; \"l1hbgs\" with -uamg-nonsym (\"l1bgs\" with" << endl;
	cout << "      -reproducibility on-any-nthreads); \"bgs\" for the other multigrids." << endl;
	cout << "              j     - Jacobi" << endl;
	cout << "              gs    - Gauss-Seidel" << endl;
	cout << "              rgs   - Reverse Gauss-Seidel" << endl;
	cout << "              sgs   - Symmetric Gauss-Seidel (forward then backward)" << endl;
	cout << "              ags   - Alternating Gauss-Seidel (starting with forward)" << endl;
	cout << "              rags  - Reverse Alternating Gauss-Seidel (starting with backward)" << endl;
	cout << "              bj    - Block Jacobi: the block size is set to the number of DOFs per face" << endl;
	cout << "              bj23  - Block Jacobi with a damping factor of 2/3" << endl;
	cout << "              bgs   - Block Gauss-Seidel: the block size is set to the number of DOFs per face" << endl;
	cout << "              rbgs  - Reverse Block Gauss-Seidel" << endl;
	cout << "              sbgs  - Symmetric Block Gauss-Seidel (forward then backward)" << endl;
	cout << "              abgs  - Alternating Block Gauss-Seidel (starting with forward)" << endl;
	cout << "              rabgs - Reverse Alternating Block Gauss-Seidel (starting with backward)" << endl;
	cout << "              l1bgs - l1 Block Gauss-Seidel: 'bgs', the rows coupled to other processes in l1 Gauss-Seidel (-gs-l1):" << endl;
	cout << "                      convergent whatever the partition, its results independent of the number of threads. Default of" << endl;
	cout << "                      -uamg-nonsym with -reproducibility on-any-nthreads" << endl;
	cout << "              l1rbgs - l1 Reverse Block Gauss-Seidel" << endl;
	cout << "              hbgs  - Hybrid Block Gauss-Seidel (parallelization of 'bgs')" << endl;
	cout << "              hrbgs - Hybrid Reverse Block Gauss-Seidel (parallelization of 'rbgs')" << endl;
	cout << "              l1hbgs - l1 Hybrid Block Gauss-Seidel: 'hbgs', the rows coupled to other threads or processes in l1" << endl;
	cout << "                      Gauss-Seidel (-gs-l1): convergent whatever the parts. Default of -uamg-nonsym (but with" << endl;
	cout << "                      -reproducibility on-any-nthreads: its results depend on the number of threads)" << endl;
	cout << "              l1hrbgs - l1 Hybrid Reverse Block Gauss-Seidel" << endl;
	cout << "              cheb  - Chebyshev (1st kind) preconditioned by Jacobi: polynomial in D^-1 A, whose degree is the number of" << endl;
	cout << "                      smoothing iterations (one product by A each), minimal on [lambdaMax/ratio, lambdaMax] (-cheb-ratio)." << endl;
	cout << "                      lambdaMax (of D^-1 A) is estimated by 10 Lanczos iterations in the setup, times 1.1." << endl;
	cout << "                      Parallel, and its results don't depend on the number of threads. Symmetric positive definite matrices." << endl;
	cout << "              bcheb - Block Chebyshev (1st kind): the same, preconditioned by block Jacobi (one block per face)" << endl;
	cout << "              cheb4 - Chebyshev of the 4th kind (Lottes 2023): minimizes sqrt(lambda/lambdaMax) |p(lambda)| on [0, lambdaMax]," << endl;
	cout << "                      no lower bound to choose" << endl;
	cout << "              bcheb4- Block Chebyshev of the 4th kind" << endl;
	cout << endl;
	cout << "-hp-cs CODE" << endl;
	cout << "      hp-coarsening strategy to build the coarse levels in the case of high-order." << endl;
	cout << "      Default: h, except for uamg with k >= 1: p_h." << endl;
	cout << "              h    - h only" << endl;
	cout << "              p    - p only" << endl;
	cout << "              p_h  - p, then h" << endl;
	cout << "              h_p  - h, then p" << endl;
	cout << "              hp_h - simultaneous hp, then h" << endl;
	cout << "              hp_p - simultaneous hp, then p" << endl;
	cout << "              p_hp - p, then simultaneous hp" << endl;
	cout << "              alt  - alternation of p and h, starting with p" << endl;
	cout << endl;
	cout << "-cs CODE" << endl;
	cout << "      Mesh coarsening strategy." << endl;
	cout << "      'mg':" << endl;
	cout << "              s    - Standard coarsening (only for structured meshes built by the in-house mesher)" << endl;
	cout << "              r    - Fine meshes obtained by structured refinement of the coarse mesh using GMSH's splitting method" << endl;
	cout << "              b    - Fine meshes obtained by Bey's tetrahedral refinements of coarse meshes" << endl;
	cout << "              m    - Independant remeshing by GMSH with double the mesh size (non-nested!)" << endl;
	cout << "              n    - Agglomeration coarsening (agglomerate all face neighbours)" << endl;
	cout << "              mn   - Multiple agglomeration coarsening (use -coarsening-factor)" << endl;
	cout << "              dpa  - Double pairwise aggregation" << endl;
	cout << "              mpa  - Multiple pairwise aggregation (use -coarsening-factor)" << endl;
	cout << "              vr   - (Experimental) Agglomeration coarsening by vertex removal" << endl;
	cout << "              mcf  - (Experimental) agglomeration coarsening by most collinear/coplanar faces" << endl;
	cout << "              cc   - (Experimental) agglomeration coarsening by closest center" << endl;
	cout << "              clf  - (Experimental) agglomeration coarsening by closest face" << endl;
	cout << "              li   - (Experimental) agglomeration coarsening by largest interface" << endl;
	cout << "              seed - (Experimental) agglomeration coarsening by seed points" << endl;
	cout << "              vn   - (Experimental) agglomeration coarsening by vertex neighbours" << endl;
	cout << "              f    - (Experimental) Face coarsening: the faces are coarsened and all kept on the coarse skeleton. Requires -g 1." << endl;
	cout << endl;
	cout << "-p-cs CODE" << endl;
	cout << "      p-coarsening strategy:" << endl;
	cout << "              -1    - decrement the degree by 1" << endl;
	cout << "              -2    - decrement the degree by 2 (default)" << endl;
	cout << "              /2    - divide the degree by 2" << endl;
	cout << "              =0    - go directly to the low order" << endl;
	cout << endl;
	cout << "-fcs CODE" << endl;
	cout << "      Face coarsening (default: c)." << endl;
	cout << "              c   - Collapse interfaces made of multiple faces" << endl;
	cout << "              n   - None (fine faces are kept as is on the coarse mesh)" << endl;
	cout << "              i   - Collapse interfaces made of multiple faces and try to aggregate interior faces to the boundary ones" << endl;
	//cout << "              z   - Aggregate all faces using A_F_F" << endl;
	cout << endl;
	cout << "-num-meshes NUM" << endl;
	cout << "      Fixes the number of meshes in the mesh hierarchy." << endl;
	cout << "      By default, the program tries to coarsen the mesh until the linear system reaches the size set by the argument -coarse-size." << endl;
	cout << endl;
	cout << "-coarse-solver CODE" << endl;
	cout << "      Any solver code (see -solver). Only purely algebraic solvers are allowed. Default: 'ch' (Cholesky factorization)." << endl;
	cout << endl;
	cout << "-bfc CODE" << endl;
	cout << "      Face collapsing method used at the domain boundaries or physical parts boundaries. Requires -cs n." << endl;
	cout << "              d   - Disabled" << endl;
	cout << "              c   - Collinear only" << endl;
	cout << "              p   - By pairs" << endl;
	cout << "              m   - Maximum" << endl;
	cout << endl;
	cout << "-rcm CODE" << endl;
	cout << "      Re-entrant corner management. Requires -cs n." << endl;
	cout << "              d   - Disabled" << endl;
	cout << "              f   - Agglomerate elements at re-entrant corners first" << endl;
	cout << endl;
	cout << "-coarse-n NUM" << endl;
	cout << "      If a refinement strategy is used, sets the mesh size of the coarse mesh." << endl;
	cout << "      The chosen value will set the variable N defined at the beginning of the GMSH .geo file." << endl;
	cout << endl;
	cout << "-uamg-nonsym" << endl;
	cout << "      U-AMG for a non-symmetric matrix, on the (symmetric) matrix of the problem, to test it: the blocks are given" << endl;
	cout << "      in full, with A_FT = A_TF^T: the same algorithm, without the optimizations of the symmetric case (lower" << endl;
	cout << "      triangular parts, Cholesky). The Gauss-Seidel smoothers follow the downwind order" << endl;
	cout << "      of each level (none here: no convection), the K-cycle iterates with GCR, the default coarse solver is LU." << endl;
	cout << "      Requires -s uamg, gcruamg, libuamg or gcrlibuamg." << endl;
	cout << endl;
	cout << "-uamg-mixed" << endl;
	cout << "      U-AMG in mixed precision (-s uamg, fcguamg, gcruamg, libuamg, fcglibuamg, gcrlibuamg): the matrices of the" << endl;
	cout << "      levels (operators, transfers, smoothers) stored and the cycles run in single precision" << endl;
	cout << "      (float), but the coarsest solve; the setup computes in double (the same levels, rounded), the Krylov method," << endl;
	cout << "      the matrix, the residuals and the solution are in double. Faster cycles. With the options that it doesn't" << endl;
	cout << "      support (other than the flat coarsening passes with the chained coarsening prolongations, p-levels after" << endl;
	cout << "      h-levels, smoothers other than Chebyshev and Gauss-Seidel (Jacobi, SOR), the exports of the multigrid), the" << endl;
	cout << "      levels are in double. The library's default (fhhos4::Solver::MixedPrecision)." << endl;
	cout << endl;
	cout << "-uamg-bcsr" << endl;
	cout << "      U-AMG in double precision with the operators of the levels whose faces have several DoFs (k >= 1) also" << endl;
	cout << "      stored by blocks (block CSR: one column index per block of coupled faces) for the smoothers and the cycle:" << endl;
	cout << "      faster passes over the matrices, at the cost of a copy of them. Always so in mixed precision (-uamg-mixed)." << endl;
	cout << "      The Chebyshev and block Gauss-Seidel smoothers (not Jacobi, SOR). fhhos4::Solver::BlockCSRStorage." << endl;
	cout << endl;
	cout << "-uamg-library-defaults" << endl;
	cout << "      -s libuamg, fcglibuamg, gcrlibuamg: the library's own defaults (fhhos4::Solver) for the parameters whose" << endl;
	cout << "      options are not given, instead of the program's (those of the papers): to measure the library as its" << endl;
	cout << "      users run it." << endl;
	cout << endl;
	cout << "-uamg-bfc" << endl;
	cout << "      U-AMG in the program (-s uamg, fcguamg, gcruamg): the faces of the boundary of the domain in the system" << endl;
	cout << "      (of a single cell: Neumann, Robin) collapsed into one coarse face per aggregate, as the interfaces between" << endl;
	cout << "      aggregates. Default (and the library's): removed by the coarsening, as the faces interior to an aggregate" << endl;
	cout << "      (their coarse values given by the prolongation)." << endl;
	cout << endl;
	cout << "-kcycle-min-reduction NUM" << endl;
	cout << "      K-cycle: never a second Krylov iteration on a level whose operator is less than NUM times smaller, in bytes," << endl;
	cout << "      than the finer level's (two visits of a level less than twice smaller cost more than the finer level)." << endl;
	cout << "      Default: 0 (no such rule: the papers); the library's default is 2." << endl;
	cout << endl;
	cout << "-coarsening-factor NUM" << endl;
	cout << "      Requested coarsening factor for the coarsening strategies compatible." << endl;
	cout << "              Independent remeshing         (-cs m  ): coarsening factor H/h, default 2" << endl;
	cout << "              Multiple pairwise aggregation (-cs mpa): coarsening factor #FineVariables/#CoarseVariables, default 3.5" << endl;
	cout << endl;
	cout << "-prolong NUM" << endl;
	cout << "      How the prolongation operator is built." << endl;
	cout << "      Values for the geometric multigrid for HHO:" << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::CellInterp_Trace << "  - ";
	cout <<                    "Step 1: Interpolation from coarse faces to coarse cells" << endl;
	cout << "                   Step 2: Trace on the fine faces" << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::CellInterp_InjectAndTrace << "  - ";
	cout <<                    "Step 1: Interpolation from coarse faces to coarse cells" << endl;
	cout << "                   Step 2: On faces present on both fine and coarse meshes, we keep the polynomials identical." << endl;
	cout << "                           On faces interior to coarse elements, trace of the cell polynomials." << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::CellInterp_Inject_Adjoint << "  - ";
	cout <<                    "Step 1: Interpolation from coarse faces to coarse cells" << endl;
	cout << "                   Step 2: Canonical injection from coarse to fine cells" << endl;
	cout << "                   Step 3: Adjoint of the cell interpolation on the fine mesh" << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::Wildey << "  - ";
	cout <<                    "Algorithm from Wildey et al.: the coarse level is built by static condensation of the fine faces interior to coarse elements." << endl;
	cout << "                   The prolongation solves those condensed unknowns." << endl;
	cout << "                   To reproduce Wildey et al.'s algorithm, this option should be used with '-g 1 -cycle V,1,1,*2'." << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::FaceInject << "  - ";
	cout <<                    "Canonical injection from coarse faces to fine faces (implemented to be used with option -cs f)." << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::CellInterp_Inject_Trace << "  - ";
	cout <<                    "Same as 1, but another implementation:" << endl;
	cout << "                   Step 1: Interpolation from coarse faces to coarse cells" << endl;
	cout << "                   Step 2: Canonical injection from coarse to fine cells" << endl;
	cout << "                   Step 3: Trace on the fine faces" << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::CellInterp_ExactL2proj_Trace << "  - ";
	cout <<                    "Non-nested variant of " << (unsigned)GMG_H_Prolongation::CellInterp_Trace << " and " << (unsigned)GMG_H_Prolongation::CellInterp_Inject_Trace << ":" << endl;
	cout << "                   Step 1: Interpolation from coarse faces to coarse cells" << endl;
	cout << "                   Step 2: Exact L2-projection onto the fine cells" << endl;
	cout << "                   Step 3: Trace on the fine faces" << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::CellInterp_ApproxL2proj_Trace << "  - ";
	cout <<                    "Variant of " << (unsigned)GMG_H_Prolongation::CellInterp_ExactL2proj_Trace << " where the L2-projection is not computed exactly (rough approx. w/o subtriangulation)." << endl;
	cout << "              " << (unsigned)GMG_H_Prolongation::CellInterp_FinerApproxL2proj_Trace << "  - ";
	cout <<                    "Variant of " << (unsigned)GMG_H_Prolongation::CellInterp_ApproxL2proj_Trace << " where the L2-projection is better approximated (by subtriangulation of the elements)." << endl;
	cout << "      Values for UncondensedAMG:" << endl;
	cout << "              " << (unsigned)UAMGProlongation::ChainedCoarseningProlongations << "  - ";
	cout <<                    "chained coarsening prolongations (use -coarsening-prolong to select)" << endl;
	cout << "              " << (unsigned)UAMGProlongation::ReconstructionTrace << "  - ";
	cout <<                    "cell-reconstruction + injection + trace" << endl;
	cout << "              " << (unsigned)UAMGProlongation::FaceProlongation << "  - ";
	cout <<                    "face injection" << endl;
	cout << "              " << (unsigned)UAMGProlongation::ReconstructTraceOrInject << "  - ";
	cout <<                    "cell-reconstruction + trace for interior faces, injection for boundary faces" << endl;
	cout << "              " << (unsigned)UAMGProlongation::ReconstructSmoothedTraceOrInject << "  - ";
	cout <<                    "cell-reconstruction + trace + smoothing for interior faces, injection for boundary faces" << endl;
	cout << endl;
	cout << "-coarsening-prolong NUM" << endl;
	cout << "      Intermediate prolongation operator used to build the coarse levels in 'uamg'. Same possble values as -prolong, and:" << endl;
	cout << "              " << (unsigned)UAMGProlongation::HarmonicExtensionOrInject << " - ";
	cout <<                    "local solve of the rows of the operator for interior faces (harmonic extension: 4 with omega = 1), injection" << endl;
	cout << "                   for boundary faces. No cell value (the blocks A_TT are not used). Only with -prolong 2." << endl;
	cout << endl;
	cout << "-face-prolong NUM" << endl;
	cout << "      Intermediate face prolongation operator used in 'uamg'." << endl;
	cout << "              " << (unsigned)UAMGFaceProlongation::BoundaryAggregatesInteriorAverage << "  - ";
	cout <<                     "1 non-zero for aggregated faces, average for interior non-aggregated faces" << endl;
	cout << "              " << (unsigned)UAMGFaceProlongation::BoundaryAggregatesInteriorZero << "  - ";
	cout <<                     "1 non-zero for boundary faces, nothing for interior faces" << endl;
	cout << "              " << (unsigned)UAMGFaceProlongation::FaceAggregates << "  - ";
	cout <<                     "1 non-zero per face (as in AGMG)" << endl;
	cout << endl;
	cout << "-p-prolong NUM" << endl;
	cout << "      How the p-prolongation operator for 'mg' is built." << endl;
	cout << "              " << (unsigned)GMG_P_Prolongation::Injection << "  - natural injection (default)" << endl;
	cout << "              " << (unsigned)GMG_P_Prolongation::H_Prolongation << "  - same as prolongation in h" << endl;
	cout << endl;
	cout << "-p-restrict NUM" << endl;
	cout << "      How the p-restriction operator for 'mg' is built." << endl;
	cout << "              " << (unsigned)GMG_P_Restriction::RemoveHigherOrders << "  - remove higher orders (default), which corresponds to the L2-proj. if the basis is hierarchical and orthonormalized" << endl;
	cout << "              " << (unsigned)GMG_P_Restriction::P_Transpose << "  - transpose of p-prolongation" << endl;
	cout << endl;
	cout << "-hp-config NUM" << endl;
	cout << "      Shortcut for the following set of arguments:" << endl;
	cout << "              1  -   -hp-cs h" << endl;
	cout << "              2  -   -hp-cs p_h  -p-cs -2 -p-prolong 1 -p-restrict 1" << endl;
	cout << "              3  -   -hp-cs p_h  -p-cs -2 -p-prolong 2 -p-restrict 2" << endl;
	cout << "              4  -   -hp-cs hp_h -p-cs -1" << endl;
	cout << "              5  -   -hp-cs alt  -p-cs -2" << endl;
	cout << endl;
	cout << "-subtri-meth CODE" << endl;
	cout << "      If the approximated L2-projection is used in the multigrid (-prolong 9), sets triangulation method used to subtriangulate the fine elements." << endl;
	cout << "      Requires -cs n." << endl;
	cout << "              bary - barycentric triangulation" << endl;
	cout << "              wco  - without coarse overlap (ensure no overlap with the coarse elements)" << endl;
	cout << endl;
	cout << "-subtri NUM" << endl;
	cout << "      If the approximated L2-projection is used in the multigrid (-prolong 9), sets the number of subtriangulations of the fine elements. Requires -cs m (independent remeshing)." << endl;
	cout << endl;
	cout << "-disable-hor" << endl;
	cout << "      In the polongation of 'mg', disables the use of the higher-order reconstruction." << endl;
	cout << "      The local cell polynomials in the intermediary step are obtained by solving the local problems only." << endl;
	cout << endl;
	cout << "-disable-heterog-weight" << endl;
	cout << "      In the polongation of 'mg', disables the heterogeneous weighting." << endl;
	cout << "      Homogeneous weighting is used instead, i.e. non-weighted average." << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << "                             Miscellaneous                            " << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << endl;
	cout << "-h, -help" << endl;
	cout << "      Prints usage." << endl;
	cout << endl;
	cout << "-threads NUM" << endl;
	cout << "      Max number of threads used for parallelism (default: 0)." << endl;
	cout << "              0     - automatic: OMP_NUM_THREADS if set, otherwise the number of logical cores, and in the solver" << endl;
	cout << "                      (setup and solve) the number of physical cores (no hyper-threading)" << endl;
	cout << "              1     - sequential execution" << endl;
	cout << "              other - requested number of threads" << endl;
	cout << endl;
	cout << "-solver-threads NUM" << endl;
	cout << "      Number of threads of the solver (setup and solve), the rest of the program on those of -threads: e.g. the" << endl;
	cout << "      assembly on all the cores, the solver on fewer (default: 0, as -threads says)." << endl;
	cout << endl;
	cout << "-reproducibility CODE" << endl;
	cout << "      The reproducibility of the solution that the solver guarantees: the same solution, bit for bit, from run to" << endl;
	cout << "      run, given the same binary, machine, matrix, options and number of processes (each process aggregates its" << endl;
	cout << "      own cells). The parallel algorithms that would break it are replaced, the fastest within it (ADR-0024)." << endl;
	cout << "      Not covered: the OpenMP sums outside the solve (the L2 errors, the full Neumann compatibility check), and" << endl;
	cout << "      MPI's reductions (deterministic in practice, not by the MPI standard). fhhos4::Solver::Reproducibility." << endl;
	cout << "              none              - no guarantee: on several processes, MUMPS's coarse solve varies from run to" << endl;
	cout << "                                  run at the rounding level (default)" << endl;
	cout << "              on-fixed-nthreads - on the same number of threads per process: on several processes, the coarse" << endl;
	cout << "                                  matrix of U-AMG gathered on the process 0 and factorized there (ch, lu;" << endl;
	cout << "                                  -coarse-solver mumpsch|mumpslu refused)" << endl;
	cout << "              on-any-nthreads   - on any number of threads: also the default smoother of -uamg-nonsym l1bgs" << endl;
	cout << "                                  (sequential in each process), the hybrid smoothers refused" << endl;
	cout << endl;
	cout << "-export CODES" << endl;
	cout << "      Data export. The CODES must be comma-separated." << endl;
	cout << "              lsys       - linear system (.dat files, readable by Matlab)" << endl;
	cout << "              amat       - matrices decomposed by assembly terms in separate files (consistency, stabilization, mass, etc.)" << endl;
	cout << "              mesh       - mesh to be used in Matlab" << endl;
	cout << "              solvect    - solution vector(s)" << endl;
	cout << "              solgmsh    - solution files (.pos and .msh) to be used in GMSH for visualization" << endl;
	cout << "              exsolgmsh  - solution files (.pos) of the exact solution to be used in GMSH for visualization" << endl;
	cout << "              errgmsh    - error computed against the exact solution to be used in GMSH for visualization" << endl;
	cout << "              abserrgmsh - absolute value of 'errgmsh'" << endl;
	cout << "              sourcegmsh - solution files (.pos and .msh) to be used in GMSH for visualization" << endl;
	cout << "              iter       - iteration data (residuals, errors, etc.)" << endl;
	cout << "              iterres    - iteration residuals" << endl;
	cout << "              iterl2err  - iteration L2-errors" << endl;
	cout << "              mg         - Multigrid components (intergrid operator matrices, coarse meshes, etc.)" << endl;
	cout << "              mgit       - Multigrid iteration vectors: for each iteration, right-hand side, solution before/after smoothing, etc." << endl;
	cout << endl;
	cout << "-o PATH" << endl;
	cout << "      Output directory to export files (default: ./out, in the working directory)." << endl;
	cout << endl;
	cout << "-visu-tol NUM" << endl;
	cout << "      Visualization tolerance when the solution is exported to GMSH (default: 1e-3)." << endl;
	cout << endl;
	cout << "-visu-max-refin NUM" << endl;
	cout << "      Maximum refinement number performed by GMSH to visualize the high-order solution at the requested tolerance (default: 6)." << endl;
	cout << endl;
	cout << "-not-solve" << endl;
	cout << "      Do not solve the linear system." << endl;
	cout << endl;
	cout << "-no-cache" << endl;
	cout << "      Do not use the cached meshes (GMSH meshes generated by previous runs, in the cache directory, see -cache-dir), nor the" << endl;
	cout << "      cached partitions of the meshes (on several processes: written, then deleted)." << endl;
	cout << endl;
	cout << "-cache-dir DIR" << endl;
	cout << "      Cache directory: the GMSH meshes generated by previous runs and, on several processes, the partitions of the" << endl;
	cout << "      meshes (one directory <mesh>_<number of processes>parts per number of processes, read by the next runs on as many)." << endl;
	cout << "      By default $XDG_CACHE_HOME/fhhos4, or ~/.cache/fhhos4. On several nodes, it must be shared by them (e.g. on the" << endl;
	cout << "      scratch of a cluster)." << endl;
	cout << endl;
	cout << "-gmsh-log" << endl;
	cout << "      Enable GMSH to log in the console." << endl;
	cout << endl;
	cout << "-not-compute-errors" << endl;
	cout << "      Do not compute L2-errors at the end." << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << "                           Developer options                          " << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << endl;
	cout << "-ut" << endl;
	cout << "      Run unit tests." << endl;
	cout << endl;
	cout << "-print-debug" << endl;
	cout << "      Enables additional printing." << endl;
	cout << endl;
	cout << "-opt1 NUM" << endl;
	cout << "      Developer option to choose variants of code. -opt2 also available." << endl;
	cout << endl;
	cout << "-dparam1 NUM" << endl;
	cout << "      Developer option pass a parameter as a double value." << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << "                      Examples and typical use cases                  " << endl;
	cout << "----------------------------------------------------------------------" << endl;
	cout << endl;
	cout << "First example setting the geometry, the type of mesh and its granularity, and the degree of approximation." << endl;
	cout << "Homogeneous diffusion problem in the unit square, using a Cartesian mesh 16x16 and providing a quadratic approximation:" << endl;
	cout << "              -geo square -mesh cart -n 16 -p 2" << endl;
	cout << endl;
	cout << "Heterogeneous problem in the unit square. The domain partition describing the heterogeneity pattern is a chiasmus (4 quadrants)." << endl;
	cout << "The heterogeneity ratio between the two subdomains is set to 1e4." << endl;
	cout << "              -geo square4quadrants -heterog 1e4" << endl;
	cout << "Other use case: the heterogeneity ratio, as well as as non-homogeneous Dirichlet conditions, are set such that it corresponds to a Kellogg problem." << endl;
	cout << "              -geo square4quadrants -tc kellogg" << endl;
	cout << endl;
	cout << "Import a GMSH file describing the geometry (.geo) or the mesh (.msh)." << endl;
	cout << "You can use relative or absolute path, or simply the file name if the file is stored in /data/mesh/." << endl;
	cout << "              -geo file_in_data_mesh_folder.geo" << endl;
	cout << "              -geo /path/to/my/file.geo" << endl;
	cout << endl;
	cout << "Configure the parameter k the HHO discretization." << endl;
	cout << "The argument -p allows to set the desired polynomial degree of the approximation. In HHO, it corresponds to the degree after higher-order reconstruction, i.e. p=k+1." << endl;
	cout << "So setting k=2 is done by" << endl;
	cout << "              -p 3" << endl;
	cout << endl;
	cout << "Use DG-SIPG discretization instead of HHO:" << endl;
	cout << "              -discr dg" << endl;
	cout << endl;
	cout << "Choose the linear solver, for instance the Multigrid developed for HHO:" << endl;
	cout << "              -s mg" << endl;
	cout << endl;
	cout << "Set the Multigrid cycle to V(1,3), the pre- and post-smoothers to the Block-Jacobi iteration using 2/3 as relaxation parameter:" << endl;
	cout << "              -cycle V,1,3 -smoothers bj23,bj23" << endl;
	cout << endl;
	cout << "For unstructured meshes, use a coarsening strategy which also coarsens the faces (-cs n). This will build a hierarchy of non-nested meshes." << endl;
	cout << "To be compliant, you must set the prolongation operator to its non-nested version (which uses the L2-projection from the coarse cells onto the fine ones)." << endl;
	cout << "              -cs n -prolong 7" << endl;
	cout << endl;
	cout << "Use the multigrid as a preconditioner for a Flexible Conjugate Gradient, along with the K-cycle:" << endl;
	cout << "              -s fcgmg -cycle K,1,1" << endl;
	cout << endl;
	cout << "----------------------------------------------------------------------" << endl;
}

int Run(int argc, char* argv[])
{
	cout << "-------------------------- START --------------------------" << endl;
	cout << "Version: " << fhhos4::Version() << endl;
	cout << "Option -h for help." << endl;
	Eigen::initParallel();

	bool defaultCycle = true;
	bool defaultCoarseOperator = true;
	bool defaultCoarseSolver = true;
	bool defaultTol2 = true;
	bool defaultRelativeCellPolyDegree = true;
	bool defaultHPCoarseningStgy = true;
	int wLoops = -1; // -w, applied after the parsing so that -cycle does not override it

	ProgramArguments args;

	enum {
		// Problem
		OPT_Problem = 1000,
		OPT_Geometry,
		OPT_TestCase,
		OPT_Source,
		OPT_BoundaryConditions,
		OPT_HeterogeneityRatio,
		OPT_AnisotropyRatio,
		OPT_AnisotropyAngle,
		OPT_NormalDerivative,
		OPT_Scheme,
		// Mesh
		OPT_Mesh,
		OPT_Mesher,
		OPT_Nx,
		OPT_Ny,
		OPT_Nz,
		OPT_Stretch,
		OPT_PolyMeshInitialMesh,
		OPT_PolyMeshFaceCoarseningStrategy,
		OPT_PolyMeshBoundaryFaceCollapsing,
		OPT_PolyMeshNPasses,
		OPT_FaceCollapsingCoplanarTol,
		// Discretization
		OPT_Discretization,
		OPT_HHO_K,
		OPT_HHO_K_Cells,
		OPT_Stabilization,
		OPT_BiharStabilization,
		OPT_ElemBasis,
		OPT_FaceBasis,
		OPT_OrthogonalizeElemBases,
		OPT_OrthogonalizeFaceBases,
		OPT_NoStaticCondensation,
		OPT_Penalization,
		OPT_PolySpace,
		// Solver
		OPT_Preconditioner,
		OPT_InitialGuess,
		OPT_StoppingCriterion,
		OPT_Tolerance,
		OPT_Tolerance2,
		OPT_StagnationConvRate,
		OPT_MaxIterations,
		OPT_Relaxation,
		OPT_BlockSize,
		OPT_DiagBlockSolve,
		OPT_ChebyshevRatio,
		OPT_GaussSeidelL1,
		OPT_Restart,
		OPT_BiHarmonicSolver,
		OPT_BiHarmonicPreconditioner,
		OPT_BiHarmonicPrecondSolver,
		OPT_BiHarmonicPrecSolverTol,
		OPT_BiHarmonicPrecSolverMaxIter,
		OPT_IterL2Error,
		OPT_BiHarReconstructBoundary,
		// Multigrid
		OPT_MGCycle,
		OPT_DisableHigherOrderReconstruction,
		OPT_DisableHeterogeneousWeighting,
		OPT_MultigridProlongationCode,
		OPT_PProlongationCode,
		OPT_PRestrictionCode,
		OPT_HPConfig,
		OPT_CoarseningProlongationCode,
		OPT_FaceProlongationCode,
		OPT_CoarseMatrixSize,
		OPT_CoarseLevelMinRowsPerProcess,
		OPT_CoarseSolverMaxRowsPerProcess,
		OPT_RedistributeCoarseLevels,
		OPT_RedistributeCoarseLevelsOnFirstNode,
		OPT_Smoothers,
		OPT_HP_CS,
		OPT_H_CS,
		OPT_P_CS,
		OPT_FaceCoarseningStrategy,
		OPT_NumberOfMeshes,
		OPT_CoarseSolver,
		OPT_BoundaryFaceCollapsing,
		OPT_ReEntrantCornerManagement,
		OPT_CoarseningFactor,
		OPT_KCycleMinimumOperatorReduction,
		OPT_UAMGNonsymmetric,
		OPT_UAMGMixedPrecision,
		OPT_UAMGBlockCSRStorage,
		OPT_UAMGLibraryDefaults,
		OPT_UAMGCollapseBoundaryFaces,
		OPT_CoarseN,
		OPT_ApproxL2ProjSubtriangulationMethod,
		OPT_ApproxL2ProjNSubtriangulations,
		// Misc
		OPT_Threads,
		OPT_SolverThreads,
		OPT_Reproducibility,
		OPT_Export,
		OPT_VisuTolerance,
		OPT_VisuMaxRefinements,
		OPT_DoNotSolve,
		OPT_DoNotComputeErrors,
		OPT_NoCache,
		OPT_CacheDirectory,
		OPT_UnitTests,
		OPT_GMSHLog,
		OPT_IntegrationByParts,
		OPT_NeighbourhoodDepth,
		OPT_PatchSize,
		// Developer options
		OPT_Option1,
		OPT_Option2,
		OPT_DoubleParam1,
		OPT_PrintDebug,
	};

	static struct option long_opts[] = {
		 // Problem
		 { "pb", required_argument, NULL, OPT_Problem },
		 { "geo", required_argument, NULL, OPT_Geometry },
		 { "tc", required_argument, NULL, OPT_TestCase },
		 { "source", required_argument, NULL, OPT_Source },
		 { "bc", required_argument, NULL, OPT_BoundaryConditions },
		 { "heterog", required_argument, NULL, OPT_HeterogeneityRatio },
		 { "aniso", required_argument, NULL, OPT_AnisotropyRatio },
		 { "aniso-angle", required_argument, NULL, OPT_AnisotropyAngle },
		 { "normalder", no_argument, NULL, OPT_NormalDerivative },
		 { "scheme", required_argument, NULL, OPT_Scheme },
		 // Mesh
		 { "mesh", required_argument, NULL, OPT_Mesh },
		 { "mesher", required_argument, NULL, OPT_Mesher },
		 { "nx", required_argument, NULL, OPT_Nx },
		 { "ny", required_argument, NULL, OPT_Ny },
		 { "nz", required_argument, NULL, OPT_Nz },
		 { "stretch", required_argument, NULL, OPT_Stretch },
		 { "polymesh-init", required_argument, NULL, OPT_PolyMeshInitialMesh },
		 { "polymesh-fcs", required_argument, NULL, OPT_PolyMeshFaceCoarseningStrategy },
		 { "polymesh-bfc", required_argument, NULL, OPT_PolyMeshBoundaryFaceCollapsing },
		 { "polymesh-n-pass", required_argument, NULL, OPT_PolyMeshNPasses },
		 { "fc-coplanar-tol", required_argument, NULL, OPT_FaceCollapsingCoplanarTol },
		 // Discretization
		 { "discr", required_argument, NULL, OPT_Discretization },
		 { "k", required_argument, NULL, OPT_HHO_K },
		 { "kc", required_argument, NULL, OPT_HHO_K_Cells },
		 { "stab", required_argument, NULL, OPT_Stabilization },
		 { "bihar-stab", required_argument, NULL, OPT_BiharStabilization },
		 { "e-basis", required_argument, NULL, OPT_ElemBasis },
		 { "f-basis", required_argument, NULL, OPT_FaceBasis },
		 { "e-ogb", required_argument, NULL, OPT_OrthogonalizeElemBases },
		 { "f-ogb", required_argument, NULL, OPT_OrthogonalizeFaceBases },
		 { "no-static-cond", no_argument, NULL, OPT_NoStaticCondensation },
		 { "pen", required_argument, NULL, OPT_Penalization },
		 { "poly-space", required_argument, NULL, OPT_PolySpace },
		 // Solver
		 { "preconditioner", required_argument, NULL, OPT_Preconditioner },
		 { "initial-guess", required_argument, NULL, OPT_InitialGuess },
		 { "stop", required_argument, NULL, OPT_StoppingCriterion },
		 { "tol", required_argument, NULL, OPT_Tolerance },
		 { "tol2", required_argument, NULL, OPT_Tolerance2 },
		 { "stag", required_argument, NULL, OPT_StagnationConvRate },
		 { "max-iter", required_argument, NULL, OPT_MaxIterations },
		 { "relax", required_argument, NULL, OPT_Relaxation },
		 { "block-size", required_argument, NULL, OPT_BlockSize },
		 { "diag-block-solve", required_argument, NULL, OPT_DiagBlockSolve },
		 { "cheb-ratio", required_argument, NULL, OPT_ChebyshevRatio },
		 { "gs-l1", required_argument, NULL, OPT_GaussSeidelL1 },
		 { "restart", required_argument, NULL, OPT_Restart },
		 { "bihar-solver", required_argument, NULL, OPT_BiHarmonicSolver },
		 { "bihar-prec", required_argument, NULL, OPT_BiHarmonicPreconditioner },
		 { "bihar-prec-solver", required_argument, NULL, OPT_BiHarmonicPrecondSolver },
		 { "bihar-prec-solver-tol", required_argument, NULL, OPT_BiHarmonicPrecSolverTol },
		 { "bihar-prec-solver-max-iter", required_argument, NULL, OPT_BiHarmonicPrecSolverMaxIter },
		 { "iter-l2", no_argument, NULL, OPT_IterL2Error },
		 { "bihar-reconstruct-bry", required_argument, NULL, OPT_BiHarReconstructBoundary },
		 // Multigrid
		 { "cycle", required_argument, NULL, OPT_MGCycle },
		 { "disable-hor", no_argument, NULL, OPT_DisableHigherOrderReconstruction },
		 { "disable-heterog-weight", no_argument, NULL, OPT_DisableHeterogeneousWeighting },
		 { "prolong", required_argument, NULL, OPT_MultigridProlongationCode },
		 { "p-prolong", required_argument, NULL, OPT_PProlongationCode },
		 { "p-restrict", required_argument, NULL, OPT_PRestrictionCode },
		 { "hp-config", required_argument, NULL, OPT_HPConfig },
		 { "coarsening-prolong", required_argument, NULL, OPT_CoarseningProlongationCode },
		 { "face-prolong", required_argument, NULL, OPT_FaceProlongationCode },
		 { "coarse-size", required_argument, NULL, OPT_CoarseMatrixSize },
		 { "coarse-level-min-rows-per-proc", required_argument, NULL, OPT_CoarseLevelMinRowsPerProcess },
		 { "coarse-solver-max-rows-per-proc", required_argument, NULL, OPT_CoarseSolverMaxRowsPerProcess },
		 { "redistribute-coarse-levels", required_argument, NULL, OPT_RedistributeCoarseLevels },
		 { "redistribute-coarse-levels-on-first-node", required_argument, NULL, OPT_RedistributeCoarseLevelsOnFirstNode },
		 { "smoothers", required_argument, NULL, OPT_Smoothers },
		 { "hp-cs", required_argument, NULL, OPT_HP_CS },
		 { "cs", required_argument, NULL, OPT_H_CS },
		 { "p-cs", required_argument, NULL, OPT_P_CS },
		 { "fcs", required_argument, NULL, OPT_FaceCoarseningStrategy },
		 { "num-meshes", required_argument, NULL, OPT_NumberOfMeshes },
		 { "bfc", required_argument, NULL, OPT_BoundaryFaceCollapsing },
		 { "coarse-solver", required_argument, NULL, OPT_CoarseSolver },
		 { "rcm", required_argument, NULL, OPT_ReEntrantCornerManagement },
		 { "coarsening-factor", required_argument, NULL, OPT_CoarseningFactor },
		 { "kcycle-min-reduction", required_argument, NULL, OPT_KCycleMinimumOperatorReduction },
		 { "uamg-nonsym", no_argument, NULL, OPT_UAMGNonsymmetric },
		 { "uamg-mixed", no_argument, NULL, OPT_UAMGMixedPrecision },
		 { "uamg-bcsr", no_argument, NULL, OPT_UAMGBlockCSRStorage },
		 { "uamg-library-defaults", no_argument, NULL, OPT_UAMGLibraryDefaults },
		 { "uamg-bfc", no_argument, NULL, OPT_UAMGCollapseBoundaryFaces },
		 { "coarse-n", required_argument, NULL, OPT_CoarseN },
		 { "subtri-meth", required_argument, NULL, OPT_ApproxL2ProjSubtriangulationMethod },
		 { "subtri", required_argument, NULL, OPT_ApproxL2ProjNSubtriangulations },
		 // Misc
		 { "help", no_argument, NULL, 'h' },
		 { "threads", required_argument, NULL, OPT_Threads },
		 { "solver-threads", required_argument, NULL, OPT_SolverThreads },
		 { "reproducibility", required_argument, NULL, OPT_Reproducibility },
		 { "export", required_argument, NULL, OPT_Export },
		 { "visu-tol", required_argument, NULL, OPT_VisuTolerance },
		 { "visu-max-refin", required_argument, NULL, OPT_VisuMaxRefinements },
		 { "not-solve", no_argument, NULL, OPT_DoNotSolve },
		 { "not-compute-errors", no_argument, NULL, OPT_DoNotComputeErrors },
		 { "no-cache", no_argument, NULL, OPT_NoCache },
		 { "cache-dir", required_argument, NULL, OPT_CacheDirectory },
		 { "gmsh-log", no_argument, NULL, OPT_GMSHLog },
		 { "nbh-depth", required_argument, NULL, OPT_NeighbourhoodDepth },
		 { "patch-size", required_argument, NULL, OPT_PatchSize },
		 // Developer options
		 { "ut", no_argument, NULL, OPT_UnitTests },
		 { "opt1", required_argument, NULL, OPT_Option1 },
		 { "opt2", required_argument, NULL, OPT_Option2 },
		 { "dparam1", required_argument, NULL, OPT_DoubleParam1 },
		 { "print-debug", no_argument, NULL, OPT_PrintDebug },
		 { NULL, 0, NULL, 0 }
	};

	//------------------------------------------//
	//            Get user arguments            //
	//------------------------------------------//

	int long_index = -1;
	int option = 0;
	while ((option = getopt_long_only(argc, argv, "s:n:p:l:o:w:g:h", long_opts, &long_index)) != -1)
	{
		if (long_index >= 0) // set for the long options only
			args.GivenOptions.insert(long_opts[long_index].name);
		long_index = -1;
		switch (option) 
		{
			//-----------------//
			//     Problem     //
			//-----------------//

			case OPT_Problem:
			{
				string code = optarg;
				if (code.compare("diff") == 0)
					args.Problem.Equation = EquationType::Diffusion;
				else if (code.compare("bihar") == 0)
					args.Problem.Equation = EquationType::BiHarmonic;
				else if (code.compare("bihardd") == 0)
					args.Problem.Equation = EquationType::BiHarmonicDD;
				else
					argument_error("unknown problem. Check -pb argument.");
				break;
			}
			case OPT_Geometry:
				args.Problem.GeoCode = optarg;
				if (!Utils::IsPredefinedGeometry(args.Problem.GeoCode))
					args.Discretization.Mesher = "gmsh";
				break;
			case OPT_TestCase:
				args.Problem.TestCaseCode = optarg;
				break;
			case OPT_Source:
				args.Problem.SourceCode = optarg;
				break;
			case OPT_BoundaryConditions:
				args.Problem.BCCode = optarg;
				break;
			case OPT_HeterogeneityRatio: 
				args.Problem.HeterogeneityRatio = atof(optarg);
				if (args.Problem.HeterogeneityRatio <= 0)
					argument_error("heterogeneity ratio must be > 0. Check -heterog argument.");
				break;
			case OPT_AnisotropyRatio:
				args.Problem.AnisotropyRatio = atof(optarg);
				if (args.Problem.AnisotropyRatio <= 0)
					argument_error("anisotropy ratio must be > 0. Check -aniso argument.");
				break;
			case OPT_AnisotropyAngle:
				args.Problem.AnisotropyAngle = atof(optarg) * M_PI / 180; // conversion degrees to radians
				break;
			case OPT_NormalDerivative:
				args.Problem.ComputeNormalDerivative = true;
				break;
			case OPT_Scheme:
				args.Problem.Scheme = optarg;
				break;

			//--------------------//
			//        Mesh        //
			//--------------------//

			case OPT_Mesh:
			{
				string meshCode = optarg;
				if (   meshCode.compare("cart") != 0
					&& meshCode.compare("cart-poly") != 0
					&& meshCode.compare("stri") != 0
					&& meshCode.compare("tri") != 0
					&& meshCode.compare("tetra") != 0
					&& meshCode.compare("stetra") != 0
					&& meshCode.compare("quad") != 0
					&& meshCode.compare("quad-poly") != 0
					&& meshCode.compare("poly") != 0)
					argument_error("unknown mesh code '" + meshCode + "'. Check -mesh argument.");
				args.Discretization.MeshCode = meshCode;
				break;
			}
			case OPT_Mesher:
				args.Discretization.Mesher = optarg;
				if (args.Discretization.Mesher.compare("inhouse") != 0 && args.Discretization.Mesher.compare("gmsh"))
					argument_error("unknown mesher '" + args.Discretization.Mesher + "'. Check -mesher argument.");
				break;
			case 'n':
			case OPT_Nx:
				args.Discretization.N = stoul(optarg, nullptr, 0);
				break;
			case OPT_Ny:
				args.Discretization.Ny = stoul(optarg, nullptr, 0);
				break;
			case OPT_Nz:
				args.Discretization.Nz = stoul(optarg, nullptr, 0);
				break;
			case OPT_Stretch:
				args.Discretization.Stretch = atof(optarg);
				break;
			case OPT_PolyMeshInitialMesh:
			{
				string meshCode = optarg;
				if (   meshCode.compare("cart") != 0
					&& meshCode.compare("stri") != 0
					&& meshCode.compare("tri") != 0)
					argument_error("unmanaged mesh code '" + meshCode + "' for the construction of a polyhedral mesh. Check -polymesh-init argument.");
				args.Discretization.PolyMeshInitialMesh = meshCode;
				break;
			}
			case OPT_PolyMeshFaceCoarseningStrategy:
			{
				string fcsCode = optarg;
				if (fcsCode.compare("c") == 0)
					args.Discretization.PolyMeshFaceCoarseningStgy = FaceCoarseningStrategy::InterfaceCollapsing;
				else if (fcsCode.compare("n") == 0)
					args.Discretization.PolyMeshFaceCoarseningStgy = FaceCoarseningStrategy::None;
				else
					argument_error("unknown or unmanaged face coarsening strategy code '" + fcsCode + "'. Check -polymesh-fcs argument.");
				break;
			}
			case OPT_PolyMeshBoundaryFaceCollapsing:
			{
				string code = optarg;
				if (code.compare("d") == 0)
					args.Discretization.PolyMeshBoundaryFaceCollapsing = FaceCollapsing::Disabled;
				else if (code.compare("c") == 0)
					args.Discretization.PolyMeshBoundaryFaceCollapsing = FaceCollapsing::OnlyCollinear;
				else if (code.compare("p") == 0)
					args.Discretization.PolyMeshBoundaryFaceCollapsing = FaceCollapsing::ByPairs;
				else if (code.compare("m") == 0)
					args.Discretization.PolyMeshBoundaryFaceCollapsing = FaceCollapsing::Max;
				else
					argument_error("unknown boundary face collapsing code '" + code + "'. Check -polymesh-bfc argument.");
				break;
			}
			case OPT_PolyMeshNPasses:
				args.Discretization.PolyMeshNAggregPasses = atoi(optarg);
				break;
			case OPT_FaceCollapsingCoplanarTol:
				args.Solver.MG.FaceCollapsingCoplanarityTolerance = atof(optarg);
				break;

			//--------------------//
			//   Discretization   //
			//--------------------//

			case OPT_Discretization:
			{
				string discretization = optarg;
				if (discretization.compare("dg") != 0 && discretization.compare("hho") != 0 && discretization.compare("fem") != 0)
					argument_error("unknown discretization '" + discretization + "'. Check -discr argument.");
				args.Discretization.Method = discretization;
				break;
			}
			case OPT_Stabilization:
			{
				string stabilization = optarg;
				if (stabilization.compare("hdg") != 0 && stabilization.compare("hho") != 0)
					argument_error("unknown stabilization code '" + stabilization + "'. Check -stab argument.");
				args.Discretization.Stabilization = stabilization;
				break;
			}
			case OPT_BiharStabilization:
			{
				string stabilization = optarg;
				if (stabilization.compare("hdg") != 0 && stabilization.compare("hho") != 0)
					argument_error("unknown stabilization code '" + stabilization + "'. Check -bihar-stab argument.");
				args.Discretization.BiharStabilization = stabilization;
				break;
			}
			case OPT_ElemBasis: 
			{
				string basisCode = optarg;
				if (basisCode.compare("monomials") != 0 && basisCode.compare("legendre") != 0 && basisCode.compare("nlegendre") != 0 && basisCode.compare("bernstein") != 0 && basisCode.compare("hemker") != 0 && basisCode.compare("lagrange") != 0)
					argument_error("unknown polynomial basis '" + basisCode + "'. Check -e-basis argument.");
				args.Discretization.ElemBasisCode = basisCode;
				break;
			}
			case OPT_FaceBasis:
			{
				string basisCode = optarg;
				if (basisCode.compare("monomials") != 0 && basisCode.compare("legendre") != 0 && basisCode.compare("nlegendre") != 0 && basisCode.compare("bernstein") != 0 && basisCode.compare("hemker") != 0)
					argument_error("unknown polynomial basis '" + basisCode + "'. Check -f-basis argument.");
				args.Discretization.FaceBasisCode = basisCode;
				break;
			}
			case OPT_OrthogonalizeElemBases:
			{
				int i = atoi(optarg);
				if (i < 0 || i > 4)
					argument_error("check -e-ogb argument. Accepted values: 0, 1, 2, 3, 4.");
				else
					args.Discretization.OrthogonalizeElemBasesCode = i;
				break;
			}
			case OPT_OrthogonalizeFaceBases:
			{
				int i = atoi(optarg);
				if (i < 0 || i > 4)
					argument_error("check -f-ogb argument. Accepted values: 0, 1, 2, 3, 4.");
				else
					args.Discretization.OrthogonalizeFaceBasesCode = i;
				break;
			}
			case 'p': 
				args.Discretization.PolyDegree = atoi(optarg);
				break;
			case OPT_HHO_K:
				args.Discretization.PolyDegree = atoi(optarg) + 1;
				break;
			case OPT_HHO_K_Cells:
				args.Discretization.RelativeCellPolyDegree = atoi(optarg);
				if (args.Discretization.RelativeCellPolyDegree < -1 || args.Discretization.RelativeCellPolyDegree > 1)
					argument_error("admissible values for -kc are -1,0,1.");
				defaultRelativeCellPolyDegree = false;
				break;
			case OPT_PolySpace:
			{
				string polySpace = optarg;
				if (polySpace.compare("p") != 0 && polySpace.compare("q") != 0)
					argument_error("unknown polynomial space '" + polySpace + "'. Check -poly-space argument.");
				if (polySpace.compare("q") == 0)
					args.Discretization.UsePolynomialSpaceQ = true;
				break;
			}
			case OPT_Penalization:
				args.Discretization.PenalizationCoefficient = atoi(optarg);
				break;
			case OPT_NoStaticCondensation:
				args.Discretization.StaticCondensation = false;
				break;

			//------------//
			//   Solver   //
			//------------//

			case 's': 
				args.Solver.SolverCode = optarg;
				break;
			case OPT_Preconditioner:
				args.Solver.PreconditionerCode = optarg;
				break;
			case OPT_InitialGuess:
			{
				string initialGuessCode = optarg;
				if (   initialGuessCode.compare("0") != 0 
					&& initialGuessCode.compare("1") != 0 
					&& initialGuessCode.compare("rand") != 0
					&& initialGuessCode.compare("smooth") != 0)
					argument_error("unknown initial guess '" + initialGuessCode + "'. Check -initial-guess argument.");
				args.Solver.InitialGuessCode = initialGuessCode;
				break;
			}
			case OPT_StoppingCriterion:
			{
				string stoppingCode = optarg;
				if (stoppingCode.compare("tol") == 0)
					args.Solver.StoppingCrit = StoppingCriteria::NormalizedResidual;
				else if (stoppingCode.compare("stag") == 0)
					args.Solver.StoppingCrit = StoppingCriteria::Stagnation;
				else
					argument_error("unknown stopping criterion '" + stoppingCode + "'. Check -stop argument.");
				break;
			}
			case OPT_Tolerance:
				args.Solver.Tolerance = atof(optarg);
				break;
			case OPT_Tolerance2:
				args.Solver.Tolerance2 = atof(optarg);
				defaultTol2 = false;
				break;
			case OPT_StagnationConvRate:
			{
				args.Solver.StagnationConvRate = atof(optarg);
				if (args.Solver.StagnationConvRate >= 1)
					argument_error("the stagnation convergence rate must be < 1. Check -stag argument.");
				break;
			}
			case OPT_MaxIterations:
				args.Solver.MaxIterations = atoi(optarg);
				if (args.Solver.MaxIterations < 1)
					argument_error("-max-iter argument must be > 0.");
				break;
			case OPT_Relaxation:
				args.Solver.RelaxationParameter = atof(optarg);
				break;
			case OPT_BlockSize:
				args.Solver.BlockSize = atoi(optarg);
				break;
			case OPT_DiagBlockSolve:
			{
				string code = optarg;
				if (code.compare("inv") == 0)
					BlockDiagonalSolver::SmootherMethod = BlockDiagonalSolver::DefaultMethod = DiagBlockSolveMethod::Inverse;
				else if (code.compare("lu") == 0)
					BlockDiagonalSolver::SmootherMethod = BlockDiagonalSolver::DefaultMethod = DiagBlockSolveMethod::LU;
				else
					argument_error("unknown -diag-block-solve code '" + code + "'. Check -diag-block-solve argument.");
				break;
			}
			case OPT_ChebyshevRatio:
				BlockChebyshev::DefaultRatio = atof(optarg);
				if (!(BlockChebyshev::DefaultRatio > 1))
					argument_error("-cheb-ratio argument must be > 1.");
				break;
			case OPT_GaussSeidelL1:
				args.Solver.MG.L1Theta = atof(optarg);
				if (!(args.Solver.MG.L1Theta >= 0))
					argument_error("-gs-l1 argument must be >= 0.");
				break;
			case OPT_Restart:
				args.Solver.Restart = atoi(optarg);
				break;
			case OPT_BiHarmonicSolver:
				args.Solver.BiHarmonicSolverCode = optarg;
				break;
			case OPT_BiHarmonicPreconditioner:
				args.Solver.BiHarmonicPreconditionerCode = optarg;
				break;
			case OPT_BiHarmonicPrecondSolver:
				args.Solver.BiHarmonicPrecSolverCode = optarg;
				break;
			case OPT_BiHarmonicPrecSolverTol:
				args.Solver.BiHarmonicPrecSolverTol = atof(optarg);
				break;
			case OPT_BiHarmonicPrecSolverMaxIter:
				args.Solver.BiHarmonicPrecSolverMaxIter = atoi(optarg);
				if (args.Solver.BiHarmonicPrecSolverMaxIter < 1)
					argument_error("-bihar-prec-solver-max-iter argument must be > 0.");
				break;
			case OPT_IterL2Error:
				args.Solver.ComputeIterL2Error = true;
				break;
			case OPT_BiHarReconstructBoundary:
				args.Solver.BiHarReconstructBoundary = atoi(optarg);
				break;
			case OPT_NeighbourhoodDepth:
				args.Solver.NeighbourhoodDepth = atoi(optarg);
				break;
			case OPT_PatchSize:
				args.Solver.PatchSize = atoi(optarg);
				break;

			//---------------//
			//   Multigrid   //
			//---------------//

			case OPT_MGCycle:
			{
				defaultCycle = false;
				string s(optarg);
				regex pattern("^([vwkVWK]),([[:digit:]]+),([[:digit:]]+)(,([*+-])([[:digit:]]+))?$");
				smatch matches;

				if (std::regex_search(s, matches, pattern))
				{
					char cycleLetter = matches.str(1)[0];
					if (cycleLetter == 'v' || cycleLetter == 'V')
					{
						args.Solver.MG.Cycle = CycleType::V;
						args.Solver.MG.WLoops = 1;
					}
					else if (cycleLetter == 'w' || cycleLetter == 'W')
					{
						args.Solver.MG.Cycle = CycleType::W;
						args.Solver.MG.WLoops = 2;
					}
					else if (cycleLetter == 'k' || cycleLetter == 'K')
					{
						args.Solver.MG.Cycle = CycleType::K;
						args.Solver.MG.WLoops = 1;
					}
					args.Solver.MG.PreSmoothingIterations = stoi(matches.str(2));
					args.Solver.MG.PostSmoothingIterations = stoi(matches.str(3));
					if (!matches.str(4).empty())
					{
						char op = matches.str(5)[0];
						args.Solver.MG.CoarseLevelChangeSmoothingOperator = op == '+' ? SmoothingChangeOperator::Add : op == '-' ? SmoothingChangeOperator::Subtract : SmoothingChangeOperator::Multiply;
						args.Solver.MG.CoarseLevelChangeSmoothingCoeff = stoi(matches.str(6));
					}
				}
				else
					argument_error("syntax error in the multigrid cycle. Check -cycle argument.");
				break;
			}
			case OPT_DisableHigherOrderReconstruction:
				args.Solver.MG.UseHigherOrderReconstruction = false;
				break;
			case OPT_DisableHeterogeneousWeighting:
				args.Solver.MG.UseHeterogeneousWeighting = false;
				break;
			case OPT_MultigridProlongationCode:
			{
				int prolongationCode = atoi(optarg);
				if (prolongationCode < 1 || prolongationCode > 9)
					argument_error("unknown prolongation code. Check -prolong argument.");
				args.Solver.MG.ProlongationCode = prolongationCode;
				break;
			}
			case OPT_PProlongationCode:
			{
				int prolongationCode = atoi(optarg);
				if (prolongationCode < 1 || prolongationCode > 2)
					argument_error("unknown p-prolongation code. Check -p-prolong argument.");
				args.Solver.MG.GMG_P_Prolong = static_cast<GMG_P_Prolongation>(prolongationCode);
				break;
			}
			case OPT_PRestrictionCode:
			{
				int restrictionCode = atoi(optarg);
				if (restrictionCode < 1 || restrictionCode > 2)
					argument_error("unknown p-restriction code. Check -p-restrict argument.");
				args.Solver.MG.GMG_P_Restrict = static_cast<GMG_P_Restriction>(restrictionCode);
				break;
			}
			case OPT_CoarseningProlongationCode:
			{
				int prolongationCode = atoi(optarg);
				if (prolongationCode < 1 || prolongationCode > 10)
					argument_error("unknown prolongation code. Check -coarsening-prolong argument.");
				args.Solver.MG.CoarseningProlongationCode = prolongationCode;
				break;
			}
			case OPT_FaceProlongationCode:
			{
				int prolongationCode = atoi(optarg);
				if (prolongationCode < 1 || prolongationCode > 3)
					argument_error("unknown face prolongation code. Check -face-prolong argument.");
				args.Solver.MG.FaceProlongationCode = prolongationCode;
				break;
			}
			case OPT_HPConfig:
			{
				defaultHPCoarseningStgy = false;
				int code = atoi(optarg);
				if (code == 1)
					args.Solver.MG.HP_CS = HP_CoarsStgy::H_only;
				else if (code == 2)
				{
					args.Solver.MG.HP_CS = HP_CoarsStgy::P_then_H;
					args.Solver.MG.P_CS = P_CoarsStgy::Minus2;
					args.Solver.MG.GMG_P_Prolong = GMG_P_Prolongation::Injection;
					args.Solver.MG.GMG_P_Restrict = GMG_P_Restriction::RemoveHigherOrders;
				}
				else if (code == 3)
				{
					args.Solver.MG.HP_CS = HP_CoarsStgy::P_then_H;
					args.Solver.MG.P_CS = P_CoarsStgy::Minus2;
					args.Solver.MG.GMG_P_Prolong = GMG_P_Prolongation::H_Prolongation;
					args.Solver.MG.GMG_P_Restrict = GMG_P_Restriction::P_Transpose;
				}
				else if (code == 4)
				{
					args.Solver.MG.HP_CS = HP_CoarsStgy::HP_then_H;
					args.Solver.MG.P_CS = P_CoarsStgy::Minus1;
				}
				else if (code == 5)
				{
					args.Solver.MG.HP_CS = HP_CoarsStgy::Alternate;
					args.Solver.MG.P_CS = P_CoarsStgy::Minus2;
				}
				else
					argument_error("unknown hp-configuration code. Check -hp-config argument.");
				break;
			}
			case 'l': 
				args.Solver.MG.Levels = atoi(optarg);
				break;
			case OPT_CoarseMatrixSize:
				args.Solver.MG.MatrixMaxSizeForCoarsestLevel = atoi(optarg);
				break;
			case OPT_CoarseLevelMinRowsPerProcess:
				args.Solver.MG.CoarseLevelMinRowsPerProcess = atoi(optarg);
				break;
			case OPT_CoarseSolverMaxRowsPerProcess:
				args.Solver.CoarseSolverMaxRowsPerProcess = atoi(optarg);
				break;
			case OPT_RedistributeCoarseLevels:
				args.Solver.MG.RedistributeCoarseLevels = atoi(optarg);
				break;
			case OPT_RedistributeCoarseLevelsOnFirstNode:
				args.Solver.MG.RedistributeCoarseLevelsOnFirstNode = atoi(optarg);
				break;
			case 'w': 
				wLoops = atoi(optarg);
				if (wLoops < 1)
					argument_error("the number of loops in the W-cycle must be >= 1. Check -w argument.");
				break;
			case 'g': 
				args.Solver.MG.UseGalerkinOperator = atoi(optarg);
				defaultCoarseOperator = false;
				break;
			case OPT_Smoothers:
			{
				string s(optarg);
				auto pos = s.find(",");
				string preCode = s.substr(0, pos);
				if (!SmootherFactory::FromCode(preCode, args.Solver.MG.PreSmoother))
					argument_error("unknown smoother '" + preCode + "'. Check -smoothers argument.");
				if (pos != string::npos) // "," found
				{
					string postCode = s.substr(pos + 1);
					if (!SmootherFactory::FromCode(postCode, args.Solver.MG.PostSmoother))
						argument_error("unknown smoother '" + postCode + "'. Check -smoothers argument.");
				}
				else // "," not found
					args.Solver.MG.PostSmoother = SmootherType::Default;
				break;
			}
			case OPT_HP_CS:
			{
				defaultHPCoarseningStgy = false;
				string code = optarg;
				if (code.compare("h") == 0)
					args.Solver.MG.HP_CS = HP_CoarsStgy::H_only;
				else if (code.compare("p") == 0)
					args.Solver.MG.HP_CS = HP_CoarsStgy::P_only;
				else if (code.compare("p_h") == 0)
					args.Solver.MG.HP_CS = HP_CoarsStgy::P_then_H;
				else if (code.compare("h_p") == 0)
					args.Solver.MG.HP_CS = HP_CoarsStgy::H_then_P;
				else if (code.compare("p_hp") == 0)
					args.Solver.MG.HP_CS = HP_CoarsStgy::P_then_HP;
				else if (code.compare("hp_h") == 0)
					args.Solver.MG.HP_CS = HP_CoarsStgy::HP_then_H;
				else if (code.compare("hp_p") == 0)
					args.Solver.MG.HP_CS = HP_CoarsStgy::HP_then_P;
				else if (code.compare("alt") == 0)
					args.Solver.MG.HP_CS = HP_CoarsStgy::Alternate;
				else
					argument_error("unknown hp-coarsening strategy code '" + code + "'. Check -hp-cs argument.");
				break;
			}
			case OPT_H_CS:
			{
				string coarseningStgyCode = optarg;
				if (coarseningStgyCode.compare("s") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::StandardCoarsening;
				else if (coarseningStgyCode.compare("r") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::GMSHSplittingRefinement;
				else if (coarseningStgyCode.compare("b") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::BeyRefinement;
				else if (coarseningStgyCode.compare("m") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::IndependentRemeshing;
				else if (coarseningStgyCode.compare("n") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::AgglomerationCoarseningByFaceNeighbours;
				else if (coarseningStgyCode.compare("mn") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::MultipleAgglomerationCoarseningByFaceNeighbours;
				else if (coarseningStgyCode.compare("dpa") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::DoublePairwiseAggregation;
				else if (coarseningStgyCode.compare("mpa") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::MultiplePairwiseAggregation;
				else if (coarseningStgyCode.compare("vr") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::AgglomerationCoarseningByVertexRemoval;
				else if (coarseningStgyCode.compare("mcf") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::AgglomerationCoarseningByMostCoplanarFaces;
				else if (coarseningStgyCode.compare("cc") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::AgglomerationCoarseningByClosestCenter;
				else if (coarseningStgyCode.compare("clf") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::AgglomerationCoarseningByClosestFace;
				else if (coarseningStgyCode.compare("li") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::AgglomerationCoarseningByLargestInterface;
				else if (coarseningStgyCode.compare("seed") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::AgglomerationCoarseningBySeedPoints;
				else if (coarseningStgyCode.compare("vn") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::AgglomerationCoarseningByVertexNeighbours;
				else if (coarseningStgyCode.compare("f") == 0)
					args.Solver.MG.H_CS = H_CoarsStgy::FaceCoarsening;
				else
					argument_error("unknown coarsening strategy code '" + coarseningStgyCode + "'. Check -cs argument.");
				break;
			}
			case OPT_P_CS:
			{
				string code = optarg;
				if (code.compare("-1") == 0)
					args.Solver.MG.P_CS = P_CoarsStgy::Minus1;
				else if (code.compare("-2") == 0)
					args.Solver.MG.P_CS = P_CoarsStgy::Minus2;
				else if (code.compare("/2") == 0)
					args.Solver.MG.P_CS = P_CoarsStgy::DivideBy2;
				else if (code.compare("=0") == 0)
					args.Solver.MG.P_CS = P_CoarsStgy::DirectToLow;
				else
					argument_error("unknown p-coarsening strategy code '" + code + "'. Check -p-cs argument.");
				break;
			}
			case OPT_FaceCoarseningStrategy:
			{
				string fcsCode = optarg;
				if (fcsCode.compare("c") == 0)
					args.Solver.MG.FaceCoarseningStgy = FaceCoarseningStrategy::InterfaceCollapsing;
				else if (fcsCode.compare("n") == 0)
					args.Solver.MG.FaceCoarseningStgy = FaceCoarseningStrategy::None;
				else if (fcsCode.compare("i") == 0)
					args.Solver.MG.FaceCoarseningStgy = FaceCoarseningStrategy::InterfaceCollapsingAndTryAggregInteriorToInterfaces;
				else
					argument_error("unknown face coarsening strategy code '" + fcsCode + "'. Check -fcs argument.");
				break;
			}
			case OPT_NumberOfMeshes:
				args.Solver.MG.NumberOfMeshes = atoi(optarg);
				break;
			case OPT_CoarseSolver:
			{
				defaultCoarseSolver = false;
				string code = optarg;
				args.Solver.MG.CoarseSolverCode = code;
				break;
			}
			case OPT_BoundaryFaceCollapsing:
			{
				string code = optarg;
				if (code.compare("d") == 0)
					args.Solver.MG.BoundaryFaceCollapsing = FaceCollapsing::Disabled;
				else if (code.compare("c") == 0)
					args.Solver.MG.BoundaryFaceCollapsing = FaceCollapsing::OnlyCollinear;
				else if (code.compare("p") == 0)
					args.Solver.MG.BoundaryFaceCollapsing = FaceCollapsing::ByPairs;
				else if (code.compare("m") == 0)
					args.Solver.MG.BoundaryFaceCollapsing = FaceCollapsing::Max;
				else
					argument_error("unknown boundary face collapsing code '" + code + "'. Check -bfc argument.");
				break;
			}
			case OPT_ReEntrantCornerManagement:
			{
				string code = optarg;
				if (code.compare("d") == 0)
					args.Solver.MG.ReEntrantCornerManagement = ReEntrantCornerMgmt::Disabled;
				else if (code.compare("f") == 0)
					args.Solver.MG.ReEntrantCornerManagement = ReEntrantCornerMgmt::AgglomerateFirst;
				else
					argument_error("unknown re-entrant corner management code '" + code + "'. Check -rcm argument.");
				break;
			}
			case OPT_CoarseningFactor:
				args.Solver.MG.CoarseningFactor = atof(optarg);
				break;
			case OPT_KCycleMinimumOperatorReduction:
				args.Solver.MG.KCycleMinimumOperatorReduction = atof(optarg);
				break;
			case OPT_UAMGNonsymmetric:
				args.Solver.MG.UAMGNonsymmetric = true;
				break;
			case OPT_UAMGMixedPrecision:
				args.Solver.MG.UAMGMixedPrecision = true;
				break;
			case OPT_UAMGLibraryDefaults:
				args.Solver.UAMGLibraryDefaults = true;
				break;
			case OPT_UAMGBlockCSRStorage:
				args.Solver.MG.UAMGBlockCSRStorage = true;
				break;
			case OPT_UAMGCollapseBoundaryFaces:
				args.Solver.MG.UAMGCollapseBoundaryFaces = true;
				break;
			case OPT_CoarseN:
				args.Solver.MG.CoarseN = stoul(optarg, nullptr, 0);
				break;
			case OPT_ApproxL2ProjSubtriangulationMethod:
			{
				string code = optarg;
				if (code.compare("bary") == 0)
					args.Solver.MG.SubtriangulationMethodForApproxL2Proj = PolygonalTriangulation::Barycentric;
				else if (code.compare("wco") == 0)
					args.Solver.MG.SubtriangulationMethodForApproxL2Proj = PolygonalTriangulation::OneVertex;
				else
					argument_error("unknown subtriangulation method '" + code + "'. Check -subtri-meth argument.");
				break;
			}
			case OPT_ApproxL2ProjNSubtriangulations:
				args.Solver.MG.NSubtriangulationsForApproxL2Proj = atoi(optarg);
				break;

			//----------------//
			//      Misc      //
			//----------------//

			case 'h':
				print_usage();
				exit(EXIT_SUCCESS);
				break;
			case OPT_Threads:
				Parallelism::SetNThreads(atoi(optarg));
				break;
			case OPT_SolverThreads:
				Parallelism::RequestedSolverNThreads() = atoi(optarg);
				break;
			case OPT_Reproducibility:
			{
				string code = optarg;
				auto mode = find(begin(ReproducibilityCodes), end(ReproducibilityCodes), code);
				if (mode == end(ReproducibilityCodes))
					argument_error("unknown -reproducibility code '" + code + "': none, on-fixed-nthreads or on-any-nthreads.");
				args.Solver.Reproducibility = (ReproducibilityMode)(mode - begin(ReproducibilityCodes));
				break;
			}
			case OPT_Export:
			{
				vector<string> exports = Utils::Explode(optarg, ',');
				for (string code : exports)
				{
					if (code.compare("lsys") == 0)
						args.Actions.Export.LinearSystem = true;
					else if (code.compare("amat") == 0)
						args.Actions.Export.AssemblyTermMatrices = true;
					else if (code.compare("mesh") == 0)
						args.Actions.Export.MeshToMatlab = true;
					else if (code.compare("solvect") == 0)
						args.Actions.Export.SolutionVectors = true;
					else if (code.compare("solgmsh") == 0)
						args.Actions.Export.SolutionToGMSH = true;
					else if (code.compare("exsolgmsh") == 0)
						args.Actions.Export.ExactSolutionToGMSH = true;
					else if (code.compare("errgmsh") == 0)
						args.Actions.Export.ErrorToGMSH = true;
					else if (code.compare("abserrgmsh") == 0)
						args.Actions.Export.AbsErrorToGMSH = true;
					else if (code.compare("sourcegmsh") == 0)
						args.Actions.Export.SourceToGMSH = true;
					else if (code.compare("iter") == 0)
						args.Actions.Export.Iterations = true;
					else if (code.compare("iterres") == 0)
						args.Actions.Export.IterationResiduals = true;
					else if (code.compare("iterl2err") == 0)
						args.Actions.Export.IterationL2Errors = true;
					else if (code.compare("mg") == 0)
						args.Actions.Export.MultigridComponents = true;
					else if (code.compare("mgit") == 0)
						args.Actions.Export.MultigridIterationVectors = true;
					else
						argument_error("unknown export option '" + code + "'.");
				}
				break;
			}
			case OPT_DoNotSolve:
				args.Actions.SolveLinearSystem = false;
				break;
			case OPT_DoNotComputeErrors:
				args.Actions.ComputeErrors = false;
				break;
			case OPT_NoCache:
				args.Actions.UseCache = false;
				break;
			case OPT_CacheDirectory:
				args.CacheDirectory = optarg;
				break;
			case OPT_GMSHLog:
				args.Actions.GMSHLogEnabled = true;
				break;
			case 'o': 
				args.OutputDirectory = optarg;
				break;
			case OPT_VisuTolerance:
				args.Actions.Export.VisuTolerance = atof(optarg);
				break;
			case OPT_VisuMaxRefinements:
				args.Actions.Export.VisuMaxRefinements = atoi(optarg);
				break;

			//-----------------------------//
			//      Developer options      //
			//-----------------------------//

			case OPT_UnitTests:
				args.Actions.UnitTests = true;
				break;
			case OPT_Option1:
				args.Actions.Option1 = atoi(optarg);
				break;
			case OPT_Option2:
				args.Actions.Option2 = atoi(optarg);
				break;
			case OPT_DoubleParam1:
				args.Actions.DoubleParam1 = atof(optarg);
				break;
			case OPT_PrintDebug:
				args.Actions.PrintDebug = true;
				break;
			default:
			{
				string character(1, option);
				argument_error("unknown option '" + character + "'.");
			}
		}
	}

	if (wLoops != -1)
		args.Solver.MG.WLoops = wLoops;

	ApplyProgramArgumentDefaults(args, defaultRelativeCellPolyDegree, defaultTol2, defaultCycle, defaultCoarseOperator, defaultCoarseSolver, defaultHPCoarseningStgy);
	FileSystem::CreateDirectoryIfNotExist(args.OutputDirectory); // ./out by default, or -o

	//------------------------------------------//
	//             Launch program               //
	//------------------------------------------//

	Program* program = nullptr;
	if (args.Problem.Dimension == 1)
#ifdef ENABLE_1D
		program = new ProgramDim<1>();
#else
		Utils::FatalError("To use 1D, recompile with the option ENABLE_1D");
#endif
	else if (args.Problem.Dimension == 2)
#ifdef ENABLE_2D
		program = new ProgramDim<2>();
#else
		Utils::FatalError("To use 2D, recompile with the option ENABLE_2D");
#endif
	else if (args.Problem.Dimension == 3)
#ifdef ENABLE_3D
		program = new ProgramDim<3>();
#else
		Utils::FatalError("To use 3D, recompile with the option ENABLE_3D");
#endif

	try
	{
		program->Start(args);
	}
	catch (const fhhos4::Error&) // Utils::FatalError(): handled by main()
	{
		throw;
	}
	catch (exception* e) // some exceptions of the code are thrown as pointers
	{
		string error(e->what());
		Utils::FatalError("Unhandled exception: " + error);
	}
	catch (const exception& e)
	{
		string error(e.what());
		Utils::FatalError("Unhandled exception: " + error);
	}

	delete program;

	cout << "----------------- SUCCESSFUL TERMINATION ----------------" << endl;
    return EXIT_SUCCESS;
}

int main(int argc, char* argv[])
{
	// On several processes (mpiexec), the messages of the first one only; the errors of all of them (stderr)
	MPIEnvironment mpi(argc, argv);
	const Communicator& world = mpi.World();
	CurrentCommunicator current(world);
	if (!world.IsRoot())
		cout.rdbuf(nullptr);
	try
	{
		return Run(argc, argv);
	}
	catch (const fhhos4::Error& e) // Utils::FatalError()
	{
		if (world.IsRoot())
		{
			cout << Utils::BeginRed << "Error: " << e.what() << Utils::EndColor << endl;
			cout << "------------------------- FAILURE -------------------------" << endl;
		}
		else
			cerr << Utils::BeginRed << "Error (process " << world.Rank() << "): " << e.what() << Utils::EndColor << endl;
		// An error usually occurs on all the processes: they then end normally, MPI finalized, and mpiexec delivers all
		// their output (MPI_Abort() could cut it: ProgramMPI_PartitionCache_OtherNumber_np3 lost its message). An error
		// of some processes only, the others not there within 2 s: these end all of them.
		if (world.IsDistributed() && !mpi.AllReach(chrono::seconds(2)))
			MPIEnvironment::Abort(EXIT_FAILURE);
		return EXIT_FAILURE;
	}
}
