// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Pierre Matalon
#pragma once
#include <cstdint>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>
#include <Eigen/Core>
#include <Eigen/SparseCore>
#include "fhhos4_error.h"
#include "fhhos4_version.h"
#if FHHOS4_MPI
#include <mpi.h>
#endif

// fhhos4: the algebraic multigrid of fhhos4 for hybrid discretizations (HHO, HDG...) of diffusion problems, scalar or
// vector-valued (Solver::VectorComponents, e.g. the vector Laplacian), the Uncondensed AMG (U-AMG) of
//   D. A. Di Pietro, F. Hülsemann, P. Matalon, P. Mycek, U. Rüde, "Algebraic multigrid preconditioner for statically
//   condensed systems arising from lowest-order hybrid discretizations", SIAM J. Sci. Comput. (2023),
// extended to k >= 1.
// Solves a hybrid system (cell and face unknowns), symmetric positive definite (SetupSym()) or not
// (SetupNonSym(), e.g. convection-diffusion),
//     [ A_TT  A_TF ] [x_T]   [b_T]
//     [ A_FT  A_FF ] [x_F] = [b_F],
// by static condensation: the AMG solves the condensed system A x_F = b, A = A_FF - A_FT A_TT^{-1} A_TF and
// b = b_F - A_FT A_TT^{-1} b_T: SetupSym() or SetupNonSym() with the blocks, then Solve(b_T, b_F, x_T, x_F).
// The library condenses the system and computes the cell unknowns: no static condensation in the calling code.
// See README_library.md.
//
// The Krylov method preconditioned by the AMG is part of the library (Solver::Krylov): with the default K-cycle, the AMG
// is a non-linear preconditioner (it solves the coarse levels with inner FCG or GCR iterations), which requires a
// flexible Krylov method: the flexible conjugate gradient (FCG, the default for a symmetric matrix) or GCR. It can also
// precondition a Krylov method of the calling code on the condensed system (CondenseRHS(), the products by
// ApplyCondensedMatrix(), then SolveCellUnknowns()): Krylov::None, MaxIterations = 1, and Solve(r, z) with z zero, one
// cycle. With the K-cycle, that
// method must be flexible (FCG, FGMRES); V- and W-cycles allow any method (CG, GMRES), but perform poorly.
//
// The inputs are Eigen objects, read in place, never copied nor converted: the sparse matrices in the format of the
// library, fhhos4::SparseMatrix (row-major, with the index type SparseIndex) or an Eigen::Map of one, the vectors as
// Eigen vectors. Another Eigen sparse matrix (column-major, another index type) converts by Eigen, a copy in the
// calling code: fhhos4::SparseMatrix B = A; (a symmetric column-major one: TransposedView(), no copy). Assembling the
// matrices in the format of the library avoids the copies. The helpers at the end of this file extract the blocks
// from the monolithic matrix of the system (copies).
//
// The functions compiled in the shared library fhhos4 take arrays only: the Eigen objects of this header are those of
// the calling code, compiled with its own version of Eigen (the inline functions of this header give their arrays to
// the library). The library never allocates memory that the calling code frees, nor the other way around.
//
// Compiled with MPI (FHHOS4_MPI, -DENABLE_MPI=ON), a Solver works on the processes of its communicator (Solver::Comm;
// without it, on the calling process alone, as without MPI), on a system distributed by rows: each process gives the
// rows of its own cells and faces, the columns of the faces numbered locally, its own faces first, then the other faces
// of its cells (its ghosts), whose global numbers it gives too (GhostGlobalNumbers); the same for the columns of the
// cells of A_FT (non-symmetric). See the setups below, and library/doc/mpi.md.
namespace fhhos4
{
	// The index type of the sparse matrices of the library: int (32 bits), or 64 bits if fhhos4 is compiled with
	// -DENABLE_64BIT_INDEX=ON
	using SparseIndex = FHHOS4_SPARSE_INDEX;

	// The sparse matrices of the library: Eigen's, row-major, with the index type SparseIndex, compressed. The setups
	// read them in place, or an Eigen::Map of one (SparseMatrixMap), e.g. of the arrays of another code.
	using SparseMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor, SparseIndex>;

	// A sparse matrix in the format of the library on arrays it doesn't own (no copy): e.g. TransposedView(),
	// Solver::CondensedMatrix()
	using SparseMatrixMap = Eigen::Map<const SparseMatrix>;

	namespace detail
	{
		// The vectors given to the compiled functions: the arrays of the calling code's vectors, read (or written) in place
		struct ConstVectorView
		{
			const double* Data;
			std::int64_t Size;
		};

		struct VectorView
		{
			double* Data;
			std::int64_t Size;
		};

		// The near null space vectors: the columns of a dense column-major matrix, read in place
		struct ConstMatrixView
		{
			const double* Data;
			std::int64_t Rows;
			std::int64_t Cols;
			std::int64_t OuterStride; // between the first coefficients of two consecutive columns
		};
	}

	// The implementation: the arrays given to the compiled functions, and what they return (the Python module uses them
	// too, on the arrays of NumPy)
	namespace detail
	{
		// A sparse matrix in the CSR format (compressed sparse row), not owned: arrays read in place. The non-zeros of the
		// row i are (ColumnIndices[p], Values[p]) for RowPointers[i] <= p < RowPointers[i + 1], with RowPointers[0] = 0 and
		// the columns strictly increasing in each row (no duplicates). RowPointer and Column: std::int32_t or
		// std::int64_t, independently.
		template <typename RowPointer, typename Column>
		struct BasicCSRView
		{
			static_assert((std::is_same<RowPointer, std::int32_t>::value || std::is_same<RowPointer, std::int64_t>::value) &&
			              (std::is_same<Column, std::int32_t>::value || std::is_same<Column, std::int64_t>::value),
			              "fhhos4: the indices are std::int32_t or std::int64_t");

			std::int64_t Rows = 0;
			std::int64_t Cols = 0;
			const RowPointer* RowPointers = nullptr; // Rows + 1
			const Column* ColumnIndices = nullptr;   // RowPointers[Rows]
			const double* Values = nullptr;          // RowPointers[Rows]

			BasicCSRView() = default;

			BasicCSRView(std::int64_t rows, std::int64_t cols, const RowPointer* rowPointers, const Column* columnIndices, const double* values)
				: Rows(rows), Cols(cols), RowPointers(rowPointers), ColumnIndices(columnIndices), Values(values)
			{}

			std::int64_t NonZeros() const
			{
				return RowPointers ? (std::int64_t)RowPointers[Rows] : 0;
			}
		};

		// The matrices of the setups: the index type of the library
		using CSRView = BasicCSRView<SparseIndex, SparseIndex>;

		// The arrays of an Eigen sparse matrix (compressed, row-major, of doubles, with the indices Index), read in place
		template <typename Index, typename Derived>
		BasicCSRView<Index, Index> View(const Eigen::SparseCompressedBase<Derived>& M)
		{
			if (!M.isCompressed())
				throw Error("fhhos4: the Eigen matrix is not compressed: call its makeCompressed() first.");
			return BasicCSRView<Index, Index>(M.rows(), M.cols(), M.outerIndexPtr(), M.innerIndexPtr(), M.valuePtr());
		}

		// The arrays of a matrix given to a setup: an Eigen sparse matrix in the format of the library, read in place
		template <typename Derived>
		CSRView LibraryView(const Eigen::SparseCompressedBase<Derived>& M)
		{
			constexpr bool format = Derived::IsRowMajor && std::is_same<typename Derived::StorageIndex, SparseIndex>::value;
			static_assert(format, "fhhos4: the matrices are given in the format of the library: fhhos4::SparseMatrix (row-major, with the index type fhhos4::SparseIndex), or an Eigen::Map of one. Convert this one by Eigen (a copy): fhhos4::SparseMatrix B = A; or, if it is symmetric and column-major, view it with fhhos4::TransposedView(A) (no copy).");
			static_assert(std::is_same<typename Derived::Scalar, double>::value, "fhhos4: matrices of doubles only");
			if constexpr (format)
				return View<SparseIndex>(M);
			else
				return CSRView();
		}

		// A sparse matrix in the CSR format of the library, owned by the library (allocated and freed by it): the result of
		// the compiled helpers that copy
		class FHHOS4_API CSRMatrix
		{
		public:
			struct Impl; // defined in the library

			CSRMatrix();
			explicit CSRMatrix(std::unique_ptr<Impl> impl);
			~CSRMatrix();
			CSRMatrix(CSRMatrix&&) noexcept;
			CSRMatrix& operator=(CSRMatrix&&) noexcept;
			CSRMatrix(const CSRMatrix&) = delete;
			CSRMatrix& operator=(const CSRMatrix&) = delete;

			CSRView View() const&; // 0 x 0 if empty
			CSRView View() const&& = delete;

		private:
			std::unique_ptr<Impl> _impl;
		};

		// A copy, owned by the calling code: an Eigen matrix
		inline SparseMatrix ToEigen(const CSRMatrix& M)
		{
			CSRView v = M.View();
			return SparseMatrix(SparseMatrixMap(v.Rows, v.Cols, v.NonZeros(), v.RowPointers, v.ColumnIndices, v.Values));
		}
	}

	// On several processes (MPI): the global numbers of the ghosts of a process (the faces, or cells, of its rows owned by
	// other processes), in the order of their local numbers (after those of its own faces, or cells), read in place. The
	// global numbers: the faces of the process of rank 0 first, then those of the process of rank 1, etc., each process's
	// in the order of its local numbers (so that the faces of each process are numbered contiguously). Any order of the
	// ghosts, no repetition.
	struct GhostGlobalNumbers
	{
		std::int64_t Count = 0;
		const std::int64_t* Numbers = nullptr; // Count

		GhostGlobalNumbers() = default;
		GhostGlobalNumbers(std::int64_t count, const std::int64_t* numbers)
			: Count(count), Numbers(numbers)
		{}
		// From a contiguous container of std::int64_t (std::vector, std::span, Eigen vector...), implicitly:
		// SetupSym(..., faceGhostGlobalNumbers)
		template <typename Container, typename = std::enable_if_t<std::is_convertible_v<decltype(std::declval<const Container&>().data()), const std::int64_t*>>>
		GhostGlobalNumbers(const Container& numbers)
			: Count((std::int64_t)numbers.size()), Numbers(numbers.data())
		{}
	};

	// The Krylov method preconditioned by one cycle of the AMG (Solver::Krylov)
	enum class Krylov
	{
		Default,  // FCG for a symmetric matrix (SetupSym...()), GCR otherwise (SetupNonSym...())
		FCG,      // flexible conjugate gradient, FCG(Restart) (fhhos4 -s fcguamg), for a symmetric positive definite matrix
		GCR,      // GCR(Restart), generalized conjugate residual restarted every Restart iterations, Notay's economical
		          // version (fhhos4 -s gcruamg). Minimizes the residual norm: for any matrix
		None      // the cycles of the AMG alone, as a stationary iterative method (fhhos4 -s uamg): slower at k >= 1. With
		          // MaxIterations = 1: one cycle, the preconditioner of a Krylov method of the calling code
	};

	// The multigrid cycle (Solver::Cycle)
	enum class Cycle
	{
		V,
		W,
		K // K-cycle: each coarse level is solved by 2 iterations of FCG, or of GCR with Krylov::GCR or a non-symmetric
		  // matrix. Non-linear: a Krylov method around it must be flexible (FCG, GCR, FGMRES)
	};

	// The polynomial space of the bases of the cells and faces (Solver::PolynomialSpace)
	enum class PolynomialSpace
	{
		P,       // P^k: the polynomials of degree at most k; (k + n)! / (k! n!) functions in n variables
		Q,       // Q^k: the polynomials of degree at most k in each variable (tensor products, on quadrilaterals and
		         // hexahedra); (k + 1)^n functions in n variables
		Inferred // not set (the default): determined by the setup from the blocks (see Solver::Dimension)
	};

	// The p-coarsening (Solver::PCoarsening): the degrees of the p-levels, from FaceDegree down to 0, before the h-levels
	// (aggregation) of degree 0. A p-level of degree d keeps the first functions of each block of the finer level: those
	// of the polynomials of degree <= d (P^d, or Q^d: see PolynomialSpace) if the bases are ordered by degree.
	enum class PCoarsening
	{
		Minus2, // k, k - 2, ..., 0 (fhhos4 -p-cs -2)
		Minus1, // k, k - 1, ..., 0 (-p-cs -1)
		ToZero  // k, 0 (-p-cs =0): the only p-level keeps the first function of each block, the constant one (the first
		        // VectorComponents): for bases not ordered by degree. Usually more iterations than the others at k >= 3
	};

	// The prolongation of the h-coarsening (Solver::Prolongation): the faces of the boundary of an aggregate of cells take
	// the value of their coarse face; the faces interior to it (removed on the coarse level) get theirs from them:
	enum class Prolongation
	{
		HarmonicExtension, // the default: the solution of their rows of the condensed matrix, the faces of the boundary
		                   // given. No value of the cells, whose bases then only enter the choice of the aggregates; a
		                   // shorter setup (fhhos4 -coarsening-prolong 10)
		Reconstruction     // the paper's: the value of the coarse cell, reconstructed from its faces (the inverse of the
		                   // static condensation), then one damped Jacobi iteration of the condensed matrix on these
		                   // faces (fhhos4 -coarsening-prolong 6, the program's default)
	};

	// The smoothers (Solver::PreSmoother and PostSmoother; fhhos4 -smoothers). The blocks: one per face. The Gauss-Seidel
	// smoothers are sequential, except the hybrid ones. On several processes (MPI), they are Gauss-Seidel in each
	// process (each thread for the hybrid ones), Jacobi between the processes (and the threads): this can diverge (e.g. in
	// 3D, degree >= 2), except in the l1 ones.
	enum class Smoother
	{
		Default,                        // chosen by the setup (see Solver::PreSmoother and PostSmoother)
		BlockGaussSeidel,               // bgs
		BackwardBlockGaussSeidel,       // rbgs
		SymmetricBlockGaussSeidel,      // sbgs: forward then backward
		L1BlockGaussSeidel,             // l1bgs: BlockGaussSeidel in l1 Gauss-Seidel (Baker et al., SISC 2011): the diagonal of
		                                // the rows coupled to other processes increased by Solver::L1Theta (1/2) times the
		                                // sum of the |a_ij| of these couplings, which keeps it convergent whatever the
		                                // partition. Sequential in each process: its results don't depend on the number of
		                                // threads. On 1 process: BlockGaussSeidel
		L1BackwardBlockGaussSeidel,     // l1rbgs
		HybridBlockGaussSeidel,         // hbgs: Gauss-Seidel in the rows of each thread, Jacobi between the threads:
		                                // parallel, except on the levels where the rows of the threads are poorly
		                                // separated; the results depend on the number of threads, not on the run. On 1
		                                // thread: BlockGaussSeidel
		HybridBackwardBlockGaussSeidel, // hrbgs
		L1HybridBlockGaussSeidel,       // l1hbgs: HybridBlockGaussSeidel in l1 Gauss-Seidel (Baker et al., SISC 2011): the
		                                // diagonal of the rows coupled to other threads or processes increased by
		                                // Solver::L1Theta (1/2) times the sum of the |a_ij| of these couplings, which keeps
		                                // it convergent whatever the partition (also at degree 0, the scalar blocks). On 1
		                                // thread and 1 process: BlockGaussSeidel
		L1HybridBackwardBlockGaussSeidel, // l1hrbgs
		DampedBlockJacobi,              // bj23: block Jacobi damped by 2/3. Parallel
		BlockChebyshevFirstKind,        // bcheb: block Chebyshev, a polynomial in D^-1 A (D: the block diagonal) whose
		                                // degree is the number of smoothing iterations (each one, a block Jacobi
		                                // iteration with its own damping factor), minimal on [lambdaMax/10, lambdaMax].
		                                // Parallel, and its results don't depend on the number of threads. Symmetric
		                                // positive definite matrices only
		BlockChebyshevFourthKind        // bcheb4: the same, of the fourth kind (Lottes 2023): no lower bound to choose
	};

	// The solver of the coarsest level (Solver::CoarseSolver). On several processes (MPI), the factorizations are MUMPS's,
	// distributed over the processes; in the reproducible modes (Solver::Reproducibility), the coarse matrix gathered on
	// the process of rank 0 and factorized there.
	enum class CoarseSolver
	{
		Default,  // Cholesky for a symmetric matrix (SetupSym...()), LU otherwise (SetupNonSym...())
		Cholesky, // sparse Cholesky factorization, for a symmetric positive definite matrix
		LU,       // sparse LU factorization
		MUMPS     // MUMPS's sparse factorization: LDL^T for a symmetric matrix (positive definite), LU otherwise. Needs
		          // the library compiled with MUMPS (ENABLE_MUMPS; always with MPI). On several processes, its solutions
		          // vary from run to run at the rounding level: refused in the reproducible modes
	};

	// The reproducibility of the solution (Solver::Reproducibility): the same solution, bit for bit, from run to run, given
	// the same binary, machine, matrix, parameters and number of processes (each process aggregates its own cells: the
	// solution depends on the partition; with Solver::RedistributeCoarseLevelsOnFirstNode, also the same mapping of the
	// processes onto the nodes). The parallel algorithms that would break it are replaced, the fastest within it. Not
	// covered: MPI's reductions, deterministic in practice but not by the MPI standard.
	enum class ReproducibilityMode
	{
		None,            // no guarantee: the fastest. On several processes, MUMPS's coarse solve varies from run to run at
		                 // the rounding level
		OnFixedNThreads, // on the same number of threads per process: on several processes, the coarse matrix gathered on
		                 // the process of rank 0 and factorized there (CoarseSolver Default, Cholesky or LU; MUMPS refused),
		                 // a serial step
		OnAnyNThreads    // on any number of threads: also the default smoother for a non-symmetric matrix
		                 // L1BlockGaussSeidel (sequential in each process; the hybrid smoothers refused)
	};

	struct Result
	{
		int Iterations = 0;
		double RelativeResidual = 0; // |b - A x| / |b|, in the condensed system
		bool Converged = false;      // RelativeResidual < Tolerance
	};

	// Set the parameters, then call a setup function, then Solve(). The parameters are read by the setup (Tolerance and
	// MaxIterations by Solve()). The defaults are those of the program fhhos4 (-s fcguamg), used in the papers, except the
	// smoothers (PreSmoother, and the number of its iterations), the prolongation (Prolongation) and the precision of the
	// levels (MixedPrecision).
	// Not thread-safe: one object must not be used by several threads at the same time.
	class FHHOS4_API Solver
	{
	public:
		//------------- Discretization: to set -------------//

		// Those not set (-1, PolynomialSpace::Inferred: the defaults) are inferred by the setup from the stored entries of
		// A_TT and A_TF, their pattern, not their values: the DoFs per cell and per face (the same in every cell and face;
		// the zeros inside the blocks of each cell must be stored; a face between two cells, on several processes two
		// cells of the same process), which give the dimension, the space and the degrees. Any ambiguity is an error, whose
		// message names the parameter to set: DoFs that fit discretizations needing different solvers (e.g. 64 per cell and
		// 9 per face: Q in 3D at k = 2, l = 3, or in 2D at k = 8, l = 7, whose p-levels differ); and so are DoFs that fit
		// none. The setup writes the values found into these members (printed at Verbosity >= 1), which later setups then
		// read: no inference. Dimension and the degrees set, the space alone is inferred, from the stored entries
		// too: Q if they show its DoFs, P otherwise.
		int Dimension = -1;  // 2 or 3
		int FaceDegree = -1; // k: degree of the polynomials on the faces
		int CellDegree = -1; // l: degree of the polynomials in the cells: k - 1, k or k + 1 (those of HHO), refused otherwise
		// The polynomial space of the cells and faces, P^l and P^k, or Q^l and Q^k: their numbers of DoFs, and those of the
		// p-levels
		fhhos4::PolynomialSpace PolynomialSpace = fhhos4::PolynomialSpace::Inferred;
		// The number of components of the unknown (>= 1): 1 for a scalar problem, n for a vector-valued one (e.g. the
		// vector Laplacian, n = Dimension). The DoFs of each cell and face block are those of the scalar basis times each
		// unit vector, interleaved by component (array of structures): phi_i e_c is the DoF n i + c of the block. The
		// coarse levels keep the functions of the near null space given to the setup: the n constants of each block
		// (the translations), or the rigid body modes of elasticity (with the rotations). Never inferred (the DoFs per
		// cell and face don't tell it): -1 (the default) is 1 if Dimension and the degrees are set (the setup writes 1),
		// and refused if one of them is inferred.
		int VectorComponents = -1;
		// The matrix is singular, its kernel spanned by the near null space given to the setup (cellNearNullSpace,
		// faceNearNullSpace): the constants (the interpolation of 1; with VectorComponents n, the constant of each
		// component: the n translations, e.g. the pure Neumann problem, the pure Neumann vector Laplacian), or all the
		// functions given beyond them (e.g. the rigid body modes: pure traction elasticity, no Dirichlet face). SetupSym()
		// only. The setup checks that these functions are in the kernel; each solve projects the condensed right-hand side
		// onto the image of the matrix (the data of a pure Neumann or pure traction problem are compatible up to the
		// rounding or quadrature errors; at Verbosity >= 1, a message if the component removed is larger). The solution is
		// defined up to an element of the kernel (a constant per component, or a rigid motion): shift it to the
		// normalization you want (e.g. zero mean).
		bool SingularMatrix = false;

		//--------------------- Solver ---------------------//

		// The Krylov method preconditioned by one cycle of the AMG. Default: FCG for a symmetric matrix, GCR otherwise.
		fhhos4::Krylov Krylov = fhhos4::Krylov::Default;
		// The number of search directions the Krylov method stores (>= 1), two vectors of the size of the face DoFs each:
		// GCR restarts every Restart iterations; FCG A-orthogonalizes each new direction against the last Restart ones
		// (truncated). -1 (default): 1 for FCG, 10 for GCR. Ignored with Krylov::None. Fewer directions take less memory,
		// but GCR with a small Restart may need more iterations, or stagnate (GCR(1) is the minimal residual method).
		int Restart = -1;
		double Tolerance = 1e-8; // stopping criterion of Solve(): |b - A x| / |b| < Tolerance
		int MaxIterations = 200; // Solve() stops after MaxIterations iterations, converged or not

		//-------------------- Multigrid -------------------//

		fhhos4::Cycle Cycle = fhhos4::Cycle::K;
		fhhos4::PCoarsening PCoarsening = fhhos4::PCoarsening::Minus2; // the degrees of the p-levels (k >= 1)
		// Number of iterations of the pre- and post-smoothers (>= 0, 0: none); -1 (default): the smoother's, 2 for the
		// Chebyshev smoothers (their degree), 1 for the others
		int PreSmoothingIterations = -1;
		int PostSmoothingIterations = -1;
		// Smoothers. PreSmoother Default: chosen by the setup:
		// - for a symmetric matrix (SetupSym...()), BlockChebyshevFourthKind: parallel, and its results don't depend
		//   on the number of threads;
		// - for a non-symmetric matrix (the Chebyshev smoothers require a symmetric one), L1HybridBlockGaussSeidel:
		//   parallel, convergent whatever the numbers of threads and processes. For convection-dominated problems,
		//   HybridBlockGaussSeidel usually takes fewer iterations; keep the l1 one if the iterations stall, e.g. in 3D at
		//   degree 2 or more, or on several processes. With ReproducibilityMode::OnAnyNThreads, L1BlockGaussSeidel
		//   (sequential in each process: the results of the hybrid ones depend on the number of threads).
		// PostSmoother Default: the adjoint of PreSmoother, which makes the cycle symmetric: the sweep in the other
		// direction for Gauss-Seidel (BackwardBlockGaussSeidel after BlockGaussSeidel, L1BackwardBlockGaussSeidel after
		// L1BlockGaussSeidel, HybridBackwardBlockGaussSeidel after HybridBlockGaussSeidel, L1HybridBackwardBlockGaussSeidel
		// after L1HybridBlockGaussSeidel, and the other way around), PreSmoother itself if it is symmetric (Chebyshev,
		// Jacobi, SymmetricBlockGaussSeidel).
		// Non-symmetric matrix (SetupNonSym...()): on a level with one-sided couplings (convection), the Gauss-Seidel
		// smoothers keep their type, block size and number of sweeps, but not their direction: all their sweeps
		// (backward and symmetric ones included) follow the downwind order of the level. Jacobi ignores it.
		fhhos4::Smoother PreSmoother = fhhos4::Smoother::Default;
		fhhos4::Smoother PostSmoother = fhhos4::Smoother::Default;
		// The l1 Gauss-Seidel smoothers (L1BlockGaussSeidel, L1HybridBlockGaussSeidel and their backward versions): the
		// diagonal of the rows coupled to other threads (the hybrid ones) or processes increased by L1Theta (>= 0) times
		// the sum of the |a_ij| of these couplings. From 1/2 (the default), convergent for a symmetric matrix whatever the
		// threads and processes; smaller values may take fewer iterations where the plain sweeps converge (0:
		// BlockGaussSeidel, HybridBlockGaussSeidel).
		double L1Theta = 0.5;
		// The prolongation of the h-coarsening: from the faces of the boundary of each aggregate to its interior faces
		fhhos4::Prolongation Prolongation = fhhos4::Prolongation::HarmonicExtension;
		// K-cycle (Cycle::K): on each coarse level, one iteration of a Krylov method preconditioned by the cycle, and a
		// second one if the first does not reduce the residual by 4. With this parameter, never a second one on a level
		// whose operator is less than this many times smaller, in bytes, than the finer level's: two visits of a level
		// less than twice smaller cost more than the finer level. It matters where the coarsening reduces the operators
		// slowly (tetrahedra, a near null space beyond the constants): faster cycles, a few more iterations. 0: no such
		// rule. Not negative.
		double KCycleMinimumOperatorReduction = 2;
		double CoarseningFactor = 3.8;     // target ratio of the numbers of cells of two successive h-levels
		int CoarseMatrixMaxRows = 1000;    // the coarsening stops when the matrix has at most this many rows (on several
		                                   // processes, in total)
#if FHHOS4_MPI
		// On several processes (Comm), the coarsening also stops when the matrix has at most this many rows per process
		// on average (0: only CoarseMatrixMaxRows): the aggregates stay within each process, so on many processes the
		// coarsest matrix cannot reach CoarseMatrixMaxRows, and the last levels would have a few rows per process.
		int CoarseLevelMinRowsPerProcess = 20;
		// On several processes, a coarsest matrix that stays on the processes (RedistributeCoarseLevels false, or the
		// coarsest level not gathered: a p-level, or a coarsening that cannot go further) is factorized and solved by
		// MUMPS on as few processes as keep at most this many of its rows on each (by default, one process up to 1000
		// rows), each gathering the rows of a group of consecutive processes: small groups gather within a node, and
		// MUMPS's solves on all the processes cost more in communication than they save. 0: MUMPS on all the processes.
		// Not negative. Not in the reproducible modes (Reproducibility), where the coarsest matrix is gathered on the
		// process of rank 0.
		int CoarseSolverMaxRowsPerProcess = 1000;
		// On several processes, true (the default): the level that would be the coarsest (CoarseMatrixMaxRows,
		// CoarseLevelMinRowsPerProcess), if an h-level, is gathered on the process of rank 0, and that process coarsens
		// it alone down to CoarseMatrixMaxRows rows, solved by the coarse solver of one process
		// (CoarseSolverMaxRowsPerProcess unused); at each visit of that level, the other processes send it their
		// residual and wait for its correction. Saves the factorization and the solves of a coarsest matrix that grows
		// with the number of processes. With the K-cycle (Cycle::K) the iterations stay the same (+0-1); with the
		// V-cycle they increase (the exact solve of the gathered level replaced by a cycle over the levels under it).
		// Allowed in the reproducible modes (Reproducibility): the gather in rank order. false: the coarsest level
		// stays on the processes (CoarseSolverMaxRowsPerProcess).
		bool RedistributeCoarseLevels = true;
		// With RedistributeCoarseLevels, on several nodes, true: the level gathered by it goes first onto the first
		// processes of the node of the process of rank 0, one per node, if it would still be coarsened on that many
		// processes; they coarsen it further together, all their exchanges within that node, down to the gather onto the
		// process of rank 0. Bounds the work of the process of rank 0 as the nodes grow, up to as many nodes as
		// processes per node. The iterations differ slightly from those of RedistributeCoarseLevels alone, and the results
		// depend on the mapping of the processes onto the nodes, not only on their number (also in the reproducible modes,
		// Reproducibility). On one node: the same as RedistributeCoarseLevels alone. Ignored without it.
		bool RedistributeCoarseLevelsOnFirstNode = false;
#endif
		// Solver of the coarsest level. Default: Cholesky for a symmetric matrix, LU otherwise. On several processes:
		// with RedistributeCoarseLevels (the default), the coarse solver of one process on the process of rank 0; a
		// coarsest level left on the processes: MUMPS's (CoarseSolverMaxRowsPerProcess), or, in the reproducible modes
		// (Reproducibility), the matrix gathered on the process of rank 0.
		fhhos4::CoarseSolver CoarseSolver = fhhos4::CoarseSolver::Default;
		// Mixed precision: the matrices of the levels of the AMG (operators, transfers, smoothers) stored and its cycles
		// run in single precision (float), but the coarsest solve: half the memory of the levels, faster cycles. The setup
		// computes in double (the same levels, rounded), and the Krylov method, the matrix A, the residuals and the
		// solution stay in double: the tolerance can be that of the double precision, usually in the iterations of the
		// double precision. With the Chebyshev and Gauss-Seidel smoothers (all but DampedBlockJacobi), symmetric or not;
		// otherwise the levels are in double, as with false.
		bool MixedPrecision = true;
		// The operator of the levels whose faces have several DoFs (FaceDegree >= 1) stored by blocks (block CSR: one
		// column index per block of coupled faces instead of one per coefficient) for the smoothers and the cycle: their
		// passes over the matrix are 1.4-2.5x faster. Always so in mixed precision (MixedPrecision; no copy: instead of
		// the copy in single precision). In double precision (MixedPrecision false), with true: at the cost of a copy of
		// the condensed matrix A (about 2/3 of its memory). The Chebyshev and Gauss-Seidel smoothers (all but
		// DampedBlockJacobi); otherwise in CSR. On several processes, the coefficients of the faces of the process
		// stored by blocks.
		bool BlockCSRStorage = false;
		// Non-symmetric matrix (SetupNonSym()) with one-sided couplings (convection): the Gauss-Seidel smoothers of a level
		// sweep its faces in their downwind order. With true, the matrices of the levels in single precision
		// (MixedPrecision; on one process) are permuted in that order instead (the finest level: in its copy in single
		// precision, no other copy): the sweeps read the matrices in their storage order, faster. The same iterations, to
		// rounding. Otherwise ignored.
		bool PermuteInDownwindOrder = true;

		//-------------------- Execution -------------------//

		int Threads = 0;   // number of OpenMP threads during the calls of the library; 0: the current OpenMP setting, but
		                   // at most one thread per physical core (no hyper-threading) unless OMP_NUM_THREADS or OpenMP's
		                   // binding (OMP_PROC_BIND, OMP_PLACES) is set. On several processes (MPI): the cores divided
		                   // among the processes of Comm that run on the same CPUs (not bound to distinct cores)
		// The reproducibility of the solution that the solver guarantees (see fhhos4::ReproducibilityMode): None (the
		// default, the fastest), OnFixedNThreads (the same solution from run to run on the same number of threads per
		// process), OnAnyNThreads (whatever the number of threads). Refused: a hybrid smoother set in OnAnyNThreads
		// (HybridBlockGaussSeidel, L1HybridBlockGaussSeidel and their backward versions: L1BlockGaussSeidel instead), and
		// CoarseSolver::MUMPS on several processes in both reproducible modes.
		fhhos4::ReproducibilityMode Reproducibility = fhhos4::ReproducibilityMode::None;
		int Verbosity = 0; // 0: nothing; 1: one line per setup (number of levels, time) and per solve (iterations,
		                   // residual, time); 2: also the residual at each iteration; 3: all the messages of fhhos4,
		                   // with the precision of the levels (single or double, and why if MixedPrecision is not
		                   // applied), the time of each phase of the setup and the share of each level, the residual at
		                   // each iteration, and the time of each phase of the solve (smoothing, restrictions, Krylov
		                   // method...), the share of each level and its visits (the cycles on it; on the coarsest
		                   // level, its solves).
		                   // On several processes: the messages of the process of rank 0.

#if FHHOS4_MPI
		// The processes of the solver (the library is compiled with MPI). MPI_COMM_NULL (the default: not set) or
		// MPI_COMM_SELF: the system of the calling process, solved by it alone, as without MPI; not set, the solver makes no
		// MPI call (MPI may not be initialized), but CoarseSolver::MUMPS needs MPI initialized; forgotten for a distributed
		// system, the setup refuses its inputs (ghosts, A_FF with more columns than rows) and says to set Comm. A
		// communicator of several processes: one system distributed by rows over them (see SetupSym()); every setup
		// and solve is then collective, called by all the processes of the communicator, with the same parameters.
		MPI_Comm Comm = MPI_COMM_NULL;
#endif

		Solver();
		~Solver();
		Solver(Solver&&) noexcept;
		Solver& operator=(Solver&&) noexcept;
		Solver(const Solver&) = delete;
		Solver& operator=(const Solver&) = delete;

		// The inputs of the setups:
		// - the matrices: Eigen sparse matrices in the format of the library, fhhos4::SparseMatrix (compressed, row-major,
		//   with the index type SparseIndex) or an Eigen::Map of one (SparseMatrixMap), read in place, never copied. Other
		//   Eigen matrices convert by Eigen, a copy: fhhos4::SparseMatrix B = A; (a symmetric column-major one:
		//   TransposedView(A), no copy). The setups check the sizes and structure of the inputs against Dimension, the
		//   degrees and VectorComponents (inferring those not set from the blocks first), and their CSR arrays (one pass
		//   on the indices);
		// - cellNearNullSpace, faceNearNullSpace: the near null space of the operator, the functions that the multigrid
		//   must keep on its coarse levels, interpolated on the polynomial bases of the cells and of the faces: one
		//   column per function, one row per DoF (the rows of A_TF for the cells, its columns for the faces; on several
		//   processes, those of the process), the same functions in the same order in both. What the calling code's own
		//   interpolation gives, and PETSc's MatSetNearNullSpace() takes. A vector is a matrix of one column.
		//   - A scalar unknown: one column, the interpolation of the function 1.
		//   - A vector-valued unknown of n components (VectorComponents): n columns, the constants e_1, ..., e_n in this
		//     order (the translations); or, for linear elasticity, the rigid body modes, the translations and the
		//     rotations (3 columns in 2D, 6 in 3D), in any order or any basis of the space they span: required for the
		//     solver to converge unless the displacement is imposed on the whole boundary. With the rotations:
		//     SetupSym() only, FaceDegree and CellDegree >= 1; with MixedPrecision, only the levels of degree >= 1 are in
		//     single precision. With SingularMatrix, the kernel is all the functions given (pure traction).
		//   The bases must be hierarchical (ordered by degree: for each d, the first functions span P^d, or Q^d whose
		//   degree is the largest partial degree; with PCoarsening::ToZero, only the degree 0 first, or the degrees 0
		//   and 1 with the rotations) with a constant first function phi_0, of any scale, which may differ from one
		//   cell or face to another (e.g. L2-orthonormal bases): the coefficients of a constant are then zero but the
		//   first of each block (of each component), those of a rotation zero beyond the degree 1 (checked).

		//----------------------------- Setups and solves -----------------------------//

		// Setup for a symmetric positive definite system, from its blocks (A_FT = A_TF^T), without the DoFs of the
		// Dirichlet faces, or with them, their rows and columns zeroed but for their diagonal (a face whose DoFs are all
		// fixed belongs to no cell: left out of the coarse levels; at degree 0, a face as the others if the zeros of its
		// columns are stored). Computes the condensed matrix A = A_FF - A_FT A_TT^{-1} A_TF (CondensedMatrix()), and keeps what
		// Solve(b_T, b_F, x_T, x_F) needs: the blocks may be freed after the setup.
		// A_TT (cells x cells), A_TF (cells x faces), A_FF (faces x faces): the DoFs of each cell (resp. face) are
		// contiguous, in the order of the rows (resp. columns) of A_TF. A_TT and A_FF are read from their lower triangular
		// part (full or lower-only matrices; an upper triangular one is refused). The blocks of A_TT (one per cell) must be
		// positive definite: they are factorized by Cholesky (fhhos4::Error otherwise).
		// On several processes (Comm), each one gives the rows of its own cells and faces: A_TT and A_TF the rows of its
		// cells, A_FF those of its faces, in full (both lower and upper triangular parts: a triangular one is refused);
		// the columns of A_TF and A_FF are numbered locally, in one numbering of the faces of the process: its own
		// faces (those of the rows of A_FF, in their order), then its ghosts, the other faces of its rows (of its
		// cells, and those coupled to its faces in A_FF through the cells of other processes), whose global numbers are
		// faceGhostGlobalNumbers; the near null space on the DoFs of its cells and faces. Each face belongs to a process that
		// owns one of its cells (e.g. the one of the smaller rank); a process may own no cell nor face. Then Solve()
		// with the vectors of the cells and faces of the process. On one process, faceGhostGlobalNumbers is empty.
		template <typename TT, typename TF, typename FF>
		void SetupSym(const Eigen::SparseCompressedBase<TT>& A_TT, const Eigen::SparseCompressedBase<TF>& A_TF, const Eigen::SparseCompressedBase<FF>& A_FF,
		                    const Eigen::Ref<const Eigen::MatrixXd>& cellNearNullSpace, const Eigen::Ref<const Eigen::MatrixXd>& faceNearNullSpace,
		                    const GhostGlobalNumbers& faceGhostGlobalNumbers = GhostGlobalNumbers())
		{
			Setup(true, detail::LibraryView(A_TT), detail::LibraryView(A_TF), nullptr, detail::LibraryView(A_FF), In(cellNearNullSpace), In(faceNearNullSpace), faceGhostGlobalNumbers);
		}

		// Setup for a non-symmetric system (e.g. convection-diffusion), whose symmetric part is positive definite: as
		// SetupSym(), with the block A_FT (faces x cells) and all the blocks read in full (a triangular A_TT or A_FF is
		// refused): the same algorithm runs on the matrix itself. The couplings of the aggregation are computed from the
		// averaged traces of the blocks of A_TF and A_FT; the coarse operators are the Galerkin products P^T A P (as AGMG:
		// Y. Notay, "An aggregation-based algebraic multigrid method", ETNA 37, 2010); the Gauss-Seidel smoothers follow the
		// downwind order of each level (convection), in the pre- and post-smoothing; the K-cycle iterates with GCR. Krylov
		// must not be FCG, nor CoarseSolver Cholesky, nor the smoothers Chebyshev.
		// The solver keeps a reference to A_FT, read by each Solve(b_T, b_F, x_T, x_F) (b_F - A_FT A_TT^{-1} b_T): A_FT must
		// stay alive and unchanged until the next setup or the destruction of the solver (not a temporary matrix). The
		// other blocks may be freed after the setup.
		// On several processes (Comm), as SetupSym(), A_TT and A_FF read in full, and A_FT the rows of the faces of
		// the process, its columns numbered locally: the cells of the process (those of the rows of A_TT, in their order),
		// then its ghost cells, the other cells of its rows (of other processes), whose global numbers are
		// cellGhostGlobalNumbers (as faceGhostGlobalNumbers: the cells of the process of rank 0 first, etc.). On one
		// process, faceGhostGlobalNumbers and cellGhostGlobalNumbers are empty.
		// See library/doc/mpi.md.
		template <typename TT, typename TF, typename FT, typename FF>
		void SetupNonSym(const Eigen::SparseCompressedBase<TT>& A_TT, const Eigen::SparseCompressedBase<TF>& A_TF, const Eigen::SparseCompressedBase<FT>& A_FT,
		                       const Eigen::SparseCompressedBase<FF>& A_FF,
		                       const Eigen::Ref<const Eigen::MatrixXd>& cellNearNullSpace, const Eigen::Ref<const Eigen::MatrixXd>& faceNearNullSpace,
		                       const GhostGlobalNumbers& faceGhostGlobalNumbers = GhostGlobalNumbers(), const GhostGlobalNumbers& cellGhostGlobalNumbers = GhostGlobalNumbers())
		{
			detail::CSRView a_FT = detail::LibraryView(A_FT);
			Setup(false, detail::LibraryView(A_TT), detail::LibraryView(A_TF), &a_FT, detail::LibraryView(A_FF), In(cellNearNullSpace), In(faceNearNullSpace), faceGhostGlobalNumbers, cellGhostGlobalNumbers);
		}

		template <typename TT, typename TF, typename FF, int Options, typename Index>
		void SetupNonSym(const Eigen::SparseCompressedBase<TT>&, const Eigen::SparseCompressedBase<TF>&, Eigen::SparseMatrix<double, Options, Index>&& A_FT,
		                       const Eigen::SparseCompressedBase<FF>&, const Eigen::Ref<const Eigen::VectorXd>&, const Eigen::Ref<const Eigen::VectorXd>&,
		                       const GhostGlobalNumbers& = GhostGlobalNumbers(), const GhostGlobalNumbers& = GhostGlobalNumbers()) = delete;

		// Solves the system, after SetupSym() or SetupNonSym(): condenses the right-hand
		// side, b = b_F - A_FT A_TT^{-1} b_T, solves A x_F = b, then computes x_T = A_TT^{-1} (b_T - A_TF x_F).
		// x_F: the initial guess on input (e.g. zero), the solution on output; x_T: output. The result is that of
		// A x_F = b. Does not throw if the solver has not converged after MaxIterations iterations: see the result.
		// On several processes: the vectors of the cells and faces of the process; the result, of the whole system.
		Result Solve(const Eigen::Ref<const Eigen::VectorXd>& b_T, const Eigen::Ref<const Eigen::VectorXd>& b_F,
		             Eigen::Ref<Eigen::VectorXd> x_T, Eigen::Ref<Eigen::VectorXd> x_F)
		{
			return SolveUncondensed(In(b_T), In(b_F), Out(x_T), Out(x_F));
		}

		// Solves the condensed system A x = b (A = A_FF - A_FT A_TT^{-1} A_TF: CondensedMatrix() on one process), after a
		// setup, e.g. for right-hand sides condensed by the calling code. x: the initial guess on input (e.g. zero), the solution on
		// output. Does not throw if the solver has not converged after MaxIterations iterations: see the result.
		Result Solve(const Eigen::Ref<const Eigen::VectorXd>& b, Eigen::Ref<Eigen::VectorXd> x)
		{
			return SolveCondensed(In(b), Out(x));
		}

		// The right-hand side of the condensed system, b = b_F - A_FT A_TT^{-1} b_T, after a setup: for a Krylov method of
		// the calling code on the condensed system, preconditioned by Solve(r, z). b: output.
		void CondenseRHS(const Eigen::Ref<const Eigen::VectorXd>& b_T, const Eigen::Ref<const Eigen::VectorXd>& b_F,
		                 Eigen::Ref<Eigen::VectorXd> b)
		{
			CondenseRHSView(In(b_T), In(b_F), Out(b));
		}

		// The cell unknowns x_T = A_TT^{-1} (b_T - A_TF x_F), after a setup, from the solution x_F of the condensed system
		// (e.g. by a Krylov method of the calling code). x_T: output.
		void SolveCellUnknowns(const Eigen::Ref<const Eigen::VectorXd>& b_T, const Eigen::Ref<const Eigen::VectorXd>& x_F,
		                       Eigen::Ref<Eigen::VectorXd> x_T)
		{
			SolveCellUnknownsView(In(b_T), In(x_F), Out(x_T));
		}

		// y = A x, the product by the condensed matrix A = A_FF - A_FT A_TT^{-1} A_TF, after a setup: for a Krylov method of
		// the calling code on the condensed system, on any number of processes (on several: x and y on the faces of the
		// process). y: output.
		void ApplyCondensedMatrix(const Eigen::Ref<const Eigen::VectorXd>& x, Eigen::Ref<Eigen::VectorXd> y)
		{
			ApplyCondensedMatrixView(In(x), Out(y));
		}

		//------------------------------------------------------------------//

		// The condensed matrix A of the last setup, both lower and upper triangular parts, computed by SetupSym() or
		// SetupNonSym().
		// Valid until the next setup or the destruction of the solver. On one process only (its products on any number:
		// ApplyCondensedMatrix()).
		SparseMatrixMap CondensedMatrix() const
		{
			detail::CSRView A = CondensedMatrixView();
			return SparseMatrixMap(A.Rows, A.Cols, A.NonZeros(), A.RowPointers, A.ColumnIndices, A.Values);
		}

		bool IsSetUp() const;
		int NumberOfLevels() const;

		// The DoFs of a cell (resp. face) that the setups expect, from Dimension, CellDegree (FaceDegree), PolynomialSpace
		// and VectorComponents, set or inferred by a setup (refused otherwise): e.g. the block sizes of MergeOffDiag()
		int CellBlockSize() const;
		int FaceBlockSize() const;

	protected:
		// The implementation of the setups, on the arrays of the matrices (also for the Python module). A_FT: null for a
		// symmetric matrix; faceGhostGlobalNumbers, cellGhostGlobalNumbers (A_FT): on several processes.
		void Setup(bool symmetric, const detail::CSRView& A_TT, const detail::CSRView& A_TF, const detail::CSRView* A_FT, const detail::CSRView& A_FF,
		           detail::ConstMatrixView cellNearNullSpace, detail::ConstMatrixView faceNearNullSpace, const GhostGlobalNumbers& faceGhostGlobalNumbers,
		           const GhostGlobalNumbers& cellGhostGlobalNumbers = GhostGlobalNumbers());
		detail::CSRView CondensedMatrixView() const;

		static detail::ConstVectorView In(const Eigen::Ref<const Eigen::VectorXd>& v)
		{
			return { v.data(), (std::int64_t)v.size() };
		}

		static detail::ConstMatrixView In(const Eigen::Ref<const Eigen::MatrixXd>& m)
		{
			return { m.data(), (std::int64_t)m.rows(), (std::int64_t)m.cols(), (std::int64_t)m.outerStride() };
		}

		static detail::VectorView Out(Eigen::Ref<Eigen::VectorXd> v)
		{
			return { v.data(), (std::int64_t)v.size() };
		}

	private:
		struct Impl;
		std::unique_ptr<Impl> _impl;

		void SetupDistributed(bool symmetric, const detail::CSRView& A_TT, const detail::CSRView& A_TF, const detail::CSRView* A_FT, const detail::CSRView& A_FF,
		                      detail::ConstMatrixView cellNearNullSpace, detail::ConstMatrixView faceNearNullSpace, const GhostGlobalNumbers& faceGhostGlobalNumbers,
		                      const GhostGlobalNumbers& cellGhostGlobalNumbers);
		Result SolveCondensed(detail::ConstVectorView b, detail::VectorView x);
		Result SolveUncondensed(detail::ConstVectorView b_T, detail::ConstVectorView b_F, detail::VectorView x_T, detail::VectorView x_F);
		void CondenseRHSView(detail::ConstVectorView b_T, detail::ConstVectorView b_F, detail::VectorView b);
		void SolveCellUnknownsView(detail::ConstVectorView b_T, detail::ConstVectorView x_F, detail::VectorView x_T);
		void ApplyCondensedMatrixView(detail::ConstVectorView x, detail::VectorView y);
	};

	//------------------------------------------------------------------------------------------------------------------//
	//                       Helpers: the inputs of the setups from other formats (copies)                            //
	//------------------------------------------------------------------------------------------------------------------//

	// The DoFs of each cell (or face) in the numbering of a monolithic matrix, read in place: those of the i-th are
	// DoFs[Offsets[i]], ..., DoFs[Offsets[i + 1] - 1], in the order of its basis. Index: std::int32_t or std::int64_t.
	template <typename Index>
	struct DoFLists
	{
		static_assert(std::is_same<Index, std::int32_t>::value || std::is_same<Index, std::int64_t>::value, "fhhos4::DoFLists: the indices are std::int32_t or std::int64_t");

		std::int64_t Count = 0;         // number of cells (or faces)
		const Index* Offsets = nullptr; // Count + 1, Offsets[0] = 0
		const Index* DoFs = nullptr;    // Offsets[Count]
	};

	// The blocks of a hybrid system: see ExtractBlocksSym()
	struct HybridBlocks
	{
		SparseMatrix A_TT, A_TF, A_FT, A_FF; // A_FT: empty (0 x 0) for a symmetric system
	};

	// The blocks of the rows of a process with their columns numbered locally, and its ghosts: see MergeOffDiag()
	struct DistributedBlocks
	{
		SparseMatrix A_TF, A_FT, A_FF;                                            // A_FT: empty (0 x 0) for a symmetric system
		std::vector<std::int64_t> FaceGhostGlobalNumbers, CellGhostGlobalNumbers; // CellGhostGlobalNumbers (of A_FT): empty for a symmetric system
	};

	namespace detail
	{
		// The blocks in the arrays of the library
		struct HybridBlocks
		{
			CSRMatrix A_TT, A_TF, A_FT, A_FF;
		};

		// An array of global numbers owned by the library (allocated and freed by it)
		class FHHOS4_API IndexArray
		{
		public:
			struct Impl; // defined in the library

			IndexArray();
			explicit IndexArray(std::unique_ptr<Impl> impl);
			~IndexArray();
			IndexArray(IndexArray&&) noexcept;
			IndexArray& operator=(IndexArray&&) noexcept;
			IndexArray(const IndexArray&) = delete;
			IndexArray& operator=(const IndexArray&) = delete;

			GhostGlobalNumbers View() const&; // empty if empty
			GhostGlobalNumbers View() const&& = delete;

		private:
			std::unique_ptr<Impl> _impl;
		};

		// The distributed blocks in the arrays of the library
		struct DistributedBlocks
		{
			CSRMatrix A_TF, A_FT, A_FF;
			IndexArray FaceGhostGlobalNumbers, CellGhostGlobalNumbers;
		};

		// A block of the rows of a process in two parts (see MergeOffDiag()): Diag, the columns of its own entities,
		// and Offd, the others, whose column j has the global number OffdColumns[j]. Index, Global: std::int32_t or
		// std::int64_t.
		template <typename Index, typename Global>
		struct TwoPartBlock
		{
			static_assert(std::is_same<Global, std::int32_t>::value || std::is_same<Global, std::int64_t>::value,
			              "fhhos4::MergeOffDiag(): the global numbers offdColumns are std::int32_t or std::int64_t");

			BasicCSRView<Index, Index> Diag, Offd;
			const Global* OffdColumns = nullptr; // Offd.Cols
		};

		// A_FT: null for a symmetric system (cellBlockSize then ignored)
		template <typename Index, typename Global>
		FHHOS4_API DistributedBlocks MergeOffDiag(const TwoPartBlock<Index, Global>& A_TF, const TwoPartBlock<Index, Global>* A_FT, const TwoPartBlock<Index, Global>& A_FF, int faceBlockSize, int cellBlockSize);

		template <typename RowPointer, typename Column, typename Index>
		FHHOS4_API HybridBlocks ExtractBlocksSym(const BasicCSRView<RowPointer, Column>& M, const DoFLists<Index>& cells, const DoFLists<Index>& faces);
		template <typename RowPointer, typename Column, typename Index>
		FHHOS4_API HybridBlocks ExtractBlocksNonSym(const BasicCSRView<RowPointer, Column>& M, const DoFLists<Index>& cells, const DoFLists<Index>& faces);
		template <typename Index>
		FHHOS4_API void SplitVector(ConstVectorView x, const DoFLists<Index>& cells, const DoFLists<Index>& faces, VectorView x_T, VectorView x_F);
		template <typename Index>
		FHHOS4_API void JoinVector(ConstVectorView x_T, ConstVectorView x_F, const DoFLists<Index>& cells, const DoFLists<Index>& faces, VectorView x);
		// A copy: M in the CSR format of the library, from other index types
		template <typename RowPointer, typename Column>
		FHHOS4_API CSRMatrix ToCSR(const BasicCSRView<RowPointer, Column>& M);
		// A copy: M^T in the CSR format of the library
		template <typename Index>
		FHHOS4_API CSRMatrix Transpose(const BasicCSRView<Index, Index>& M);

		// The blocks copied into Eigen matrices
		inline fhhos4::HybridBlocks ToEigen(const HybridBlocks& blocks)
		{
			return { ToEigen(blocks.A_TT), ToEigen(blocks.A_TF), ToEigen(blocks.A_FT), ToEigen(blocks.A_FF) };
		}

		inline std::vector<std::int64_t> ToVector(const IndexArray& numbers)
		{
			GhostGlobalNumbers v = numbers.View();
			return std::vector<std::int64_t>(v.Numbers, v.Numbers + v.Count);
		}

		inline fhhos4::DistributedBlocks ToEigen(const DistributedBlocks& blocks)
		{
			return { ToEigen(blocks.A_TF), ToEigen(blocks.A_FT), ToEigen(blocks.A_FF), ToVector(blocks.FaceGhostGlobalNumbers), ToVector(blocks.CellGhostGlobalNumbers) };
		}

		// A part of a block of MergeOffDiag(): an Eigen sparse matrix, compressed, row-major, of doubles, with the
		// index type Index (that of all the parts)
		template <typename Index, typename Derived>
		BasicCSRView<Index, Index> PartView(const Eigen::SparseCompressedBase<Derived>& M)
		{
			static_assert(Derived::IsRowMajor, "fhhos4::MergeOffDiag(): row-major matrices (e.g. an Eigen::Map of the CSR arrays of PETSc or hypre)");
			static_assert(std::is_same<typename Derived::StorageIndex, Index>::value, "fhhos4::MergeOffDiag(): all the parts have the same index type");
			static_assert(std::is_same<typename Derived::Scalar, double>::value, "fhhos4: matrices of doubles only");
			return View<Index>(M);
		}

		template <typename Index, typename Global, typename Diag, typename Offd>
		TwoPartBlock<Index, Global> TwoParts(const Eigen::SparseCompressedBase<Diag>& diag, const Eigen::SparseCompressedBase<Offd>& offd, const Global* offdColumns)
		{
			return { PartView<Index>(diag), PartView<Index>(offd), offdColumns };
		}

		// The arrays of the monolithic matrix M of the helpers: compressed, row-major, of doubles, with the indices
		// std::int32_t or std::int64_t
		template <typename Derived>
		BasicCSRView<typename Derived::StorageIndex, typename Derived::StorageIndex> MonolithicMatrixView(const Eigen::SparseCompressedBase<Derived>& M)
		{
			return View<typename Derived::StorageIndex>(M);
		}
	}

	// A copy: the blocks of the uncondensed system, extracted from its monolithic matrix M (square), for SetupSym():
	// A_TT, A_TF, A_FF, in one parallel pass (two on the rows of M). M: an Eigen sparse matrix, compressed, row-major, with
	// the index type std::int32_t or std::int64_t (e.g. an Eigen::Map of the arrays of another code). The cells (resp.
	// faces) in the order of their lists, the DoFs of each in the order of its list (e.g. reordered by degree); the DoFs
	// in no list are dropped (e.g. those of the Dirichlet faces: move their contribution to the right-hand side first).
	// Each DoF in one list at most. Symmetric matrix: A_TT and A_FF lower triangular (what SetupSym() reads).
	template <typename Derived, typename Index>
	HybridBlocks ExtractBlocksSym(const Eigen::SparseCompressedBase<Derived>& M, const DoFLists<Index>& cells, const DoFLists<Index>& faces)
	{
		static_assert(Derived::IsRowMajor, "fhhos4::ExtractBlocksSym(): a row-major matrix (convert a column-major one by Eigen, a copy)");
		static_assert(std::is_same<typename Derived::Scalar, double>::value, "fhhos4: matrices of doubles only");
		return detail::ToEigen(detail::ExtractBlocksSym(detail::MonolithicMatrixView(M), cells, faces));
	}

	// A copy: as ExtractBlocksSym(), the four blocks in full, for SetupNonSym()
	template <typename Derived, typename Index>
	HybridBlocks ExtractBlocksNonSym(const Eigen::SparseCompressedBase<Derived>& M, const DoFLists<Index>& cells, const DoFLists<Index>& faces)
	{
		static_assert(Derived::IsRowMajor, "fhhos4::ExtractBlocksNonSym(): a row-major matrix (convert a column-major one by Eigen, a copy)");
		static_assert(std::is_same<typename Derived::Scalar, double>::value, "fhhos4: matrices of doubles only");
		return detail::ToEigen(detail::ExtractBlocksNonSym(detail::MonolithicMatrixView(M), cells, faces));
	}

	// A copy: the vectors of the cells and faces DoFs (e.g. b_T and b_F) from a vector x in the numbering of the
	// monolithic matrix (b), with the lists of ExtractBlocksSym()
	template <typename Index>
	void SplitVector(const Eigen::Ref<const Eigen::VectorXd>& x, const DoFLists<Index>& cells, const DoFLists<Index>& faces,
	            Eigen::Ref<Eigen::VectorXd> x_T, Eigen::Ref<Eigen::VectorXd> x_F)
	{
		detail::SplitVector<Index>({ x.data(), (std::int64_t)x.size() }, cells, faces, { x_T.data(), (std::int64_t)x_T.size() }, { x_F.data(), (std::int64_t)x_F.size() });
	}

	// A copy: the other way around, x_T and x_F into the vector x in the numbering of the monolithic matrix (its DoFs in
	// no list unchanged, e.g. those of the Dirichlet faces)
	template <typename Index>
	void JoinVector(const Eigen::Ref<const Eigen::VectorXd>& x_T, const Eigen::Ref<const Eigen::VectorXd>& x_F, const DoFLists<Index>& cells, const DoFLists<Index>& faces,
	             Eigen::Ref<Eigen::VectorXd> x)
	{
		detail::JoinVector<Index>({ x_T.data(), (std::int64_t)x_T.size() }, { x_F.data(), (std::int64_t)x_F.size() }, cells, faces, { x.data(), (std::int64_t)x.size() });
	}

	// A copy: on several processes, the blocks of the rows of a process (see SetupSym()) stored in two parts each, as
	// PETSc (MPIAIJ: MatMPIAIJGetSeqAIJ()) and hypre (ParCSR: diag, offd, col_map_offd) store them, merged into the
	// local columns that SetupSym() reads, with the ghost faces: for SetupSym(A_TT, b.A_TF, b.A_FF, cellNearNullSpace,
	// faceNearNullSpace, b.FaceGhostGlobalNumbers). The two parts of each block: _diag, the columns of the faces of the
	// process (its faces in the order of the rows of A_FF, faceBlockSize DoFs each), and _offd, the other columns,
	// whose column j is the face DoF of global number _offdColumns[j], strictly increasing (PETSc's garray, hypre's
	// col_map_offd); the DoF k of the face f has the global number f * faceBlockSize + k, the faces numbered as in
	// GhostGlobalNumbers. The local columns: the faces of the process, then its ghosts (the faces of the off-diagonal
	// columns of both blocks) by increasing global number. A_TT has no off-diagonal part: give its diagonal part to the
	// setup (no copy if its index type is the library's). The parts: Eigen sparse matrices, compressed, row-major, of
	// doubles, all with the same index type std::int32_t or std::int64_t (e.g. Eigen::Maps of the arrays of PETSc);
	// the global numbers: std::int32_t or std::int64_t. One parallel pass on the non-zeros, no communication.
	template <typename TFDiag, typename TFOffd, typename FFDiag, typename FFOffd, typename Global>
	DistributedBlocks MergeOffDiag(const Eigen::SparseCompressedBase<TFDiag>& A_TF_diag, const Eigen::SparseCompressedBase<TFOffd>& A_TF_offd, const Global* A_TF_offdColumns,
	                               const Eigen::SparseCompressedBase<FFDiag>& A_FF_diag, const Eigen::SparseCompressedBase<FFOffd>& A_FF_offd, const Global* A_FF_offdColumns, int faceBlockSize)
	{
		using Index = typename FFDiag::StorageIndex;
		return detail::ToEigen(detail::MergeOffDiag<Index, Global>(detail::TwoParts<Index>(A_TF_diag, A_TF_offd, A_TF_offdColumns), nullptr,
		                                                        detail::TwoParts<Index>(A_FF_diag, A_FF_offd, A_FF_offdColumns), faceBlockSize, 1));
	}

	// A copy: as the MergeOffDiag() above, with A_FT (the rows of the faces of the process), for SetupNonSym(A_TT, b.A_TF,
	// b.A_FT, b.A_FF, cellNearNullSpace, faceNearNullSpace, b.FaceGhostGlobalNumbers, b.CellGhostGlobalNumbers): its
	// diagonal part, the columns of the cells of the process (the rows of A_TF, cellBlockSize DoFs each); its
	// off-diagonal columns, cell DoFs numbered as the face DoFs. Its local columns: the cells of the process, then its
	// ghost cells (CellGhostGlobalNumbers) by increasing global number.
	template <typename TFDiag, typename TFOffd, typename FTDiag, typename FTOffd, typename FFDiag, typename FFOffd, typename Global>
	DistributedBlocks MergeOffDiag(const Eigen::SparseCompressedBase<TFDiag>& A_TF_diag, const Eigen::SparseCompressedBase<TFOffd>& A_TF_offd, const Global* A_TF_offdColumns,
	                               const Eigen::SparseCompressedBase<FTDiag>& A_FT_diag, const Eigen::SparseCompressedBase<FTOffd>& A_FT_offd, const Global* A_FT_offdColumns,
	                               const Eigen::SparseCompressedBase<FFDiag>& A_FF_diag, const Eigen::SparseCompressedBase<FFOffd>& A_FF_offd, const Global* A_FF_offdColumns,
	                               int faceBlockSize, int cellBlockSize)
	{
		using Index = typename FFDiag::StorageIndex;
		detail::TwoPartBlock<Index, Global> a_FT = detail::TwoParts<Index>(A_FT_diag, A_FT_offd, A_FT_offdColumns);
		return detail::ToEigen(detail::MergeOffDiag<Index, Global>(detail::TwoParts<Index>(A_TF_diag, A_TF_offd, A_TF_offdColumns), &a_FT,
		                                                        detail::TwoParts<Index>(A_FF_diag, A_FF_offd, A_FF_offdColumns), faceBlockSize, cellBlockSize));
	}

	// No copy: A^T in the format of the library, a map of the arrays of a column-major matrix A (compressed, with the
	// index type SparseIndex), which is A itself if A is symmetric, up to the rounding errors of its assembly (its
	// asymmetry): for the symmetric inputs of the setups (A_TT, A_FF, and A of a symmetric system) stored column-major.
	// Not of a temporary.
	template <typename Derived>
	SparseMatrixMap TransposedView(const Eigen::SparseCompressedBase<Derived>& A)
	{
		constexpr bool format = !Derived::IsRowMajor && std::is_same<typename Derived::StorageIndex, SparseIndex>::value;
		static_assert(!Derived::IsRowMajor, "fhhos4::TransposedView(): for a column-major matrix (give a row-major one in the format of the library as it is)");
		static_assert(std::is_same<typename Derived::StorageIndex, SparseIndex>::value, "fhhos4::TransposedView(): the index type of the matrix is not fhhos4::SparseIndex: convert it by Eigen (a copy): fhhos4::SparseMatrix B = A;");
		static_assert(std::is_same<typename Derived::Scalar, double>::value, "fhhos4: matrices of doubles only");
		if (!A.isCompressed())
			throw Error("fhhos4::TransposedView(): the Eigen matrix is not compressed: call its makeCompressed() first.");
		if constexpr (format)
			return SparseMatrixMap(A.cols(), A.rows(), A.nonZeros(), A.outerIndexPtr(), A.innerIndexPtr(), A.valuePtr());
		else
			return SparseMatrixMap(0, 0, 0, nullptr, nullptr, nullptr);
	}

	template <typename Derived>
	SparseMatrixMap TransposedView(const Eigen::SparseCompressedBase<Derived>&&) = delete;
}
