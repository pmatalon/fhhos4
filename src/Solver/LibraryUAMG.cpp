#include "fhhos4.h"
#include "LibraryUAMG.h"
#include "LibraryParameters.h"
#include "../Utils/BorrowedSparseMatrix.h"
#include "../Utils/Communicator.h"

class LibraryUAMGImpl : public LibraryUAMG
{
private:
	fhhos4::Solver _solver;
	BorrowedSparseMatrix _condensedMatrix; // the library's: the matrix of the solver
	MultigridArguments _mg;         // printed by Serialize(), with the codes of the program
	optional<KrylovMethod> _krylov;
public:
	// The parameters of the library that correspond to the arguments of the program
	LibraryUAMGImpl(const ProgramArguments& args, int dim, int faceDegree, int cellDegree, optional<KrylovMethod> krylov, bool singularMatrix)
		: _mg(args.Solver.MG), _krylov(krylov)
	{
		_solver.Dimension = dim;
		_solver.FaceDegree = faceDegree;
		_solver.CellDegree = cellDegree;
		_solver.PolynomialSpace = LibraryParameters::LibraryPolynomialSpace(args.Discretization.UsePolynomialSpaceQ);
		_solver.SingularMatrix = singularMatrix;
		if (!krylov)
			_solver.Krylov = fhhos4::Krylov::None;
		else
			_solver.Krylov = *krylov == KrylovMethod::GCR ? fhhos4::Krylov::GCR : fhhos4::Krylov::FCG;
		_solver.Tolerance = args.Solver.Tolerance;
		_solver.MaxIterations = args.Solver.MaxIterations;
		if (args.Solver.Restart > 0)
			_solver.Restart = args.Solver.Restart;
		const MultigridArguments& mg = args.Solver.MG;
		_solver.Cycle = LibraryParameters::LibraryCycle(mg.Cycle);
		_solver.PCoarsening = LibraryParameters::LibraryPCoarsening(mg.P_CS);
		_solver.Prolongation = LibraryParameters::LibraryProlongation(mg.UAMGCoarseningProlong);
		_solver.PreSmoothingIterations = mg.PreSmoothingIterations;
		_solver.PostSmoothingIterations = mg.PostSmoothingIterations;
		_solver.PreSmoother = LibraryParameters::LibrarySmoother(mg.PreSmoother);
		_solver.PostSmoother = LibraryParameters::LibrarySmoother(mg.PostSmoother);
		_solver.KCycleMinimumOperatorReduction = mg.KCycleMinimumOperatorReduction; // the program's default: 0 (the papers)
		_solver.CoarseningFactor = mg.CoarseningFactor;
		_solver.CoarseMatrixMaxRows = mg.MatrixMaxSizeForCoarsestLevel;
#if FHHOS4_MPI
		_solver.MinRowsPerProcess = mg.MinRowsPerProcess;
		_solver.CoarseSolverMaxRowsPerProcess = args.Solver.CoarseSolverMaxRowsPerProcess;
#endif
		_solver.CoarseSolver = LibraryParameters::LibraryCoarseSolver(mg.CoarseSolverCode);
		_solver.MixedPrecision = mg.UAMGMixedPrecision; // the program's default: double (the papers)
		_solver.BlockCSRStorage = mg.UAMGBlockCSRStorage;
		_solver.Reproducibility = LibraryParameters::LibraryReproducibility(args.Solver.Reproducibility);
		_solver.Threads = Parallelism::NThreads(); // the setting of the program for its solvers (-threads, SolverThreads)
		_solver.Verbosity = args.Solver.PrintIterationResults ? 3 : 1;
		// Comm not set: the system of the program on one process; SetupFromDistributedBlocks(): all of them
	}

	void Serialize(ostream& os) const override
	{
		os << "U-AMG through the library fhhos4, Krylov method: " << (!_krylov ? "none" : *_krylov == KrylovMethod::GCR ? "gcr" : "fcg") << endl;
		os << "\t" << "Cycle                   : " << (_mg.Cycle == CycleType::K ? "K" : _mg.Cycle == CycleType::W ? "W" : "V") << "(" << _mg.PreSmoothingIterations << "," << _mg.PostSmoothingIterations << ")" << endl;
		os << "\t" << "Smoothers               : " << SmootherFactory::Code(_mg.PreSmoother) << ", " << SmootherFactory::Code(_mg.PostSmoother) << endl;
		os << "\t" << "Coarsening prolongation : " << (unsigned)_mg.UAMGCoarseningProlong << endl;
		os << "\t" << "Coarsening factor       : " << _mg.CoarseningFactor << endl;
		os << "\t" << "Coarse solver           : " << _mg.CoarseSolverCode << " (matrix size <= " << _mg.MatrixMaxSizeForCoarsestLevel << ")";
	}

	// The program solves the condensed system (Solve(b)): the setup from the blocks, A computed by the library (equal to
	// the program's up to rounding)
	void Setup(const SparseMatrix& A, const SparseMatrix& A_T_T, const SparseMatrix& A_T_F, const SparseMatrix& A_F_T, const SparseMatrix& A_F_F, const Vector& cellInterpOfOne, const Vector& faceInterpOfOne) override
	{
		SetupFromBlocks(A_T_T, A_T_F, A_F_T, A_F_F, cellInterpOfOne, faceInterpOfOne);
	}

	// The interpolation of 1 on all the DoFs, the library's input, from the program's, one coefficient per block (of the
	// first function of each block, constant): the other coefficients are zero
	static Vector OnAllDoFs(const Vector& interpOfOne, Eigen::Index nDoFs)
	{
		Vector onAllDoFs = Vector::Zero(nDoFs);
		if (interpOfOne.rows() > 0)
			Eigen::Map<Vector, 0, Eigen::InnerStride<>>(onAllDoFs.data(), interpOfOne.rows(), Eigen::InnerStride<>(nDoFs / interpOfOne.rows())) = interpOfOne;
		return onAllDoFs;
	}

	void SetupFromBlocks(const SparseMatrix& A_T_T, const SparseMatrix& A_T_F, const SparseMatrix& A_F_T, const SparseMatrix& A_F_F, const Vector& cellInterpOfOne, const Vector& faceInterpOfOne) override
	{
		if (A_F_T.rows() > 0)
			_solver.SetupNonSym(A_T_T, A_T_F, A_F_T, A_F_F, OnAllDoFs(cellInterpOfOne, A_T_F.rows()), OnAllDoFs(faceInterpOfOne, A_T_F.cols()));
		else
			_solver.SetupSym(A_T_T, A_T_F, A_F_F, OnAllDoFs(cellInterpOfOne, A_T_F.rows()), OnAllDoFs(faceInterpOfOne, A_T_F.cols()));
		fhhos4::SparseMatrixMap A = _solver.CondensedMatrix();
		_condensedMatrix.Borrow(A.rows(), A.cols(), A.outerIndexPtr(), A.innerIndexPtr(), A.valuePtr());
		IterativeSolver::Setup(_condensedMatrix);
	}

	void SetupFromDistributedBlocks(const SparseMatrix& A_T_T, const SparseMatrix& A_T_F, const SparseMatrix& A_F_T, const SparseMatrix& A_F_F, const vector<int64_t>& faceGhostGlobalNumbers, const vector<int64_t>& cellGhostGlobalNumbers, const Vector& cellInterpOfOne, const Vector& faceInterpOfOne) override
	{
#ifdef MPI_ENABLED
		_solver.Comm = Communicator::Current().Comm();
#endif
		if (Communicator::Current().All(A_F_T.rows() == 0 && A_F_T.cols() == 0))
			_solver.SetupSym(A_T_T, A_T_F, A_F_F, OnAllDoFs(cellInterpOfOne, A_T_F.rows()), OnAllDoFs(faceInterpOfOne, A_F_F.rows()), faceGhostGlobalNumbers);
		else
			_solver.SetupNonSym(A_T_T, A_T_F, A_F_T, A_F_F, OnAllDoFs(cellInterpOfOne, A_T_F.rows()), OnAllDoFs(faceInterpOfOne, A_F_F.rows()), faceGhostGlobalNumbers, cellGhostGlobalNumbers);
	}

	void Solve(const Vector& b, Vector& x, bool xEquals0, bool computeResidual, bool computeAx) override
	{
		if (computeResidual || computeAx)
			Utils::FatalError("LibraryUAMG: computeResidual and computeAx are not managed.");

		fhhos4::Result result = _solver.Solve(b, x);
		this->IterationCount = result.Iterations;
		this->LastIterationResult.NormalizedResidualNorm = result.RelativeResidual;
	}

	void Solve(const Vector& b_T, const Vector& b_F, Vector& x_T, Vector& x_F) override
	{
		x_T.resize(b_T.rows());
		fhhos4::Result result = _solver.Solve(b_T, b_F, x_T, x_F);
		this->IterationCount = result.Iterations;
		this->LastIterationResult.NormalizedResidualNorm = result.RelativeResidual;
	}
};

LibraryUAMG* CreateLibraryUAMG(const ProgramArguments& args, int dim, int faceDegree, int cellDegree, optional<KrylovMethod> krylov, bool singularMatrix)
{
	return new LibraryUAMGImpl(args, dim, faceDegree, cellDegree, krylov, singularMatrix);
}
