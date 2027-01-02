#pragma once
#include <mutex>
#include <optional>
#include "UncondensedLevel.h"
#include "../../../Utils/PolynomialSpaceDimension.h"
#include "../Multigrid.h"
#include "../../Direct/EigenSparseCholesky.h"
#include "../../Direct/MUMPS.h"
#include "../../Direct/SingularSolver.h"
using namespace std;

class UncondensedAMG : public Multigrid
{
private:
	UAMGFaceProlongation _faceProlong = UAMGFaceProlongation::FaceAggregates;
	UAMGProlongation _coarseningProlong = UAMGProlongation::FaceProlongation;
	UAMGProlongation _multigridProlong = UAMGProlongation::ReconstructSmoothedTraceOrInject;
	int _dim;
	int _degree;
	bool _polynomialSpaceQ; // the cells and faces have bases of Q^k (hierarchical: Q^d first), not P^k: the p-levels' blocks
	int _cellBlockSize;
	int _faceBlockSize;
	double _strongCouplingThreshold;
	LocalOperator _localOperator; // local matrices of the operators of the coarsening passes, during the setup
	bool _symmetric = true;       // set by Setup(): see UncondensedLevel::Symmetric
	// Levels in single precision on several processes: the operator of the finest level (its smoothers, the cycle); on
	// one process, the finest level makes its own (UncondensedLevel::OnStartSetup())
	DistributedMatrixOf<float> _singleDistributedA;
	bool _blockCSR = false;       // the levels whose faces have several DoFs store their operator in block CSR
	bool _blockCSRInDouble = false; // the same for the levels in double precision (BlockCSRStorage, if the smoothers support it)
	bool _singular = false;       // SingularMatrix, at the setup
	vector<Vector> _kernel;       // _singular: the kernel on the faces of the finest level (of the process), orthonormal vectors (see Kernel())
public:
	bool ManageAnisotropy = true; // see UncondensedLevel::ManageAnisotropy
	bool CollapseBoundaryFaces = false; // see UncondensedLevel::CollapseBoundaryFaces (-uamg-bfc)
	bool DownwindOrdering = true; // see UncondensedLevel::DownwindOrdering
	bool PermuteInDownwindOrder = false; // see UncondensedLevel::PermuteInDownwindOrder
	// In double precision, the operator of the cycle of the levels whose faces have several DoFs also stored by blocks
	// (block CSR, see UncondensedLevel::BlockCSRStorage): faster smoothers, at the cost of a copy of the matrix (about 2/3
	// of its memory). In mixed precision (MixedPrecision), always (no copy: instead of their CSR copy in float). The
	// Chebyshev smoothers, on one process; otherwise in CSR (the reason printed).
	bool BlockCSRStorage = false;
	// The matrix is singular, its kernel spanned by the interpolation of 1 (the constants: a pure Neumann problem; with
	// VectorComponents n, the constant of each component), or by the near null space functions if they are given
	// (FaceNearNullSpace: e.g. the rigid body modes, pure traction elasticity), symmetric: the coarsest level, whose
	// kernel is its own interpolation of 1 (P z_c = z_f, see UncondensedLevel::CoarsenMesh()), or the functions (the
	// constants of their m coordinates under their p-level), is solved by SingularSolver. The residuals of
	// the other levels stay in the image of their matrices (z^T A = 0) up to the rounding errors, which the coarsest
	// solve removes: no projection on them (the levels in single precision are kept). The output of each cycle is projected orthogonally to the kernel (see
	// ExecuteOneIteration()). The right-hand side must be in the image of the matrix.
	bool SingularMatrix = false;
	// The number of components of the unknown (fhhos4::Solver::VectorComponents) n: the blocks of the cells and faces
	// hold the scalar basis times each unit vector, interleaved (phi_i e_c is the DoF n i + c of the block), the block
	// sizes given to the constructor included. The first n DoFs of each block are the constants (see
	// UncondensedLevel::VectorComponents).
	int VectorComponents = 1;
	// Near null space functions beyond the VectorComponents constants (m columns, e.g. the rigid body modes of
	// elasticity; fhhos4::Solver; p-levels before the h-levels), if not empty: their coefficients on the DoFs of degree
	// <= 1 of each cell and face (the first VectorComponents dim(P^1) or dim(Q^1) DoFs: the functions are of degree
	// <= 1; on several processes, the cells and faces of the process). The finest level and the p-levels of degree >= 1
	// stay in the given bases; the last p-level (degree 0 in the code) has their m coefficients as the DoFs of each
	// block, instead of the constants: its prolongation has these blocks instead of the injection
	// (UncondensedLevel::CellNearNullSpace), and each function has the coordinate 1 on all its blocks, as the constants
	// on the h-levels, which have blocks of m DoFs.
	DenseMatrix CellNearNullSpace;
	DenseMatrix FaceNearNullSpace;


	UncondensedAMG(int dim, int degree, bool polynomialSpaceQ, int cellBlockSize, int faceBlockSize, double strongCouplingThreshold, UAMGFaceProlongation faceProlong, UAMGProlongation coarseningProlong, UAMGProlongation mgProlong, int nLevels = 0)
		: Multigrid(nLevels)
	{
		this->_dim = dim;
		this->_degree = degree;
		this->_polynomialSpaceQ = polynomialSpaceQ;
		this->_cellBlockSize = cellBlockSize;
		this->_faceBlockSize = faceBlockSize;
		this->_strongCouplingThreshold = strongCouplingThreshold;
		this->_faceProlong = faceProlong;
		this->_coarseningProlong = coarseningProlong;
		this->_multigridProlong = mgProlong;
		this->BlockSizeForBlockSmoothers = faceBlockSize;
		this->UseGalerkinOperator = true;
		this->H_CS = H_CoarsStgy::MultiplePairwiseAggregation;
		this->FaceCoarseningStgy = FaceCoarseningStrategy::InterfaceCollapsing;
	}

	void BeginSerialize(ostream& os) const override
	{
		os << "UncondensedAMG" << endl;

		os << "\t" << "Face prolongation       : ";
		if (_faceProlong == UAMGFaceProlongation::BoundaryAggregatesInteriorAverage)
			os << "aggregate interface faces, avg on interior faces ";
		else if (_faceProlong == UAMGFaceProlongation::BoundaryAggregatesInteriorZero)
			os << "aggregate interface faces, 0 on interior faces ";
		else if (_faceProlong == UAMGFaceProlongation::FaceAggregates)
			os << "aggregate all faces ";
		os << "[-face-prolong " << (unsigned)_faceProlong << "]" << endl;

		os << "\t" << "Coarsening Prolongation : ";
		if (_coarseningProlong == UAMGProlongation::ReconstructionTrace)
			os << "ReconstructionTrace ";
		else if (_coarseningProlong == UAMGProlongation::FaceProlongation)
			os << "FaceProlongation ";
		else if (_coarseningProlong == UAMGProlongation::ReconstructTraceOrInject)
			os << "ReconstructTraceOrInject ";
		else if (_coarseningProlong == UAMGProlongation::ReconstructSmoothedTraceOrInject)
			os << "ReconstructSmoothedTraceOrInject ";
		else if (_coarseningProlong == UAMGProlongation::HarmonicExtensionOrInject)
			os << "HarmonicExtensionOrInject ";
		os << "[-coarsening-prolong " << (unsigned)_coarseningProlong << "]" << endl;

		os << "\t" << "Multigrid prolongation  : ";
		if (_multigridProlong == UAMGProlongation::ReconstructionTrace)
			os << "ReconstructionTrace ";
		else if (_multigridProlong == UAMGProlongation::ChainedCoarseningProlongations)
			os << "Chained coarsening prolongations ";
		else if (_multigridProlong == UAMGProlongation::FaceProlongation)
			os << "FaceProlongation ";
		else if (_multigridProlong == UAMGProlongation::ReconstructTraceOrInject)
			os << "ReconstructTraceOrInject ";
		else if (_multigridProlong == UAMGProlongation::ReconstructSmoothedTraceOrInject)
			os << "ReconstructSmoothedTraceOrInject ";
		os << "[-prolong " << (unsigned)_multigridProlong << "]" << endl;
	}

	void EndSerialize(ostream& os) const override
	{
	}

	void Setup(const SparseMatrix& A) override
	{
		Utils::FatalError("The method Setup(const SparseMatrix& A) cannot be used for this solver.");
	}

	// A_F_F: may be empty (0 x 0) if A_F_FNeeded() is false: the algorithm of the paper only uses A_T_T and A_T_F.
	// A_F_T: empty (0 x 0) if the matrix is symmetric (A_F_T = A_T_F^T). Otherwise, the same algorithm runs on the
	// matrix itself, all the blocks read in full (see UncondensedLevel::Symmetric): the couplings of the aggregation
	// from the averaged traces of A_T_F and A_F_T, the reconstruction -A_T_T^{-1} A_T_F (inverse of the static
	// condensation), the smoothing of the prolongation and the Galerkin coarse operators P^T A P with the matrix; then
	// the Gauss-Seidel smoothers follow the downwind order of each level (see DownwindOrder()), the K-cycle must iterate
	// with GCR, and the coarse solver must not be Cholesky.
	// cellInterpOfOne, faceInterpOfOne: interpolation of the function 1 on the polynomial bases of the cells and faces,
	// one coefficient c per cell and per face (numbered as the blocks of rows and columns of A_T_F). The bases must be
	// hierarchical with a constant first function phi_0: 1 = c phi_0. Used to correct a restrictive assumption of the
	// paper, where c = 1 everywhere (see UncondensedLevel::CoarsenMesh()). The coarsening prolongation
	// HarmonicExtensionOrInject doesn't use A_T_T, and cellInterpOfOne only enters the couplings of the aggregation
	// (see UncondensedLevel::UsesCellBlocks()).
	void Setup(const SparseMatrix& A, const SparseMatrix& A_T_T, const SparseMatrix& A_T_F, const SparseMatrix& A_F_T, const SparseMatrix& A_F_F, const Vector& cellInterpOfOne, const Vector& faceInterpOfOne) override
	{
		if (cellInterpOfOne.rows() != A_T_F.rows() / _cellBlockSize || faceInterpOfOne.rows() != A_T_F.cols() / _faceBlockSize)
			Utils::FatalError("UncondensedAMG: the interpolations of 1 on the cells and faces must have one coefficient per cell (" + to_string(A_T_F.rows() / _cellBlockSize) + ") and per face (" + to_string(A_T_F.cols() / _faceBlockSize) + "), got " + to_string(cellInterpOfOne.rows()) + " and " + to_string(faceInterpOfOne.rows()) + ".");
		if (!cellInterpOfOne.allFinite() || (cellInterpOfOne.array() == 0).any() || !faceInterpOfOne.allFinite() || (faceInterpOfOne.array() == 0).any())
			Utils::FatalError("UncondensedAMG: the interpolations of 1 on the cells and faces must be finite and non-zero.");
		_symmetric = A_F_T.rows() == 0;
		if (!_symmetric)
		{
			if (A_F_T.rows() != A_T_F.cols() || A_F_T.cols() != A_T_F.rows())
				Utils::FatalError("UncondensedAMG: A_F_T must have the sizes of the transpose of A_T_F.");
			CheckNonsymmetricOptions();
		}

		if (A_F_F.rows() == 0 && A_F_FNeeded())
			Utils::FatalError("UncondensedAMG: the chosen options need the block A_F_F.");

		if (Utils::IsRefinementStrategy(this->H_CS))
			this->H_CS = H_CoarsStgy::MultiplePairwiseAggregation;
		if (this->H_CS == H_CoarsStgy::MultiplePairwiseAggregation && this->CoarseningFactor == 0)
			this->CoarseningFactor = 3.8;

		// Mixed precision: the levels in single precision if requested and possible, otherwise in double
		this->_mixedPrecision = this->MixedPrecision;
		this->_fineLevel = NewFineLevel();
		if (this->_mixedPrecision && !MixedPrecisionApplies(dynamic_cast<const UncondensedLevel&>(*this->_fineLevel)))
		{
			delete this->_fineLevel;
			this->_mixedPrecision = false;
			this->_fineLevel = NewFineLevel();
		}
		UncondensedLevel* fine = dynamic_cast<UncondensedLevel*>(this->_fineLevel);
		_blockCSRInDouble = (!this->_mixedPrecision || FaceNearNullSpace.cols() > 0) && BlockCSRStorage && BlockCSRApplies();
		_blockCSR = this->_mixedPrecision || _blockCSRInDouble;
		fine->BlockCSRStorage = _blockCSR;

		// If the constant has coordinate 1 everywhere, as in the paper, no rescaling: the setup is unchanged
		if ((cellInterpOfOne.array() != 1).any() || (faceInterpOfOne.array() != 1).any())
		{
			fine->CellInterpOfOne = cellInterpOfOne;
			fine->FaceInterpOfOne = faceInterpOfOne;
		}
		fine->CheckHarmonicExtension(this->H_CS, this->FaceCoarseningStgy);

		fine->A_T_T = &A_T_T;
		fine->A_T_F = &A_T_F;
		fine->A_F_T = _symmetric ? nullptr : &A_F_T;
		fine->A_F_F = A_F_F.rows() > 0 ? &A_F_F : nullptr;
		// The levels in single precision: the copy of the operator of the finest level, the only one (the setup reads A in
		// double, which stays the matrix of the outer Krylov method and of the residuals), made by the level, in block
		// CSR if its faces have several DoFs, in CSR otherwise (UncondensedLevel::OnStartSetup())
		_singular = SingularMatrix;
		_kernel = _singular ? SingularSolver::Kernel(faceInterpOfOne, _faceBlockSize, A.rows(), VectorComponents, Functions(), FaceNearNullSpaceDoFs()) : vector<Vector>();

		Multigrid::Setup(A);

		_localOperator.Current.Free();
		_localOperator.Next.Free();
		_localOperator.Assembled = nullptr;
		ReleaseOperatorsInDouble();

		// The blocks are only read during the setup: the caller may free them (the library fhhos4 does)
		fine->A_T_T = nullptr;
		fine->A_T_F = nullptr;
		fine->A_F_F = nullptr;
		fine->A_F_T = nullptr;
	}

	void Setup(const DistributedMatrix& A) override
	{
		Utils::FatalError("The method Setup(const DistributedMatrix& A) cannot be used for this solver.");
	}

	// On several processes (MPI): the blocks distributed by rows (see IterativeSolver). The same algorithm, where each
	// process aggregates its own cells (UncondensedLevel::CoarsenInDistributedPasses()), with the default options only.
	// Each face must belong to a process that owns one of its cells. The blocks are only read by the setup.
	void Setup(const DistributedMatrix& A, const SparseMatrix& A_T_T, const SparseMatrix& A_T_F, const SparseMatrix& A_F_T, shared_ptr<const IndexMap> faceMap, const Vector& cellInterpOfOne, const Vector& faceInterpOfOne) override
	{
		const Communicator& comm = A.Comm();
		const IndexMap& faces = *faceMap;
		_symmetric = comm.All(A_F_T.rows() == 0 && A_F_T.cols() == 0);
		bool invalid = A.RowBlockSize != _faceBlockSize || A.RowMap->Offsets != faces.Offsets || A_T_F.cols() != faces.NLocal() * _faceBlockSize
			|| A_T_F.rows() % _cellBlockSize != 0 || A_T_T.rows() != A_T_F.rows() || A_T_T.cols() != A_T_T.rows()
			|| cellInterpOfOne.rows() != A_T_F.rows() / _cellBlockSize || faceInterpOfOne.rows() != faces.NOwned
			|| (!_symmetric && (A_F_T.rows() != A_T_F.cols() || A_F_T.cols() != A_T_F.rows()));
		if (comm.Any(invalid))
			Utils::FatalError("UncondensedAMG: on several processes, the blocks must have the rows of the cells and faces of each process, the same faces in the operator and in A_T_F (and A_F_T: those of the cells of the process), and the interpolations of 1 on the cells and faces of the process.");
		if (!_symmetric)
			CheckNonsymmetricOptions();
		bool zeroOrInfinite = !cellInterpOfOne.allFinite() || (cellInterpOfOne.array() == 0).any() || !faceInterpOfOne.allFinite() || (faceInterpOfOne.array() == 0).any();
		if (comm.Any(zeroOrInfinite))
			Utils::FatalError("UncondensedAMG: the interpolations of 1 on the cells and faces must be finite and non-zero.");
		if (A_F_FNeeded())
			Utils::FatalError("UncondensedAMG: on several processes, the options that need the block A_F_F are not available.");
		if (this->HP_CS != HP_CoarsStgy::H_only && this->HP_CS != HP_CoarsStgy::P_then_H)
			Utils::FatalError("UncondensedAMG: on several processes, only the p-coarsening then the h-coarsening (or the h-coarsening alone) are available.");

		// Mixed precision and block CSR (the block Diag of each process): as on one process
		this->_mixedPrecision = this->MixedPrecision;
		this->_fineLevel = NewFineLevel();
		if (this->_mixedPrecision && !MixedPrecisionApplies(dynamic_cast<const UncondensedLevel&>(*this->_fineLevel)))
		{
			delete this->_fineLevel;
			this->_mixedPrecision = false;
			this->_fineLevel = NewFineLevel();
		}
		UncondensedLevel* fine = dynamic_cast<UncondensedLevel*>(this->_fineLevel);
		_blockCSRInDouble = (!this->_mixedPrecision || FaceNearNullSpace.cols() > 0) && BlockCSRStorage && BlockCSRApplies();
		_blockCSR = this->_mixedPrecision || _blockCSRInDouble;
		fine->BlockCSRStorage = _blockCSR;
		fine->A_T_T = &A_T_T;
		fine->A_T_F = &A_T_F;
		fine->A_F_T = _symmetric ? nullptr : &A_F_T;
		fine->A_F_F = nullptr;
		fine->FaceMap = faceMap;

		// The interpolations of 1 on the faces of the cells of the process (the ghosts of FaceMap too)
		bool scaling = (cellInterpOfOne.array() != 1).any() || (faceInterpOfOne.array() != 1).any();
		if (comm.Any(scaling))
		{
			fine->CellInterpOfOne = cellInterpOfOne;
			fine->FaceInterpOfOne = faces.WithGhosts(faceInterpOfOne, 1);
		}

		if (Utils::IsRefinementStrategy(this->H_CS))
			this->H_CS = H_CoarsStgy::MultiplePairwiseAggregation;
		if (this->H_CS == H_CoarsStgy::MultiplePairwiseAggregation && this->CoarseningFactor == 0)
			this->CoarseningFactor = 3.8;
		fine->CheckHarmonicExtension(this->H_CS, this->FaceCoarseningStgy);
		// The levels in single precision: the copy of the operator of the finest level (A stays that of the setup, of the
		// outer Krylov method and of the residuals), Diag in block CSR if its faces have several DoFs (as on one process)
		if (this->_mixedPrecision)
		{
			bool diagInCSR = !(_blockCSR && _faceBlockSize > 1);
			_singleDistributedA = A.Cast<float>(diagInCSR);
			fine->SingleDistributedOperator = &_singleDistributedA;
			if (diagInCSR)
				fine->SingleOperatorMatrix = &_singleDistributedA.Diag;
		}
		_singular = SingularMatrix;
		_kernel = _singular ? SingularSolver::Kernel(faceInterpOfOne, _faceBlockSize, A.LocalRows(), VectorComponents, Functions(), FaceNearNullSpaceDoFs()) : vector<Vector>();

		Multigrid::Setup(A);

		_localOperator.Current.Free();
		_localOperator.Next.Free();
		_localOperator.Assembled = nullptr;
		_localOperator.AssembledDistributed = nullptr;
		ReleaseOperatorsInDouble();
		fine->A_T_T = nullptr;
		fine->A_T_F = nullptr;
		fine->A_F_T = nullptr;
	}

	// SingularMatrix, after the setup: the kernel of the matrix on the faces (of the process), orthonormal vectors: the
	// interpolation of 1 of each component (SingularSolver::Kernel()), or the near null space functions orthonormalized
	const vector<Vector>& Kernel() const
	{
		return _kernel;
	}

	// SingularMatrix: the coarse solver wrapped by SingularSolver, with the kernel of the coarsest level: its interpolation
	// of 1 of each of its components (the m functions on their p-level and the h-levels under it), or the functions on a
	// level in the given bases (the coarsening stopped before their p-level); and the compatibility condition of the
	// other coarse levels (UncondensedLevel::Kernel)
	void InitializeCoarseSolver() override
	{
		Multigrid::InitializeCoarseSolver();
		this->EnforceCompatibilityCondition = _singular;
		if (!_singular)
			return;
		Level* level = this->_fineLevel;
		while (level->CoarserLevel)
			level = level->CoarserLevel;
		SingularSolver* singular = dynamic_cast<SingularSolver*>(this->CoarseSolver);
		if (!singular)
		{
			singular = new SingularSolver(this->CoarseSolver);
			this->CoarseSolver = singular;
		}
		UncondensedLevel& coarsest = dynamic_cast<UncondensedLevel&>(*level);
		bool inGivenBases = coarsest.PolynomialDegree() > 0;
		singular->SetKernel(coarsest.FaceInterpOfOne, coarsest.FaceBlockSize(), coarsest.VectorComponents, inGivenBases ? Functions() : nullptr, FaceNearNullSpaceDoFs());

		// The kernels of the levels in double between the finest and the coarsest, as the coarsest's (the levels in single
		// precision have none: their right-hand sides come from the finest, projected by ExecuteOneIteration()). From a
		// level redistributed onto fewer processes (reached there only: the coarsest on the others), normalized on them.
		optional<CurrentCommunicator> onItsProcesses;
		for (Level* l = this->_fineLevel->CoarserLevel; l && !l->IsCoarsestLevel(); l = l->CoarserLevel)
		{
			if (l->Redistributed)
				onItsProcesses.emplace(l->FinerLevel->CoarseLevelGather->Targets());
			UncondensedLevel& uncondensed = dynamic_cast<UncondensedLevel&>(*l);
			if (!l->InSinglePrecision())
				uncondensed.Kernel = SingularSolver::Kernel(uncondensed.FaceInterpOfOne, uncondensed.FaceBlockSize(), l->OperatorMatrix->rows(), uncondensed.VectorComponents, l->PolynomialDegree() > 0 ? Functions() : nullptr, FaceNearNullSpaceDoFs());
		}
	}

	// SingularMatrix: the right-hand side of the cycle projected onto Im(A), and its output orthogonally to the kernel.
	// The right-hand side of the cycle, the residual of the outer Krylov method, regains a kernel component, the rounding
	// of A x (about eps |A| |x|), which stays as the residual decreases: sent down the levels, it stalls the K-cycle at
	// small tolerances (pure traction elasticity on a fine mesh). The kernel component added by the smoothers, invisible
	// to A, would accumulate in the iterates of the Krylov method until the rounding errors of A x on it stall the
	// convergence.
	IterationResult ExecuteOneIteration(const Vector& b, Vector& x, bool& xEquals0, bool computeResidual, bool computeAx, const IterationResult& oldResult) override
	{
		Vector compatibleB;
		if (_singular)
		{
			compatibleB = b;
			SingularSolver::Project(compatibleB, _kernel);
		}
		IterationResult result = Multigrid::ExecuteOneIteration(_singular ? compatibleB : b, x, xEquals0, computeResidual, computeAx, oldResult);
		if (_singular)
		{
			SingularSolver::Project(x, _kernel);
			result.SetX(x);
		}
		return result; // the only return: elided (IterationResult's copy constructor starts a new iteration, without Ax)
	}

	Vector Solve(const Vector& b, string initialGuessCode) override
	{
		if (initialGuessCode.compare("smooth") == 0)
			Utils::Warning("Smooth initial guess unmanaged in AMG.");
		return Multigrid::Solve(b, initialGuessCode);
	}

	// The options that need a symmetric matrix
	void CheckNonsymmetricOptions() const
	{
		if (this->Cycle == CycleType::K && this->KCycleKrylov != KrylovMethod::GCR)
			Utils::FatalError("UncondensedAMG: the K-cycle of a non-symmetric matrix must iterate with GCR, not FCG.");
		MUMPSSolver* mumps = dynamic_cast<MUMPSSolver*>(this->CoarseSolver);
		if (dynamic_cast<EigenSparseCholesky*>(this->CoarseSolver) || (mumps && mumps->SPD))
			Utils::FatalError("UncondensedAMG: the Cholesky factorization cannot be the coarse solver of a non-symmetric matrix (use LU).");
	}

	// The blocks A_F_F are not used by the algorithm of the paper (only A_T_T and A_T_F are), but by some options
	bool A_F_FNeeded() const
	{
		bool pLevelAfterHLevel = this->HP_CS == HP_CoarsStgy::H_then_P || this->HP_CS == HP_CoarsStgy::HP_then_P || this->HP_CS == HP_CoarsStgy::Alternate;
		return pLevelAfterHLevel // the p-coarsening extracts its blocks from those of the finer level
			|| this->FaceCoarseningStgy == FaceCoarseningStrategy::InterfaceCollapsingAndTryAggregInteriorToInterfaces // face couplings
			|| _coarseningProlong == UAMGProlongation::HighOrder || _multigridProlong == UAMGProlongation::HighOrder; // trace on the removed faces
	}

private:
	// Q_F chained over the coarsening steps is used by the multigrid prolongation if it is not the chained coarsening prolongations,
	// and by the coarse operator if it is not the Galerkin one
	bool ChainedQ_FNeeded() const
	{
		return _multigridProlong != UAMGProlongation::ChainedCoarseningProlongations || !this->UseGalerkinOperator;
	}

	// Mixed precision: the levels in single precision run the default options (UncondensedLevel::MixedPrecisionApplies(),
	// the Galerkin operators, without the options that need A_F_F, e.g. p-levels after h-levels) and smoothers that have
	// a single precision version (Chebyshev, Gauss-Seidel), without the zero-mean condition nor the exports of the
	// multigrid (SingularMatrix: the compatibility condition only on the levels in double). Otherwise the levels are in
	// double (the reason printed).
	bool MixedPrecisionApplies(const UncondensedLevel& fine) const
	{
		// Those of the blocks of the finest level and of the levels of degree 0 (scalar: the scalar Gauss-Seidel)
		auto smootherSupports = [this](SmootherType type, int iterations)
		{
			bool supports = true;
			for (int blockSize : { this->BlockSizeForBlockSmoothers, 1 })
				supports = supports && unique_ptr<Smoother>(SmootherFactory::Create(type, iterations, blockSize, this->RelaxationParameter, this->L1Theta))->SupportsSinglePrecision();
			return supports;
		};
		string unsupported;
		if (!fine.MixedPrecisionApplies(this->H_CS, this->FaceCoarseningStgy) || !this->UseGalerkinOperator || A_F_FNeeded())
			unsupported = "the coarsening options other than the flat passes with the chained coarsening prolongations, the Galerkin operators and the p-levels before the h-levels";
		else if (this->ApplyZeroMeanCondition)
			unsupported = "the zero-mean condition";
		else if (this->ExportComponents || this->ExportIterationVectors)
			unsupported = "the exports of the multigrid";
		else if (!smootherSupports(this->PreSmoother, this->PreSmoothingIterations) || !smootherSupports(this->PostSmoother, this->PostSmoothingIterations))
			unsupported = "smoothers without a single precision version (the Chebyshev and Gauss-Seidel smoothers have one)";
		if (!unsupported.empty())
			Utils::Log() << "\tLevels in double precision: the mixed precision does not support " << unsupported << endl;
		return unsupported.empty();
	}

	// The block CSR storage in double (BlockCSRStorage): with smoothers that support it (Chebyshev, block Gauss-Seidel);
	// otherwise in CSR (the reason printed)
	bool BlockCSRApplies() const
	{
		if (_faceBlockSize == 1) // no level has blocks
			return false;
		auto smootherSupports = [this](SmootherType type, int iterations)
		{
			return unique_ptr<Smoother>(SmootherFactory::Create(type, iterations, this->BlockSizeForBlockSmoothers, this->RelaxationParameter, this->L1Theta))->SupportsBlockCSR();
		};
		bool applies = smootherSupports(this->PreSmoother, this->PreSmoothingIterations) && smootherSupports(this->PostSmoother, this->PostSmoothingIterations);
		if (!applies)
			Utils::Log() << "\tOperators in CSR: the block CSR storage requires smoothers that support it (the Chebyshev and block Gauss-Seidel smoothers)" << endl;
		return applies;
	}

	// Mixed precision, after the setup: the operators in double of the p-levels released (see ReleaseOperatorInDouble())
	void ReleaseOperatorsInDouble()
	{
		if (!this->_mixedPrecision)
			return;
		for (Level* level = this->_fineLevel->CoarserLevel; level; level = level->CoarserLevel)
		{
			if (auto* inSingle = dynamic_cast<UncondensedLevelOf<float>*>(level)) // not the levels of the near null space functions
				inSingle->ReleaseOperatorInDouble();
		}
	}

	// The finest level, in the precision of the levels, with the local matrices of the operators
	Level* NewFineLevel()
	{
		UncondensedLevel* fine = dynamic_cast<UncondensedLevel*>(this->CreateFineLevel());
		fine->LocalOp = &_localOperator;
		return fine;
	}

	// The near null space functions on the faces, if given (null otherwise), and their rows per face (the DoFs of degree <= 1)
	const DenseMatrix* Functions() const
	{
		return FaceNearNullSpace.cols() > 0 ? &FaceNearNullSpace : nullptr;
	}
	int FaceNearNullSpaceDoFs() const
	{
		return VectorComponents * (int)PolynomialSpaceDimension(_dim - 1, 1, _polynomialSpaceQ);
	}

	// A level in single precision (with _mixedPrecision, but the levels of the near null space functions: see
	// CreateCoarseLevel()) or in double
	UncondensedLevel* CreateLevel(int number, int degree, int cellBlockSize, int faceBlockSize, bool inSinglePrecision) const
	{
		UncondensedLevel* level;
		if (inSinglePrecision)
			level = new UncondensedLevelOf<float>(number, degree, cellBlockSize, faceBlockSize, _strongCouplingThreshold, _faceProlong, _coarseningProlong, _multigridProlong);
		else
			level = new UncondensedLevelOf<double>(number, degree, cellBlockSize, faceBlockSize, _strongCouplingThreshold, _faceProlong, _coarseningProlong, _multigridProlong);
		level->ComputeCoarseA_F_F = A_F_FNeeded();
		level->BlockCSRStorage = inSinglePrecision ? _blockCSR : _blockCSRInDouble;
		level->ComputeQ_F = ChainedQ_FNeeded();
		level->ManageAnisotropy = ManageAnisotropy;
		level->CollapseBoundaryFaces = CollapseBoundaryFaces;
		level->Symmetric = _symmetric;
		level->DownwindOrdering = DownwindOrdering;
		level->PermuteInDownwindOrder = PermuteInDownwindOrder;
		level->VectorComponents = FaceNearNullSpace.cols() > 0 ? (int)FaceNearNullSpace.cols() : VectorComponents;
		return level;
	}

protected:
	Level* CreateFineLevel() const override
	{
		return CreateLevel(0, _degree, _cellBlockSize, _faceBlockSize, this->_mixedPrecision);
	}

	Level* CreateCoarseLevel(Level* fineLevel, CoarseningType coarseningType, int coarseDegree) override
	{
		if (coarseningType == CoarseningType::HP)
			Utils::FatalError("hp-coarsening not allowed for this multigrid.");

		UncondensedLevel* fine = dynamic_cast<UncondensedLevel*>(fineLevel);

		UncondensedLevel* coarse;
		if (coarseningType == CoarseningType::P)
		{
			bool nearNullSpaceFunctions = FaceNearNullSpace.cols() > 0 && coarseDegree == 0;
			int coarseCellBlockSize = nearNullSpaceFunctions ? (int)CellNearNullSpace.cols() : VectorComponents * (int)PolynomialSpaceDimension(_dim    , coarseDegree, _polynomialSpaceQ);
			int coarseFaceBlockSize = nearNullSpaceFunctions ? (int)FaceNearNullSpace.cols() : VectorComponents * (int)PolynomialSpaceDimension(_dim - 1, coarseDegree, _polynomialSpaceQ);
			// The level of the near null space functions and the h-levels under it in double precision: there a
			// rotation is a global function, whose energy is the small difference of large coefficients (those of its
			// translation part, as |x|^2 / h^2), lost in single precision (the cycle diverges: PERFORMANCE.md)
			coarse = CreateLevel(fine->Number + 1, coarseDegree, coarseCellBlockSize, coarseFaceBlockSize, this->_mixedPrecision && !nearNullSpaceFunctions);
			if (nearNullSpaceFunctions)
			{
				coarse->CellNearNullSpace = &CellNearNullSpace;
				coarse->FaceNearNullSpace = &FaceNearNullSpace;
				coarse->FaceNearNullSpaceDoFs = FaceNearNullSpaceDoFs();
			}
		}
		else
			coarse = CreateLevel(fine->Number + 1, fine->PolynomialDegree(), fine->CellBlockSize(), fine->FaceBlockSize(), dynamic_cast<UncondensedLevelOf<float>*>(fine) != nullptr);
		coarse->LocalOp = fine->LocalOp;
		return coarse;
	}
};