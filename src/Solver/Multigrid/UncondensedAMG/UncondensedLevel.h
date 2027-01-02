#pragma once
#include <deque>
#include <mutex>
#include <unsupported/Eigen/SparseExtra>
#include "HybridAlgebraicMesh.h"
#include "CoarseningPass.h"
#include "DistributedPass.h"
#include "LocalMatrices.h"
#include "../AggregAMG/AlgebraicMesh.h"
#include "../DownwindOrder.h"
#include "../Level.h"
#include "../../Direct/SingularSolver.h"
#include "../../../Utils/SparseMatrixOps.h"
#include "../../../Utils/PhaseTimes.h"
using namespace std;

// The aggregation of the faces of a mesh, as the prolongations need it (UncondensedLevel::BuildProlongation()): whether
// each face is removed (interior to an aggregate), the aggregate of each removed face, and the cells of each face
// (increasing). From HybridAlgebraicMesh, or from the flat coarsening passes (CoarseningPass).
struct FaceAggregation
{
	vector<bool> IsRemoved;
	vector<BigNumber> RemovedFaceAggregate; // -1 for the kept faces
	IndexLists FaceCells;
	BigNumber NCells = 0;
	BigNumber NAggregates = 0;

	FaceAggregation() {}

	// The mesh must be built (its faces' elements) and coarsened
	FaceAggregation(const HybridAlgebraicMesh& mesh)
	{
		BigNumber nFaces = mesh.Faces.size();
		NCells = mesh.Elements.size();
		NAggregates = mesh.CoarseElements.size();
		IsRemoved.resize(nFaces);
		RemovedFaceAggregate.assign(nFaces, -1);
		for (BigNumber f = 0; f < nFaces; ++f)
		{
			IsRemoved[f] = mesh.Faces[f].IsRemovedOnCoarseMesh;
			if (IsRemoved[f])
				RemovedFaceAggregate[f] = mesh.Faces[f].CoarseElements[0]->Number;
		}
		FaceCells.Allocate(nFaces, [&](BigNumber f) { return mesh.Faces[f].Elements.size(); });
		for (BigNumber f = 0; f < nFaces; ++f)
			for (int a = 0; a < FaceCells.Size(f); ++a)
				FaceCells[f][a] = mesh.Faces[f].Elements[a]->Number;
	}
};

// A level of U-AMG: the part that doesn't depend on the precision of its matrices (UncondensedLevelOf<T>), the options,
// the sizes of the blocks and the interpolations of 1
class UncondensedLevel : public Level
{
protected:
	UAMGFaceProlongation _faceProlong = UAMGFaceProlongation::FaceAggregates;
	UAMGProlongation _coarseningProlong = UAMGProlongation::FaceProlongation;
	UAMGProlongation _multigridProlong = UAMGProlongation::ReconstructSmoothedTraceOrInject;
	int _degree;
	int _cellBlockSize;
	int _faceBlockSize;
	double _strongCouplingThreshold;
public:
	// The transfers of the levels built by the flat coarsening passes (on one process, with the chained coarsening
	// prolongations), whose faces have at least PassProlongationsMinFaceBlockSize DoFs, apply the prolongations of the
	// passes one after the other, P_1 (P_2 (... P_n e)), and their transposes, R_n (... (R_1 r)), instead of their
	// product P: the same transfers up to rounding. With blocks (k = 2, -hp-cs h), P costs a third of the setup and has
	// 80% more non-zeros than the factors: setup -32..-43%, transfers -26..-29%. At degree 0 (all the h-levels of the
	// default p-then-h coarsening), the factors save the product (setup -3..-14%) but have many rows of one non-zero
	// (the injections), and slow the transfers down (+27..+68%): P (PERFORMANCE.md). False: P everywhere, as the passes
	// of HybridAlgebraicMesh (the reference of the tests).
	inline static bool KeepPassProlongations = true;
	inline static int PassProlongationsMinFaceBlockSize = 2;

	// The blocks of the matrix of the level, in double whatever the precision of the levels (they are only read by the
	// setup)
	const SparseMatrix* A_T_T;
	const SparseMatrix* A_T_F;
	const SparseMatrix* A_F_F;
	// Non-symmetric matrix: the block A_F_T (faces x cells); null if the matrix is symmetric (A_F_T = A_T_F^T)
	const SparseMatrix* A_F_T = nullptr;

	// On several processes (MPI, DistributedOperator set): the local numbers of the faces of the columns of A_T_F, i.e.
	// of the faces of the cells of the process: its own faces (those of the rows of the operator), then the others
	// (ghosts), also the rows of A_F_T. The cells of A_T_T, A_T_F and A_F_T are all owned. Null on one process.
	shared_ptr<const IndexMap> FaceMap;

	// Set by UncondensedAMG. The same algorithm runs for a symmetric matrix or not; a symmetric one is optimized: the
	// blocks A_T_T, A_T_F, A_F_F and the operator are read from their lower triangular part, the blocks of A_T_T are
	// factorized by Cholesky (LU otherwise), the local Galerkin products (LocalOp) compute the lower triangular parts.
	// Non-symmetric: all the blocks are read in full, A_F_T is given, the coarse operators are P^T A P (restriction P^T).
	bool Symmetric = true;

	// Set by UncondensedAMG: with a non-symmetric matrix, the Gauss-Seidel smoothers follow the downwind order of the
	// operator (DownwindOrder()), in the pre- and post-smoothing
	bool DownwindOrdering = true;
	// Set by UncondensedAMG: with a downwind order, a level in single precision on one process has the matrices of its
	// cycle permuted in that order (Level::BlockPermutation) instead of sweeping in it: its operator (the finest level
	// and the p-levels: their copy in float, permuted in the same copy; the h-levels: in place), its transfers (the rows
	// of its prolongation, the columns of the finer level's: SetCoarserPermutation()); its smoothers sweep forward in
	// their natural order (Smoother::SetForwardSweepsOnly()). The setup (the coarsening, the coarser operators) reads
	// the matrices in its own numbering, before they are permuted.
	bool PermuteInDownwindOrder = false;

	// Set by UncondensedAMG, to skip the computations that the chosen options don't use:
	// - the blocks A_F_F of the coarse levels, computed at each coarsening step, and the fine one (may be null);
	// - the face prolongation Q_F chained over the coarsening steps.
	// If not computed, the coarse level's A_F_F is null.
	bool ComputeCoarseA_F_F = true;
	bool ComputeQ_F = true;

	// Set by UncondensedAMG: in the face prolongation FaceProlongation, the removed faces that belong to a coarse face
	// take its value instead of the average of the faces of their coarse element (see BuildQ_F()).
	bool ManageAnisotropy = true;

	// Set by UncondensedAMG: the faces of a single cell (the boundary of the domain in the system, e.g. Neumann faces)
	// removed by the coarsening (false), or collapsed into one coarse face per aggregate (see
	// CoarseningPass::CollapseBoundaryFaces)
	bool CollapseBoundaryFaces = false;

	// Set by UncondensedAMG: the operator of the cycle of the levels whose faces have several DoFs (but the coarsest)
	// stored by blocks (block CSR, Level::BlockOperator), in the precision of the levels (OnStartSetup()): with the levels
	// in single precision (instead of their CSR copy in float), or in double (UncondensedAMG::BlockCSRStorage: a copy)
	bool BlockCSRStorage = false;

	// Interpolation of the function 1 on the bases of the cells and faces of this level, one coefficient c per cell and
	// per face (hierarchical bases with a constant first function phi_0: 1 = c phi_0), used to rescale the matrices
	// before the h-coarsening (see CoarsenMesh()). The same on the p-coarse levels (same phi_0). Empty if c = 1
	// everywhere: when it is given so, and on the levels built by h-coarsening, where the constant has coordinate 1 by
	// construction.
	Vector CellInterpOfOne;
	Vector FaceInterpOfOne;

	// Set by UncondensedAMG: the number of components of the unknown (UncondensedAMG::VectorComponents), whose constants
	// are the first VectorComponents DoFs of each block, each of coordinate c (the interpolation of 1 of the block)
	int VectorComponents = 1;

	// SingularMatrix: the kernel of the operator of this level (on the faces of the process), orthonormal vectors, set by
	// UncondensedAMG on the levels in double between the finest and the coarsest (whose coarse solver has its own) for
	// their compatibility condition. Empty otherwise.
	vector<Vector> Kernel;

	// The right-hand side of this level (the restricted residual) projected onto Im(A), the orthogonal of the kernel (A
	// symmetric). In exact arithmetic it is there already (P maps the kernel of this level into that of the finer one);
	// the rounding errors of the finer levels add a kernel component, along which the cycle would push its iterate.
	void EnforceCompatibilityCondition(Vector& b) override
	{
		SingularSolver::Project(b, Kernel);
	}
	Flops EnforceCompatibilityConditionCost(Vector& b) override
	{
		return Kernel.size() * (Cost::Dot(b) + Cost::VectorDAXPY(b));
	}

	// Set by UncondensedAMG on the p-level of the near null space functions (UncondensedAMG::CellNearNullSpace): their
	// coefficients on the first DoFs of each cell and face of the finer level, the columns of the prolongation from this
	// level, block by block, instead of the injection (see ExtractCoarseMatrix() and ProlongIn()). Null on the others.
	// On several processes, those of the owned cells and faces. FaceNearNullSpaceDoFs: the rows of FaceNearNullSpace per
	// face (also on a process that owns no face).
	const DenseMatrix* CellNearNullSpace = nullptr;
	const DenseMatrix* FaceNearNullSpace = nullptr;
	int FaceNearNullSpaceDoFs = 0;

	// Local matrices of the operator, shared by the levels (set by UncondensedAMG). If null, the Galerkin products
	// of the coarsening passes are global sparse products.
	LocalOperator* LocalOp = nullptr;

	// The coarsening passes with the default options run on flat arrays (CoarseningPass, see FlatPassesApply()). False
	// runs those of HybridAlgebraicMesh, which give the same results and implement the other options: the reference
	// against which the tests check the flat passes.
	inline static bool UseFlatPasses = true;

	UncondensedLevel(int number, int degree, int cellBlockSize, int faceBlockSize, double strongCouplingThreshold, UAMGFaceProlongation faceProlong, UAMGProlongation coarseningProlong, UAMGProlongation mgProlong)
		: Level(number)
	{
		//if (cellBlockSize > 1 || faceBlockSize > 1)
			//Utils::Warning("This multigrid is efficient if cellBlockSize = faceBlockSize = 1. It may converge badly.");

		this->_degree = degree;
		this->_cellBlockSize = cellBlockSize;
		this->_faceBlockSize = faceBlockSize;
		this->_strongCouplingThreshold = strongCouplingThreshold;
		this->_faceProlong = faceProlong;
		this->_coarseningProlong = coarseningProlong;
		this->_multigridProlong = mgProlong;
	}

	GlobalNumber NUnknowns() override
	{
		if (FaceMap)
			return FaceMap->GlobalSize * _faceBlockSize; // of all the processes
		return A_T_F->cols();
	}

	int PolynomialDegree() override
	{
		return _degree;
	}

	int BlockSizeForBlockSmoothers() override
	{
		return _faceBlockSize;
	}

	int CellBlockSize()
	{
		return _cellBlockSize;
	}

	int FaceBlockSize()
	{
		return _faceBlockSize;
	}

	virtual void SetCoarserPermutation(const vector<BigNumber>* coarserPermutation) = 0; // see UncondensedLevelOf

	// Mixed precision: the levels in single precision (UncondensedLevelOf<float>) run the flat coarsening passes with the
	// chained coarsening prolongations (and, checked by UncondensedAMG, the Galerkin operators, the p-levels before the
	// h-levels only)
	bool MixedPrecisionApplies(H_CoarsStgy coarseningStgy, FaceCoarseningStrategy faceCoarseningStgy) const
	{
		return FlatPassesApply(coarseningStgy, faceCoarseningStgy) && _multigridProlong == UAMGProlongation::ChainedCoarseningProlongations;
	}

	// Copy of A whose coefficient (i, j) is multiplied by d_i d_j, d being the interpolation of 1 of the block (the
	// coordinate c of the constant) on the first VectorComponents DoFs of each block of rows (resp. columns), and 1 on the
	// other DoFs (an empty vector: 1 everywhere)
	SparseMatrix ScaleConstantDoFs(const SparseMatrix& A, const Vector& rowInterpOfOne, int rowBlockSize, const Vector& colInterpOfOne, int colBlockSize) const
	{
		SparseMatrix scaled = A;
		BigNumber nRows = scaled.rows();
		bool rows = rowInterpOfOne.rows() > 0, cols = colInterpOfOne.rows() > 0;
		int n = VectorComponents;
		#pragma omp parallel for
		for (BigNumber i = 0; i < nRows; ++i)
		{
			double d_i = rows && i % rowBlockSize < n ? rowInterpOfOne[i / rowBlockSize] : 1;
			for (SparseMatrix::InnerIterator it(scaled, i); it; ++it)
			{
				BigNumber j = it.col();
				double d_j = cols && j % colBlockSize < n ? colInterpOfOne[j / colBlockSize] : 1;
				it.valueRef() *= d_i * d_j;
			}
		}
		return scaled;
	}

	// A rescaled by ScaleConstantDoFs() into storage, or A itself if both interpolations are empty (or A null)
	const SparseMatrix* ScaledConstantDoFs(const SparseMatrix* A, const Vector& rowInterpOfOne, int rowBlockSize, const Vector& colInterpOfOne, int colBlockSize, SparseMatrix& storage) const
	{
		if (!A || (rowInterpOfOne.rows() == 0 && colInterpOfOne.rows() == 0))
			return A;
		storage = ScaleConstantDoFs(*A, rowInterpOfOne, rowBlockSize, colInterpOfOne, colBlockSize);
		return &storage;
	}

	// Multiplies the rows of the first VectorComponents DoFs of each block by the interpolation of 1 of the block (the
	// coordinate c of the constant). M of any precision.
	template <typename S>
	void ScaleConstantRows(SparseMatrixOf<S>& M, const Vector& interpOfOne, int blockSize) const
	{
		BigNumber nBlocks = interpOfOne.rows();
		int n = VectorComponents;
		#pragma omp parallel for
		for (BigNumber b = 0; b < nBlocks; ++b)
		{
			for (int c = 0; c < n; ++c)
				for (typename SparseMatrixOf<S>::InnerIterator it(M, b * blockSize + c); it; ++it)
					it.valueRef() *= interpOfOne[b];
		}
	}

	bool CoarseningCriteriaReached(H_CoarsStgy coarseningStgy, double requestedCoarseningRatio, int nCoarseningsPerformed, double coarseningRatio)
	{
		if (coarseningStgy == H_CoarsStgy::DoublePairwiseAggregation)
			return nCoarseningsPerformed == 2;
		if (coarseningStgy == H_CoarsStgy::MultiplePairwiseAggregation)
			return coarseningRatio >= requestedCoarseningRatio;
		if (coarseningStgy == H_CoarsStgy::AgglomerationCoarseningByFaceNeighbours)
			return nCoarseningsPerformed == 1; // only 1 pass of coarsening
		if (coarseningStgy == H_CoarsStgy::MultipleAgglomerationCoarseningByFaceNeighbours)
			return coarseningRatio >= requestedCoarseningRatio;
		return nCoarseningsPerformed == 1;
	}

	// The coarsening passes run on flat arrays (CoarseningPass), with the same results, with the local Galerkin products
	// (interface collapsing, coarsening prolongations 3 to 6), the aggregations of the cells, and the multigrid
	// prolongations other than FindInteriorThatReconstructs (which needs HybridAlgebraicMesh)
	bool FlatPassesApply(H_CoarsStgy coarseningStgy, FaceCoarseningStrategy faceCoarseningStgy) const
	{
		return UseFlatPasses && LocalGalerkinProducts()
			&& _multigridProlong != UAMGProlongation::FindInteriorThatReconstructs && _multigridProlong != UAMGProlongation::ReconstructionTranspose2Steps
			&& (coarseningStgy == H_CoarsStgy::MultiplePairwiseAggregation || coarseningStgy == H_CoarsStgy::DoublePairwiseAggregation
				|| coarseningStgy == H_CoarsStgy::AgglomerationCoarseningByFaceNeighbours || coarseningStgy == H_CoarsStgy::MultipleAgglomerationCoarseningByFaceNeighbours)
			&& faceCoarseningStgy == FaceCoarseningStrategy::InterfaceCollapsing;
	}

	// The Galerkin products of the coarsening passes are computed locally (see LocalMatrices) if the coarsening
	// prolongation sends the faces of a cell only to the coarse faces of its aggregate: with the face prolongations
	// with interface collapsing, and the coarsening prolongations made of the face prolongation on the kept faces.
	bool LocalGalerkinProducts() const
	{
		bool interfaceCollapsing = _faceProlong == UAMGFaceProlongation::BoundaryAggregatesInteriorAverage || _faceProlong == UAMGFaceProlongation::BoundaryAggregatesInteriorZero;
		bool localProlongation = _coarseningProlong == UAMGProlongation::FaceProlongation || _coarseningProlong == UAMGProlongation::FaceProlongationAndInteriorSmoothing
			|| _coarseningProlong == UAMGProlongation::ReconstructTraceOrInject || _coarseningProlong == UAMGProlongation::ReconstructSmoothedTraceOrInject
			|| _coarseningProlong == UAMGProlongation::HarmonicExtensionOrInject;
		return LocalOp && interfaceCollapsing && localProlongation;
	}

	// The coarsening prolongation HarmonicExtensionOrInject converts no cell value into face values: it doesn't use the
	// blocks A_T_T (of this level, of the coarse levels). The interpolations of 1 on the cells still enter the
	// couplings of the aggregation (see CoarsenMesh()).
	bool UsesCellBlocks() const
	{
		return _coarseningProlong != UAMGProlongation::HarmonicExtensionOrInject;
	}

	// HarmonicExtensionOrInject is only implemented in the flat coarsening passes, as coarsening prolongation chained
	// over the passes (checked by UncondensedAMG::Setup(), the coarsening options known)
	void CheckHarmonicExtension(H_CoarsStgy coarseningStgy, FaceCoarseningStrategy faceCoarseningStgy) const
	{
		if (_coarseningProlong == UAMGProlongation::HarmonicExtensionOrInject
			&& (!FlatPassesApply(coarseningStgy, faceCoarseningStgy) || _multigridProlong != UAMGProlongation::ChainedCoarseningProlongations))
			Utils::FatalError("UncondensedAMG: the coarsening prolongation " + to_string((unsigned)UAMGProlongation::HarmonicExtensionOrInject) + " (-coarsening-prolong) runs with the pairwise aggregation or the agglomeration (-cs mpa, dpa, n, mn), the interface collapsing (-fcs c, -face-prolong 1, 2), the Galerkin operator, and the chained coarsening prolongations as multigrid prolongation (-prolong 2).");
	}
};

// A level of U-AMG, the matrices of its cycle (operator, transfers, smoothers) in precision T: double, or float
// (Multigrid::MixedPrecision, see MixedPrecisionApplies()). The setup is the same in both: in double (the blocks, the
// local matrices of the operator and the prolongations of the coarsening passes, the operators of the p-levels: the same
// aggregates and coarse matrices), its results stored in T as they are produced (the coarse operator assembled in T).
template <typename T>
class UncondensedLevelOf : public UncondensedLevel
{
private:
	//SparseMatrix Q_T;
	SparseMatrix Q_F;

	SparseMatrix A_T_Tc;
	SparseMatrix A_T_Fc;
	SparseMatrix A_F_Fc;
	SparseMatrix A_F_Tc;
	// The blocks of a p-coarse level (SetupOperatorByBlockExtraction()), and its operator on one process (in double, the
	// input of the setup of the coarser levels; in single precision, also rounded: the operator of the cycle)
	SparseMatrix _extractedA, _extractedA_T_T, _extractedA_T_F, _extractedA_F_F, _extractedA_F_T;
	// A level in single precision on one process in CSR with an operator in double (the finest, the p-levels): the
	// operator of its cycle, its copy in float (OnStartSetup())
	FloatSparseMatrix _singleOperator;
	BlockSparseMatrix<T> _blockOperator; // the operator of the cycle in block CSR (BlockCSRStorage)
	vector<BigNumber> _downwindOrder; // non-symmetric matrix: the order of the faces in the sweeps of the smoothers
	// The transfers to a p-level, if this level or the p-level is permuted (Level::BlockPermutation): the position on the
	// p-level of the face at the position i of this level (SetCoarserPermutation()). Empty: the same position.
	vector<BigNumber> _pLevelPositions;
	// On several processes (see FaceMap): the faces of A_T_Fc (the FaceMap of the coarser level), the coarse operator
	// (that of the coarser level, in precision T), and the operator of a p-coarse level (in double, the input of the
	// setup of the coarser levels; in single precision, also rounded: the operator of the cycle)
	shared_ptr<const IndexMap> _coarseFaceMap;
	DistributedMatrixOf<T> _distributedAc;
	// The coarser level redistributed onto fewer processes (Level::Redistributed): its operator there, Ac on the process
	// 0; on several, _distributedAc on its faces there, _redistributedFaceMap (AssembleOnTargets()), while _coarseFaceMap
	// stays its layout on the processes of this level (the columns of the prolongation)
	bool _coarseLevelRedistributed = false;
	shared_ptr<const IndexMap> _redistributedFaceMap;
	DistributedMatrix _extractedOperator;
	DistributedMatrixOf<float> _singleExtractedOperator;
	// The prolongations of the coarsening passes of this level, P_1 (the faces of this level) to P_n (KeepPassProlongations),
	// their transposes, and the intermediate vectors of the transfers (_transferBuffers[i]: the faces of the pass i,
	// i = 1..n-1). Empty if the transfers use P (the product).
	deque<SparseMatrixOf<T>> _passP; // deque: see ChainFromCoarseSide()
	deque<SparseMatrixOf<T>> _passR;
	vector<VectorOf<T>> _transferBuffers;

	// The operator (its pointer), the prolongation and the restriction of this level in precision T
	const SparseMatrixOf<T>*& Op() { return this->template OperatorOf<T>(); }
	SparseMatrixOf<T>& Prolongation() { return this->template ProlongationOf<T>(); }
	SparseMatrixOf<T>& Restriction() { return this->template RestrictionOf<T>(); }
	DistributedMatrixOf<T>& DistributedProlongation() { return this->template DistributedProlongationOf<T>(); }

	// A matrix of the setup in precision T: moved in double, rounded in single precision
	static SparseMatrixOf<T> InPrecision(SparseMatrix&& M)
	{
		if constexpr (std::is_same_v<T, double>)
			return std::move(M);
		else
			return SparseMatrixOps::Cast<T>(M);
	}
public:
	SparseMatrixOf<T> Ac;

	UncondensedLevelOf(int number, int degree, int cellBlockSize, int faceBlockSize, double strongCouplingThreshold, UAMGFaceProlongation faceProlong, UAMGProlongation coarseningProlong, UAMGProlongation mgProlong)
		: UncondensedLevel(number, degree, cellBlockSize, faceBlockSize, strongCouplingThreshold, faceProlong, coarseningProlong, mgProlong)
	{}

	// Mixed precision: after the setup, the operator in double of a p-level in single precision (the input of the setup
	// of the coarser levels) is not needed, but on the coarsest level (the coarse solver's)
	void ReleaseOperatorInDouble()
	{
		if (!std::is_same_v<T, float> || this->IsCoarsestLevel())
			return;
		if (this->OperatorMatrix == &_extractedA)
		{
			this->OperatorMatrix = nullptr;
			_extractedA = SparseMatrix();
		}
		else if (this->DistributedOperator == &_extractedOperator)
		{
			this->DistributedOperator = nullptr;
			this->OperatorMatrix = nullptr;
			_extractedOperator = DistributedMatrix();
		}
	}

	void CoarsenMesh(H_CoarsStgy coarseningStgy, FaceCoarseningStrategy faceCoarseningStgy, FaceCollapsing bdryFaceCollapsing, double requestedCoarseningFactor, bool& noCoarserMeshProvided, bool& coarsestPossibleMeshReached) override
	{
		noCoarserMeshProvided = false;
		coarsestPossibleMeshReached = false;

		if (this->IsDistributed())
		{
			CoarsenMeshDistributed(coarseningStgy, faceCoarseningStgy, requestedCoarseningFactor, coarsestPossibleMeshReached);
			return;
		}

		if constexpr (std::is_same_v<T, double>) // a level in single precision has its (Galerkin) operator
		{
			if (!this->OperatorMatrix)
			{
				if (this->UseGalerkinOperator)
					ComputeGalerkinOperator();
				else
					SetupDiscretizedOperator();
			}
		}

		if (CellInterpOfOne.rows() == 0)
		{
			CoarsenInPasses(coarseningStgy, faceCoarseningStgy, requestedCoarseningFactor, coarsestPossibleMeshReached);
			return;
		}

		// Correction of a restrictive assumption of the paper (D. A. Di Pietro, F. Hülsemann, P. Matalon, P. Mycek,
		// U. Rüde, "Algebraic multigrid preconditioner for statically condensed systems arising from lowest-order hybrid
		// discretizations", SISC 2023). Its Section 2 takes the DoFs as values ("one scalar value per cell and per
		// face"), so that the coefficients 1 of Q_T, Q_F (3.3) and of the trace Π^f_c (after (3.7)) transfer the
		// constant functions: a coarse cell or face takes the value of the fine ones it aggregates, the trace of a cell
		// value on its faces is the same value. This only holds if the constant function 1 has the same coordinate c in
		// all the cell and face bases (c: the interpolation of 1 on each cell and face basis, 1 = c phi_0). Otherwise (e.g. orthonormal bases: c = sqrt(|T|) on a cell, sqrt(|F|) on a face),
		// the trace of the constant is c_F/c_T, not 1 (it is the geometric trace M_F^-1 M_FT of the h-multigrid that this
		// prolongation mimics), and aggregating fine functions of different coordinates does not give a constant. The
		// coarse spaces then lose the constants (more iterations), or, if c_F < c_T, the prolongation is amplified at
		// each coarsening pass until it overflows.
		// Correction: a change of coordinates on the first (constant) DoF of each cell and face block (the first
		// VectorComponents DoFs: the constant of each component), z_0 = y_0 / c, in
		// which the constant has coordinate 1 everywhere, as the paper assumes. The coarsening passes run on D A D
		// (D = diag(c) on the first DoFs, 1 elsewhere), and the prolongation is brought back to the coordinates of this
		// level, P = D_F P_z: the operator of this level, its smoothers and residuals stay in the caller's coordinates
		// (the block smoothers are invariant by this scaling, and P^T A P = P_z^T (D_F A D_F) P_z). The coarse levels are
		// in the coordinates z, where the constants have coordinate 1: they need no rescaling.
		// HarmonicExtensionOrInject converts no cell value into face values (S doesn't depend on the bases of the cells):
		// A_T_T, which it doesn't use, is not rescaled; the rescaling of the cells only enters the couplings of the
		// aggregation (the traces of the blocks of A_T_F, A_F_T).
		const SparseMatrix* levelA     = this->OperatorMatrix;
		const SparseMatrix* levelA_T_T = this->A_T_T;
		const SparseMatrix* levelA_T_F = this->A_T_F;
		const SparseMatrix* levelA_F_F = this->A_F_F;
		const SparseMatrix* levelA_F_T = this->A_F_T;
		SparseMatrix scaledA, scaledA_T_T, scaledA_T_F, scaledA_F_F, scaledA_F_T;
		this->OperatorMatrix = ScaledConstantDoFs(levelA,     FaceInterpOfOne, _faceBlockSize, FaceInterpOfOne, _faceBlockSize, scaledA);
		this->A_T_T          = UsesCellBlocks() ? ScaledConstantDoFs(levelA_T_T, CellInterpOfOne, _cellBlockSize, CellInterpOfOne, _cellBlockSize, scaledA_T_T) : levelA_T_T;
		this->A_T_F          = ScaledConstantDoFs(levelA_T_F, CellInterpOfOne, _cellBlockSize, FaceInterpOfOne, _faceBlockSize, scaledA_T_F);
		this->A_F_F          = ScaledConstantDoFs(levelA_F_F, FaceInterpOfOne, _faceBlockSize, FaceInterpOfOne, _faceBlockSize, scaledA_F_F);
		this->A_F_T          = ScaledConstantDoFs(levelA_F_T, FaceInterpOfOne, _faceBlockSize, CellInterpOfOne, _cellBlockSize, scaledA_F_T);

		CoarsenInPasses(coarseningStgy, faceCoarseningStgy, requestedCoarseningFactor, coarsestPossibleMeshReached);

		this->OperatorMatrix = levelA;
		this->A_T_T = levelA_T_T;
		this->A_T_F = levelA_T_F;
		this->A_F_F = levelA_F_F;
		this->A_F_T = levelA_F_T;
		if (LocalOp && LocalOp->Assembled == &scaledA)
			LocalOp->Assembled = nullptr;
		if (coarsestPossibleMeshReached)
			return;

		// P = D_F P_z: the rows of P, or of the first prolongation of the passes (KeepPassProlongations)
		ScaleConstantRows(_passP.empty() ? Prolongation() : _passP[0], FaceInterpOfOne, _faceBlockSize);
		if (ComputeQ_F)
			ScaleConstantRows(this->Q_F, FaceInterpOfOne, _faceBlockSize);
	}

	//------------------------------------------------------------------------------------------------------------------//
	//                                        On several processes (MPI)                                                //
	//------------------------------------------------------------------------------------------------------------------//

	// CoarsenMesh() on several processes: the flat coarsening passes (CoarsenInDistributedPasses()), with the default
	// options only, after the rescaling of the constants as on one process (the finest level and the p-levels, which have
	// their operator in double).
	void CoarsenMeshDistributed(H_CoarsStgy coarseningStgy, FaceCoarseningStrategy faceCoarseningStgy, double requestedCoarseningFactor, bool& coarsestPossibleMeshReached)
	{
		if (!FlatPassesApply(coarseningStgy, faceCoarseningStgy) || _multigridProlong != UAMGProlongation::ChainedCoarseningProlongations || ComputeCoarseA_F_F || ComputeQ_F)
			Utils::FatalError("UncondensedAMG: on several processes, only the default coarsening runs (pairwise aggregation, interface collapsing, coarsening prolongations 3 to 6 or 10, chained as multigrid prolongation).");

		if (CellInterpOfOne.rows() == 0)
		{
			CoarsenInDistributedPasses(coarseningStgy, requestedCoarseningFactor, coarsestPossibleMeshReached);
			return;
		}

		// The rescaling of CoarsenMesh(): the operator's columns of the ghost faces need their interpolations of 1
		const DistributedMatrix* levelA = this->DistributedOperator;
		const SparseMatrix* levelA_T_T = this->A_T_T;
		const SparseMatrix* levelA_T_F = this->A_T_F;
		const SparseMatrix* levelA_F_T = this->A_F_T;
		Vector ownedFaceInterpOfOne = FaceInterpOfOne.head(FaceMap->NOwned);
		Vector ghostFaceInterpOfOne(levelA->ColMap->NGhosts());
		levelA->ColMap->UpdateGhosts(ownedFaceInterpOfOne.data(), ghostFaceInterpOfOne.data(), 1);
		DistributedMatrix scaledA;
		scaledA.RowMap = levelA->RowMap;
		scaledA.ColMap = levelA->ColMap;
		scaledA.RowBlockSize = levelA->RowBlockSize;
		scaledA.ColBlockSize = levelA->ColBlockSize;
		scaledA.Diag = ScaleConstantDoFs(levelA->Diag, ownedFaceInterpOfOne, _faceBlockSize, ownedFaceInterpOfOne, _faceBlockSize);
		scaledA.Offd = ScaleConstantDoFs(levelA->Offd, ownedFaceInterpOfOne, _faceBlockSize, ghostFaceInterpOfOne, _faceBlockSize);
		SparseMatrix scaledA_T_T, scaledA_T_F, scaledA_F_T;
		this->DistributedOperator = &scaledA;
		this->OperatorMatrix = &scaledA.Diag;
		this->A_T_T = UsesCellBlocks() ? ScaledConstantDoFs(levelA_T_T, CellInterpOfOne, _cellBlockSize, CellInterpOfOne, _cellBlockSize, scaledA_T_T) : levelA_T_T;
		this->A_T_F = ScaledConstantDoFs(levelA_T_F, CellInterpOfOne, _cellBlockSize, FaceInterpOfOne, _faceBlockSize, scaledA_T_F);
		this->A_F_T = ScaledConstantDoFs(levelA_F_T, FaceInterpOfOne, _faceBlockSize, CellInterpOfOne, _cellBlockSize, scaledA_F_T);

		CoarsenInDistributedPasses(coarseningStgy, requestedCoarseningFactor, coarsestPossibleMeshReached);

		this->DistributedOperator = levelA;
		this->OperatorMatrix = &levelA->Diag;
		this->A_T_T = levelA_T_T;
		this->A_T_F = levelA_T_F;
		this->A_F_T = levelA_F_T;
		if (LocalOp->AssembledDistributed == &scaledA)
			LocalOp->AssembledDistributed = nullptr;
		if (coarsestPossibleMeshReached)
			return;

		ScaleConstantRows(DistributedProlongation().Diag, ownedFaceInterpOfOne, _faceBlockSize);
		ScaleConstantRows(DistributedProlongation().Offd, ownedFaceInterpOfOne, _faceBlockSize);
	}

	// CoarsenInFlatPasses() on several processes: each process aggregates its cells (see DistributedPass), the coarse
	// faces between processes are numbered by their owners, the local matrices of the operator are those of the cells
	// of the process (their faces: those of FaceMap). The prolongations of the passes are chained on all the local faces
	// (the faces between processes are kept: their rows are injections, known on both sides), then the rows of the
	// faces of the process make the distributed prolongation of the level.
	void CoarsenInDistributedPasses(H_CoarsStgy coarseningStgy, double requestedCoarseningFactor, bool& coarsestPossibleMeshReached)
	{
		int fbs = _faceBlockSize;
		const SparseMatrix* passA_T_T = UsesCellBlocks() ? this->A_T_T : nullptr; // null with HarmonicExtensionOrInject
		const SparseMatrix* passA_T_F = this->A_T_F;
		const SparseMatrix* passA_F_T = this->A_F_T; // non-symmetric matrix: the rows of the local faces, the cells of the process
		shared_ptr<const IndexMap> passFaceMap = this->FaceMap;
		SparseMatrix A_T_Tc, A_T_Fc, A_F_Tc;
		deque<SparseMatrix> chainedPassP; // the prolongations of the passes, rows of all their local faces (ChainFromCoarseSide())
		double actualCoarseningFactor = 0;
		int nCoarsenings = 0;
		bool allNeighbours = coarseningStgy == H_CoarsStgy::AgglomerationCoarseningByFaceNeighbours || coarseningStgy == H_CoarsStgy::MultipleAgglomerationCoarseningByFaceNeighbours;
		SetupTimes::Scope phase(SetupTimes::Aggregation, this->Number);

		while (!CoarseningCriteriaReached(coarseningStgy, requestedCoarseningFactor, nCoarsenings, actualCoarseningFactor))
		{
			phase.Switch(SetupTimes::Aggregation);
			CoarseningPass pass(_cellBlockSize, fbs, Symmetric, _strongCouplingThreshold);
			pass.CollapseBoundaryFaces = CollapseBoundaryFaces;
			pass.VectorComponents = VectorComponents;
			pass.Build(*passA_T_F, passA_F_T);
			DistributedPass distributed(pass, *passFaceMap);
			distributed.FindRemoteCells();
			Utils::Log() << (allNeighbours ? "\tElement agglomeration" : "\tElement pairwise aggregation") << " (on each process)" << endl;
			if (pass.Aggregate(allNeighbours))
			{
				coarsestPossibleMeshReached = true;
				return;
			}
			distributed.AddRemoteAggregates();
			Utils::Log() << "\tInterface collapsing" << endl;
			if (pass.CollapseInterfaces())
			{
				coarsestPossibleMeshReached = true;
				return;
			}
			distributed.NumberCoarseFaces();

			// Local matrices of the operator, if they don't come from the previous coarsening pass: of the cells of the
			// process, from the rows of its faces (read in place in the operator, those of the other processes fetched).
			// The operator in double: null on the h-levels in single precision, whose local matrices are those of the finer
			// level's last pass.
			phase.Switch(SetupTimes::CoarseOperators);
			const DistributedMatrix* A = this->DistributedOperator;
			if (nCoarsenings == 0 && LocalOp->AssembledDistributed != (A ? (const void*)A : (const void*)this->SingleDistributedOperator))
			{
				DistributedMatrix::RowsWithGhostsView S(*this->DistributedOperator, *passFaceMap, *passFaceMap);
				LocalOp->Current.Decompose(S, pass.CellFaces, pass.FaceCells, fbs, Symmetric);
			}

			SparseMatrix passP, nextA_T_Tc, nextA_T_Fc;
			phase.Switch(SetupTimes::Prolongations);
			pass.ComputeProlongation(_coarseningProlong, _faceProlong, passA_T_T, *passA_T_F, LocalOp->Current, passP, nextA_T_Tc, nextA_T_Fc);
			phase.Switch(SetupTimes::CoarseOperators);
			LocalOp->Next.GalerkinProduct(LocalOp->Current, pass.AggregateCells, pass.AggregateCoarseFaces, pass.NCoarseFaces, pass.FaceRemoved, pass.FaceCoarseFace, passP);
			LocalOp->Current.Swap(LocalOp->Next);
			LocalOp->Assembled = nullptr;
			LocalOp->AssembledDistributed = nullptr;

			// The coarse faces renumbered as in CoarseFaceMap (owned, then ghosts)
			phase.Switch(SetupTimes::Prolongations);
			const vector<BigNumber>& position = distributed.CoarseFacePosition;
			auto renumber = [&position](BigNumber cf) { return position[cf]; };
			assert(passP.cols() == distributed.CoarseFaceMap->NLocal() * fbs && nextA_T_Fc.cols() == passP.cols()); // a permutation
			DistributedMatrix::PermuteColumns(passP, renumber, fbs);
			DistributedMatrix::PermuteColumns(nextA_T_Fc, renumber, fbs);
			for (BigNumber& f : LocalOp->Current.Faces)
				f = position[f];
			// The coarse block A_F_T (non-symmetric matrix), as in CoarsenInFlatPasses(): complete on the aggregates of
			// the process, whose fine faces are all local
			phase.Switch(SetupTimes::CoarseOperators);
			SparseMatrix nextA_F_Tc;
			if (!Symmetric)
				nextA_F_Tc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(SparseMatrixOps::Transpose(passP), *passA_F_T), pass.Q_T());
			phase.Stop();

			chainedPassP.push_back(std::move(passP));

			actualCoarseningFactor = (double)this->FaceMap->GlobalSize / (double)distributed.CoarseFaceMap->GlobalSize;
			Utils::Log() << "\t\tCoarsening factor = " << actualCoarseningFactor << endl;
			if (actualCoarseningFactor >= 10)
				Utils::Warning("The coarsening seems a little too strong...");

			A_T_Tc = std::move(nextA_T_Tc);
			A_T_Fc = std::move(nextA_T_Fc);
			A_F_Tc = std::move(nextA_F_Tc);
			passA_T_T = UsesCellBlocks() ? &A_T_Tc : nullptr;
			passA_T_F = &A_T_Fc;
			passA_F_T = Symmetric ? nullptr : &A_F_Tc;
			passFaceMap = distributed.CoarseFaceMap;
			nCoarsenings++;
		}

		this->A_T_Tc = std::move(A_T_Tc);
		this->A_T_Fc = std::move(A_T_Fc);
		this->A_F_Tc = std::move(A_F_Tc);
		_coarseFaceMap = passFaceMap;
		phase.Switch(SetupTimes::CoarseOperators);
		const Communicator& comm = *_coarseFaceMap->Comm;
		this->CoarseLevelGather = this->RedistributeCoarseLevel ? this->RedistributeCoarseLevel(comm, _coarseFaceMap->GlobalSize * fbs) : nullptr;
		_coarseLevelRedistributed = this->CoarseLevelGather != nullptr;
		if (_coarseLevelRedistributed)
		{
			// The coarse level redistributed onto the targets of the transfer: the local matrices of the coarse cells of
			// their processes, in the global numbering of the coarse faces; its operator assembled from them, on the
			// process 0 as on one process (in precision T, the sums in double), on several targets as on the processes
			// (AssembleOnTargets())
			const GatherOnRootByNodes& gather = *this->CoarseLevelGather;
			LocalOp->Next.GatherOnRoot(LocalOp->Current, *_coarseFaceMap, gather);
			// Its blocks too, what its coarsening there reads (the cells in the same rank order, the faces and the
			// cells numbered globally; A_F_Tc by its transpose, the rows of the cells, whose coefficients are on their
			// owner only); on the other processes, none (the coarse level there: its faces, the layout of its vectors)
			const IndexMap& faces = *_coarseFaceMap;
			IndexMap cells(comm, this->A_T_Fc.rows() / _cellBlockSize);
			auto globalFace = [&faces, fbs](BigNumber j) { return faces.Global(j / fbs) * fbs + j % fbs; };
			GlobalNumber nCoarseCells = cells.GlobalSize;
			if (UsesCellBlocks())
				this->A_T_Tc = GatherRowsOnRoot(gather, this->A_T_Tc, nCoarseCells * _cellBlockSize, [&cells, this](BigNumber j) { return cells.Begin * _cellBlockSize + j; });
			this->A_T_Fc = GatherRowsOnRoot(gather, this->A_T_Fc, faces.GlobalSize * fbs, globalFace);
			if (!Symmetric)
				this->A_F_Tc = SparseMatrixOps::Transpose(GatherRowsOnRoot(gather, SparseMatrixOps::Transpose(this->A_F_Tc), faces.GlobalSize * fbs, globalFace));
			vector<BigNumber> ownedFaces = gather.GatherV(vector<BigNumber>{ faces.NOwned }); // on a target, of each of its processes
			CollectiveCheck(comm, [&]()
			{
				if (!gather.IsRoot())
					return;
				LocalOp->Current.Swap(LocalOp->Next);
				GlobalNumber nFaces = _coarseFaceMap->GlobalSize;
				size_t nValues = LocalOp->Current.ValuesStart[LocalOp->Current.NCells()]; // at least the non-zeros of the operator
				if (nFaces * fbs > numeric_limits<SparseMatrixIndex>::max() || nValues > (size_t)numeric_limits<SparseMatrixIndex>::max())
					Utils::FatalError("The coarse level redistributed onto fewer processes (" + to_string(nFaces * fbs) + " rows, local matrices of " + to_string(nValues) + " coefficients on one of them) exceeds the index type: compile fhhos4 with -DENABLE_64BIT_INDEX=ON.");
				if (gather.Targets().IsDistributed())
				{
					AssembleOnTargets(gather.Targets(), accumulate(ownedFaces.begin(), ownedFaces.end(), (BigNumber)0));
					return;
				}
				this->Ac = LocalOp->Current.template Assemble<T>(nFaces);
				LocalOp->Assembled = &this->Ac;
			});
		}
		else
		{
			// The operator of the level, assembled once (the rows of the coarse faces of other processes added to theirs),
			// in precision T: its local rows in double, freed after the assembly
			{
				SparseMatrix localRows = LocalOp->Current.Assemble(_coarseFaceMap->NLocal());
				_distributedAc = DistributedMatrixOf<T>::AssembleFromLocalRows(_coarseFaceMap, localRows, fbs);
			}
			LocalOp->AssembledDistributed = &_distributedAc;
		}
		// The prolongation: the rows of the faces of the process
		phase.Switch(SetupTimes::Prolongations);
		SparseMatrix P = ChainFromCoarseSide(chainedPassP);
		auto rows = make_shared<const IndexMap>(this->FaceMap->WithoutGhosts());
		DistributedProlongation() = DistributedMatrixOf<T>::FromLocalColumns(rows, _coarseFaceMap, P, fbs, fbs);
	}

	// The coarsening passes of the paper, until the requested coarsening factor is reached
	void CoarsenInPasses(H_CoarsStgy coarseningStgy, FaceCoarseningStrategy faceCoarseningStgy, double requestedCoarseningFactor, bool& coarsestPossibleMeshReached)
	{
		if (FlatPassesApply(coarseningStgy, faceCoarseningStgy))
			CoarsenInFlatPasses(coarseningStgy, requestedCoarseningFactor, coarsestPossibleMeshReached);
		else if constexpr (std::is_same_v<T, double>) // the levels in single precision run the flat passes (MixedPrecisionApplies())
			CoarsenInMeshPasses(coarseningStgy, faceCoarseningStgy, requestedCoarseningFactor, coarsestPossibleMeshReached);
	}

	// The coarsening passes of HybridAlgebraicMesh (the options other than those of the flat passes). In double only.
	void CoarsenInMeshPasses(H_CoarsStgy coarseningStgy, FaceCoarseningStrategy faceCoarseningStgy, double requestedCoarseningFactor, bool& coarsestPossibleMeshReached)
	{
		SparseMatrix *auxP, *auxQ_F, *auxSchur;
		HybridAlgebraicMesh *mesh, *coarseMesh;
		const SparseMatrix* schur = this->OperatorMatrix;
		double actualCoarseningFactor = 0;
		double nCoarsenings = 0;

		HybridAlgebraicMesh initialFineMesh(A_T_T, A_T_F, A_F_F, _cellBlockSize, _faceBlockSize, _strongCouplingThreshold);
		initialFineMesh.A_F_T = A_F_T;
		initialFineMesh.Symmetric = Symmetric;
		mesh = &initialFineMesh;
		bool chained = _multigridProlong == UAMGProlongation::ChainedCoarseningProlongations;
		deque<SparseMatrix> chainedPassP; // chained at the end, as in the flat passes (ChainFromCoarseSide())

		while (!CoarseningCriteriaReached(coarseningStgy, requestedCoarseningFactor, nCoarsenings, actualCoarseningFactor))
		{
			// Coarsening
			std::tie(coarseMesh, auxP, auxQ_F, auxSchur, coarsestPossibleMeshReached) = Coarsen(*mesh, schur, coarseningStgy, faceCoarseningStgy);
			if (coarsestPossibleMeshReached)
			{
				if (chained)
					this->P = ChainFromCoarseSide(chainedPassP); // those of the passes done
				return;
			}

			// Global prolongation operator
			if (chained)
				chainedPassP.push_back(*auxP);
			if (nCoarsenings == 0)
			{
				if (ComputeQ_F)
					this->Q_F = *auxQ_F;
			}
			else
			{
				if (ComputeQ_F)
					this->Q_F = SparseMatrixOps::Multiply(this->Q_F, *auxQ_F);
			}
			delete auxP;
			if (auxQ_F != auxP)
				delete auxQ_F;

			// Global coarsening factor
			double nFine = initialFineMesh.A_T_F->cols();
			double nCoarse = coarseMesh->A_T_F->cols();
			actualCoarseningFactor = nFine / nCoarse;
			Utils::Log() << "\t\tCoarsening factor = " << actualCoarseningFactor << endl;
			if (actualCoarseningFactor >= 10)
				Utils::Warning("The coarsening seems a little too strong...");


			// Prepare next coarsening
			if (nCoarsenings > 0)
			{
				if (_multigridProlong != UAMGProlongation::ChainedCoarseningProlongations)
				{
					// Update global coarsening
					UpdateGlobalCoarsening(initialFineMesh, *mesh);
				}

				// Print aggregates for debugging purposes
				/*UpdateGlobalCoarsening(initialFineMesh, *mesh);
				for (HybridElementAggregate& ce : initialFineMesh.CoarseElements)
				{
					cout << "Aggregate " << ce.Number << ": ";
					for (HybridAlgebraicElement* fe : ce.FineElements)
						cout << fe->Number << " ";
					cout << endl;
				}*/

				// Memory release
				delete mesh->A_T_T;
				delete mesh->A_T_F;
				if (mesh->A_F_F) delete mesh->A_F_F;
				if (mesh->A_F_T) delete mesh->A_F_T;
				delete schur;
				delete mesh;
			}

			mesh = coarseMesh;
			schur = auxSchur;

			nCoarsenings++;
		}

		// Ending...
		if (chained)
		{
			this->P = ChainFromCoarseSide(chainedPassP);
			this->A_T_Tc = std::move(*coarseMesh->A_T_T);
			this->A_T_Fc = std::move(*coarseMesh->A_T_F);
			if (coarseMesh->A_F_F)
				this->A_F_Fc = std::move(*coarseMesh->A_F_F);
			if (coarseMesh->A_F_T)
				this->A_F_Tc = std::move(*coarseMesh->A_F_T);
			if (LocalGalerkinProducts())
			{
				// The operator of the level is only assembled here (for the smoothers and the coarse solver)
				this->Ac = LocalOp->Current.Assemble(this->A_T_Fc.cols() / _faceBlockSize);
				LocalOp->Assembled = &this->Ac;
			}
			else
				this->Ac = std::move(*schur);
		}
		else
		{
			// Multigrid prolongation
			SparseMatrix Q_T = BuildQ_T(initialFineMesh);
			coarseMesh->BuildElementFaces(); // the coarse cells and faces are used by the reconstruction (Theta)
			SparseMatrix* P = BuildProlongation(_multigridProlong, initialFineMesh, this->OperatorMatrix, *coarseMesh, Q_T, &Q_F);
			SetProlongation(P);

			this->A_T_Tc = std::move(*coarseMesh->A_T_T);
			SparseMatrix Pt = SparseMatrixOps::Transpose(this->P);
			this->A_T_Fc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(SparseMatrixOps::Transpose(Q_T), *this->A_T_F), this->P);
			if (!Symmetric)
				this->A_F_Tc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, *this->A_F_T), Q_T);
			if (ComputeCoarseA_F_F)
				this->A_F_Fc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, *this->A_F_F), this->P);
			this->Ac     = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, *this->OperatorMatrix), this->P);
		}
		if (coarseMesh->A_F_T)
			delete coarseMesh->A_F_T;
		delete coarseMesh;
		delete schur;
	}

	void CoarsenInFlatPasses(H_CoarsStgy coarseningStgy, double requestedCoarseningFactor, bool& coarsestPossibleMeshReached)
	{
		_passP.clear();
		// The blocks of the current pass: those of the level, then those computed by the previous pass. The operator in
		// double: null on the h-levels in single precision, whose local matrices are those of the finer level's last pass.
		const SparseMatrix* schur = this->OperatorMatrix;
		const SparseMatrix* passA_T_T = UsesCellBlocks() ? this->A_T_T : nullptr; // null with HarmonicExtensionOrInject
		const SparseMatrix* passA_T_F = this->A_T_F;
		const SparseMatrix* passA_F_T = this->A_F_T;
		const SparseMatrix* passA_F_F = this->A_F_F;
		SparseMatrix A_T_Tc, A_T_Fc, A_F_Tc, A_F_Fc;
		deque<SparseMatrix> chainedPassP; // the prolongations of the passes, chained at the end (ChainFromCoarseSide())
		double actualCoarseningFactor = 0;
		int nCoarsenings = 0;

		// Multigrid prolongation other than the chained coarsening prolongations: built on the fine mesh of the level and
		// the aggregation composed over the passes. Composition: the current aggregate of each fine cell; for each fine
		// face, its current face if it is kept (>= 0), -1 - its aggregate if it is removed. The cells of the fine faces.
		bool chained = _multigridProlong == UAMGProlongation::ChainedCoarseningProlongations;
		UninitializedVector<BigNumber> fineCellAggregate; // the types of CoarseningPass's
		vector<BigNumber> fineFaceState;
		IndexLists fineFaceCells;

		SetupTimes::Scope phase(SetupTimes::Aggregation, this->Number);

		while (!CoarseningCriteriaReached(coarseningStgy, requestedCoarseningFactor, nCoarsenings, actualCoarseningFactor))
		{
			phase.Switch(SetupTimes::Aggregation);
			CoarseningPass pass(_cellBlockSize, _faceBlockSize, Symmetric, _strongCouplingThreshold);
			pass.CollapseBoundaryFaces = CollapseBoundaryFaces;
			pass.VectorComponents = VectorComponents;
			pass.Build(*passA_T_F, passA_F_T);
			bool allNeighbours = coarseningStgy == H_CoarsStgy::AgglomerationCoarseningByFaceNeighbours || coarseningStgy == H_CoarsStgy::MultipleAgglomerationCoarseningByFaceNeighbours;
			Utils::Log() << (allNeighbours ? "\tElement agglomeration" : "\tElement pairwise aggregation") << endl;
			if (pass.Aggregate(allNeighbours))
			{
				coarsestPossibleMeshReached = true;
				_passP.clear(); // no coarser level from these passes
				return;
			}
			Utils::Log() << "\tInterface collapsing" << endl;
			if (pass.CollapseInterfaces())
			{
				coarsestPossibleMeshReached = true;
				_passP.clear(); // no coarser level from these passes
				return;
			}

			// Local matrices of the operator, if they don't come from the previous coarsening pass
			phase.Switch(SetupTimes::CoarseOperators);
			if (nCoarsenings == 0 && LocalOp->Assembled != (schur ? (const void*)schur : (const void*)Op()))
			{
				LocalOp->Current.Decompose(*schur, pass.CellFaces, pass.FaceCells, _faceBlockSize, Symmetric);
				LocalOp->Assembled = schur;
			}

			SparseMatrix passP, nextA_T_Tc, nextA_T_Fc, nextA_F_Tc, nextA_F_Fc;
			phase.Switch(SetupTimes::Prolongations);
			pass.ComputeProlongation(_coarseningProlong, _faceProlong, passA_T_T, *passA_T_F, LocalOp->Current, passP, nextA_T_Tc, nextA_T_Fc);
			phase.Switch(SetupTimes::CoarseOperators);
			LocalOp->Next.GalerkinProduct(LocalOp->Current, pass.AggregateCells, pass.AggregateCoarseFaces, pass.NCoarseFaces, pass.FaceRemoved, pass.FaceCoarseFace, passP);
			LocalOp->Current.Swap(LocalOp->Next);
			LocalOp->Assembled = nullptr;
			// The coarse blocks A_F_T (non-symmetric matrix) and A_F_F (if used), as in Coarsen()
			if (!Symmetric || ComputeCoarseA_F_F)
			{
				SparseMatrix Pt = SparseMatrixOps::Transpose(passP);
				if (!Symmetric)
					nextA_F_Tc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, *passA_F_T), pass.Q_T());
				if (ComputeCoarseA_F_F)
					nextA_F_Fc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, Symmetric ? SparseMatrixOps::FullFromLower(*passA_F_F) : *passA_F_F), passP);
			}

			// Global prolongation operator, and the face prolongation Q_F chained over the passes (if used)
			phase.Switch(SetupTimes::Prolongations);
			if (ComputeQ_F)
			{
				if (nCoarsenings == 0)
					this->Q_F = pass.Q_F(_faceProlong);
				else
					this->Q_F = SparseMatrixOps::Multiply(this->Q_F, pass.Q_F(_faceProlong));
			}
			if (chained)
			{
				if (KeepPassProlongations && _faceBlockSize >= PassProlongationsMinFaceBlockSize)
					_passP.push_back(InPrecision(std::move(passP))); // not chained: see KeepPassProlongations
				else
					chainedPassP.push_back(std::move(passP));
			}
			else
			{
				if (nCoarsenings == 0)
				{
					fineCellAggregate = pass.CellAggregate;
					fineFaceCells = pass.FaceCells;
					fineFaceState.resize(pass.NFaces);
					#pragma omp parallel for
					for (BigNumber f = 0; f < pass.NFaces; ++f)
						fineFaceState[f] = f;
				}
				else
				{
					#pragma omp parallel for
					for (BigNumber e = 0; e < (BigNumber)fineCellAggregate.size(); ++e)
						fineCellAggregate[e] = pass.CellAggregate[fineCellAggregate[e]];
				}
				bool faceOfNoCell = false;
				#pragma omp parallel for reduction(||: faceOfNoCell)
				for (BigNumber f = 0; f < (BigNumber)fineFaceState.size(); ++f)
				{
					BigNumber state = fineFaceState[f];
					if (state < 0) // removed in the cell -1 - state of this pass
						fineFaceState[f] = -1 - pass.CellAggregate[-1 - state];
					else if (pass.FaceRemoved[state])
						fineFaceState[f] = -1 - pass.CellAggregate[pass.FaceCells[state][0]];
					else
					{
						fineFaceState[f] = pass.FaceCoarseFace[state];
						faceOfNoCell = faceOfNoCell || fineFaceState[f] < 0;
					}
				}
				// Its coarse face -1 would read as removed (the prolongations of FaceAggregation need a coarse face)
				if (faceOfNoCell)
					Utils::FatalError("UncondensedAMG: a face belongs to no cell (its columns of A_T_F are zero): only the chained coarsening prolongations (the default multigrid prolongation) leave it out.");
			}

			phase.Stop();
			actualCoarseningFactor = (double)this->A_T_F->cols() / (double)nextA_T_Fc.cols();
			Utils::Log() << "\t\tCoarsening factor = " << actualCoarseningFactor << endl;
			if (actualCoarseningFactor >= 10)
				Utils::Warning("The coarsening seems a little too strong...");

			A_T_Tc = std::move(nextA_T_Tc);
			A_T_Fc = std::move(nextA_T_Fc);
			A_F_Tc = std::move(nextA_F_Tc);
			A_F_Fc = std::move(nextA_F_Fc);
			passA_T_T = UsesCellBlocks() ? &A_T_Tc : nullptr;
			passA_T_F = &A_T_Fc;
			passA_F_T = Symmetric ? nullptr : &A_F_Tc;
			passA_F_F = ComputeCoarseA_F_F ? &A_F_Fc : nullptr;
			nCoarsenings++;
		}

		if (!chained)
		{
			if constexpr (std::is_same_v<T, double>) // the levels in single precision chain the coarsening prolongations
			{
				// Multigrid prolongation, on the fine mesh of the level (as at the end of CoarsenInPasses())
				FaceAggregation faces;
				faces.NCells = fineCellAggregate.size();
				faces.NAggregates = A_T_Tc.rows() / _cellBlockSize;
				faces.IsRemoved.resize(fineFaceState.size());
				faces.RemovedFaceAggregate.resize(fineFaceState.size());
				for (BigNumber f = 0; f < (BigNumber)fineFaceState.size(); ++f)
				{
					faces.IsRemoved[f] = fineFaceState[f] < 0;
					faces.RemovedFaceAggregate[f] = fineFaceState[f] < 0 ? -1 - fineFaceState[f] : -1;
				}
				faces.FaceCells = std::move(fineFaceCells);
				SparseMatrix Q_T(faces.NCells * _cellBlockSize, faces.NAggregates * _cellBlockSize);
				Q_T.resizeNonZeros(faces.NCells * _cellBlockSize);
				for (BigNumber i = 0; i < faces.NCells * _cellBlockSize; ++i)
				{
					Q_T.outerIndexPtr()[i + 1] = i + 1;
					Q_T.innerIndexPtr()[i] = fineCellAggregate[i / _cellBlockSize] * _cellBlockSize + i % _cellBlockSize;
					Q_T.valuePtr()[i] = 1;
				}
				Q_T.outerIndexPtr()[0] = 0;
				HybridAlgebraicMesh coarseMesh(&A_T_Tc, &A_T_Fc, ComputeCoarseA_F_F ? &A_F_Fc : nullptr, _cellBlockSize, _faceBlockSize, _strongCouplingThreshold);
				coarseMesh.Symmetric = Symmetric;
				coarseMesh.A_F_T = Symmetric ? nullptr : &A_F_Tc;
				coarseMesh.BuildElementFaces(); // the coarse cells and faces are used by the reconstruction (Theta)
				phase.Switch(SetupTimes::Prolongations);
				SparseMatrix* P = BuildProlongation(_multigridProlong, faces, *this->A_T_T, *this->A_T_F, this->A_F_F, this->A_F_T, this->OperatorMatrix, coarseMesh, Q_T, &Q_F);
				SetProlongation(P);
				phase.Switch(SetupTimes::CoarseOperators);

				this->A_T_Tc = std::move(A_T_Tc);
				SparseMatrix Pt = SparseMatrixOps::Transpose(this->P);
				this->A_T_Fc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(SparseMatrixOps::Transpose(Q_T), *this->A_T_F), this->P);
				if (!Symmetric)
					this->A_F_Tc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, *this->A_F_T), Q_T);
				if (ComputeCoarseA_F_F)
					this->A_F_Fc = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, *this->A_F_F), this->P);
				this->Ac     = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, *this->OperatorMatrix), this->P);
			}
			return;
		}

		phase.Switch(SetupTimes::Prolongations);
		if (_passP.empty())
			Prolongation() = InPrecision(ChainFromCoarseSide(chainedPassP)); // in double: that of the setup
		this->A_T_Tc = std::move(A_T_Tc);
		this->A_T_Fc = std::move(A_T_Fc);
		if (!Symmetric)
			this->A_F_Tc = std::move(A_F_Tc);
		if (ComputeCoarseA_F_F)
			this->A_F_Fc = std::move(A_F_Fc);
		// The operator of the level is only assembled here (for the smoothers and the coarse solver), in precision T
		phase.Switch(SetupTimes::CoarseOperators);
		this->Ac = LocalOp->Current.template Assemble<T>(this->A_T_Fc.cols() / _faceBlockSize);
		LocalOp->Assembled = &this->Ac;
	}

	// The rows of M of all the processes of the communicator of gather, in rank order, on its process 0, their columns
	// made global by globalColumn(j) (nCols columns in all): the matrix of all of them there (no coefficient summed: its
	// values exact); empty on the others. Collective.
	template <class GlobalColumn>
	static SparseMatrix GatherRowsOnRoot(const GatherOnRootByNodes& gather, const SparseMatrix& M, GlobalNumber nCols, GlobalColumn globalColumn)
	{
		vector<int> rowNonZeros(M.rows());
		vector<GlobalNumber> columns;
		vector<double> values;
		for (BigNumber i = 0; i < M.rows(); i++)
		{
			for (SparseMatrix::InnerIterator it(M, i); it; ++it)
			{
				columns.push_back(globalColumn(it.col()));
				values.push_back(it.value());
				rowNonZeros[i]++;
			}
		}
		vector<int> allRowNonZeros = gather.GatherV(rowNonZeros);
		vector<GlobalNumber> allColumns = gather.GatherV(columns);
		vector<double> allValues = gather.GatherV(values);
		if (!gather.IsRoot())
			return SparseMatrix();
		vector<Eigen::Triplet<double, SparseMatrixIndex>> coefficients;
		coefficients.reserve(allValues.size());
		size_t k = 0;
		for (size_t i = 0; i < allRowNonZeros.size(); i++)
		{
			for (int c = 0; c < allRowNonZeros[i]; c++, k++)
				coefficients.emplace_back((SparseMatrixIndex)i, (SparseMatrixIndex)allColumns[k], allValues[k]);
		}
		SparseMatrix all(allRowNonZeros.size(), nCols);
		all.setFromTriplets(coefficients.begin(), coefficients.end());
		return all;
	}

	// On a target of the coarse level redistributed onto several (Multigrid::RedistributeCoarseLevelsOnFirstNode): the
	// coarse level distributed on them, from the local matrices and the blocks gathered there (their faces and cells in
	// global numbers). Its faces (_redistributedFaceMap): owned, the nOwned of its processes, a range of the global
	// numbering (the targets receive consecutive processes, in rank order: the numbering unchanged); ghosts, the other
	// faces of its cells. The local matrices and the blocks in its local numbers, the operator assembled from the local
	// matrices as on the processes. Collective on the targets.
	void AssembleOnTargets(const Communicator& targets, BigNumber nOwned)
	{
		int fbs = _faceBlockSize;
		IndexMap owned(targets, nOwned);
		vector<GlobalNumber> ghosts;
		for (BigNumber f : LocalOp->Current.Faces)
		{
			if (!owned.IsOwned(f))
				ghosts.push_back(f);
		}
		auto faces = make_shared<const IndexMap>(owned, std::move(ghosts));
		for (BigNumber& f : LocalOp->Current.Faces)
			f = faces->Local(f);
		auto localFace = [&faces](BigNumber f) { return faces->Local(f); };
		BigNumber nLocalFaces = faces->NLocal();
		this->A_T_Fc = DistributedMatrix::RenumberColumns(this->A_T_Fc, localFace, nLocalFaces * fbs, fbs);
		if (!Symmetric)
			this->A_F_Tc = SparseMatrixOps::Transpose(DistributedMatrix::RenumberColumns(SparseMatrixOps::Transpose(this->A_F_Tc), localFace, nLocalFaces * fbs, fbs));
		if (UsesCellBlocks())
		{
			BigNumber nCells = this->A_T_Fc.rows() / _cellBlockSize;
			GlobalNumber firstCell = targets.ExclusiveScan((GlobalNumber)nCells);
			this->A_T_Tc = DistributedMatrix::RenumberColumns(this->A_T_Tc, [firstCell](BigNumber t) { return t - firstCell; }, nCells * _cellBlockSize, _cellBlockSize);
		}
		SparseMatrix localRows = LocalOp->Current.Assemble(nLocalFaces);
		_distributedAc = DistributedMatrixOf<T>::AssembleFromLocalRows(faces, localRows, fbs);
		LocalOp->AssembledDistributed = &_distributedAc;
		_redistributedFaceMap = faces;
	}

	// The product P_1 P_2 ... P_n of the prolongations of the passes, from the coarse side: P_1 (P_2 (... P_n)). Only the
	// last product has the rows of the level's faces, the others those of the coarser passes: fewer operations and
	// smaller temporaries than from the fine side, ((P_1 P_2) ...) P_n, whose products all have the fine rows and grow
	// with the passes (PERFORMANCE.md). The rounding differs from the fine side's. The P_i freed once used. The lists of
	// matrices that grow by push_back() are deques: Eigen's SparseMatrix move constructor is not noexcept, so a vector
	// would copy its matrices at each reallocation.
	static SparseMatrix ChainFromCoarseSide(deque<SparseMatrix>& passP)
	{
		if (passP.empty())
			return SparseMatrix();
		SparseMatrix P = std::move(passP.back());
		for (int i = (int)passP.size() - 2; i >= 0; i--)
		{
			P = SparseMatrixOps::Multiply(passP[i], P);
			passP[i] = SparseMatrix();
		}
		passP.clear();
		return P;
	}

	// The multigrid prolongation of the level, from BuildProlongation(), which returns the face prolongation Q_F itself
	// for FaceProlongation: Q_F is then copied (the coarse level may need it), not moved and deleted
	void SetProlongation(SparseMatrix* P)
	{
		if (P == &this->Q_F)
			this->P = this->Q_F;
		else
		{
			this->P = std::move(*P);
			delete P;
		}
	}

	void UpdateGlobalCoarsening(HybridAlgebraicMesh& initialFineMesh, HybridAlgebraicMesh& currentMesh)
	{
		#pragma omp parallel for
		for (BigNumber aggregNumber = 0; aggregNumber < currentMesh.CoarseElements.size(); ++aggregNumber)
		{
			HybridElementAggregate& aggreg = currentMesh.CoarseElements[aggregNumber];
			RemoveInitialFineFaces(initialFineMesh, aggreg);
			UpdateInitialFineElements(initialFineMesh, aggreg);
		}

		#pragma omp parallel for
		for (BigNumber aggregNumber = 0; aggregNumber < currentMesh.CoarseFaces.size(); ++aggregNumber)
		{
			HybridFaceAggregate& aggreg = currentMesh.CoarseFaces[aggregNumber];
			UpdateRemainingInitialFineFaces(initialFineMesh, aggreg);
		}

		initialFineMesh.CoarseElements = std::move(currentMesh.CoarseElements);
		initialFineMesh.CoarseFaces = std::move(currentMesh.CoarseFaces);
	}

	void UpdateInitialFineElements(HybridAlgebraicMesh& initialFineMesh, HybridElementAggregate& aggreg)
	{
		vector<HybridAlgebraicElement*> fineElements;
		for (HybridAlgebraicElement* ce : aggreg.FineElements)
		{
			HybridElementAggregate& finerAggreg = initialFineMesh.CoarseElements[ce->Number];
			for (HybridAlgebraicElement* fe : finerAggreg.FineElements)
			{
				fineElements.push_back(fe);
				fe->CoarseElement = &aggreg;
			}
		}
		aggreg.FineElements = fineElements;
	}

	void UpdateRemainingInitialFineFaces(HybridAlgebraicMesh& initialFineMesh, HybridFaceAggregate& aggreg)
	{
		vector<HybridAlgebraicFace*> fineFaces;
		for (HybridAlgebraicFace* cf : aggreg.FineFaces)
		{
			HybridFaceAggregate& finerAggreg = initialFineMesh.CoarseFaces[cf->Number];
			for (HybridAlgebraicFace* ff : finerAggreg.FineFaces)
			{
				assert(!ff->IsRemovedOnCoarseMesh);
				fineFaces.push_back(ff);
				ff->CoarseFace = &aggreg;
				ff->CoarseElements = {};
			}
		}
		aggreg.FineFaces = fineFaces;
	}

	void RemoveInitialFineFaces(HybridAlgebraicMesh& initialFineMesh, HybridElementAggregate& aggreg)
	{
		vector<HybridAlgebraicFace*> removedFineFaces;
		for (HybridAlgebraicFace* cf : aggreg.RemovedFineFaces)
		{
			HybridFaceAggregate& finerAggreg = initialFineMesh.CoarseFaces[cf->Number];
			for (HybridAlgebraicFace* ff : finerAggreg.FineFaces)
			{
				assert(!ff->IsRemovedOnCoarseMesh);
				ff->IsRemovedOnCoarseMesh = true;
				ff->CoarseFace = nullptr;
				ff->CoarseElements = { &aggreg };
				removedFineFaces.push_back(ff);
			}
		}
		for (HybridAlgebraicElement* ce : aggreg.FineElements)
		{
			HybridElementAggregate& finerAggreg = initialFineMesh.CoarseElements[ce->Number];
			for (HybridAlgebraicFace* ff : finerAggreg.RemovedFineFaces)
			{
				assert(ff->IsRemovedOnCoarseMesh);
				assert(!ff->CoarseFace);
				ff->CoarseElements = { &aggreg };
				removedFineFaces.push_back(ff);
			}
		}
		aggreg.RemovedFineFaces = removedFineFaces;
	}


	// Returns <coarseMesh, P, Q_F, schurc, coarsestPossibleMeshReached>.
	// With the local Galerkin products, schur is null after the first coarsening pass of the level, and schurc is
	// not assembled (null): the local matrices of the operators are in LocalOp.
	tuple<HybridAlgebraicMesh*, SparseMatrix*, SparseMatrix*, SparseMatrix*, bool> Coarsen(HybridAlgebraicMesh& mesh, const SparseMatrix* schur, H_CoarsStgy elemCoarseningStgy, FaceCoarseningStrategy faceCoarseningStgy)
	{
		bool local = LocalGalerkinProducts();

		//ExportMatrix(A_T_T, "A_T_T", 0);
		//ExportMatrix(A_T_F, "A_T_F", 0);
		//ExportMatrix(A_F_F, "A_F_F", 0);

		bool coarsestPossibleMeshReached = false;

		bool onlyFacesUsed = this->_faceProlong == UAMGFaceProlongation::FaceAggregates && _multigridProlong == UAMGProlongation::FaceProlongation;

		if (!onlyFacesUsed)
		{
			mesh.Build();
			mesh.CollapseBoundaryFaces = CollapseBoundaryFaces;
			mesh.Coarsen(elemCoarseningStgy, faceCoarseningStgy, coarsestPossibleMeshReached);
			if (coarsestPossibleMeshReached)
				return { nullptr, nullptr, nullptr, nullptr, coarsestPossibleMeshReached };
		}

		// Local matrices of the operator, if they don't come from the previous coarsening pass
		if (local && schur && LocalOp->Assembled != schur)
		{
			LocalOp->Current.Decompose(*schur, mesh, _faceBlockSize, Symmetric);
			LocalOp->Assembled = schur;
		}

		// Cell-prolongation operator with only one 1 coefficient per row
		SparseMatrix Q_T = BuildQ_T(mesh);

		// Face-prolongation operator
		SparseMatrix* Q_F;
		if (this->_faceProlong == UAMGFaceProlongation::BoundaryAggregatesInteriorAverage)
		{
			// Face-prolongation operator with only one 1 coefficient per row for kept or aggregated faces, average for removed faces
			Q_F = new SparseMatrix(BuildQ_F(mesh));
		}
		else if (this->_faceProlong == UAMGFaceProlongation::BoundaryAggregatesInteriorZero)
		{
			Q_F = new SparseMatrix(BuildQ_F_0Interior(mesh));
		}
		else if (this->_faceProlong == UAMGFaceProlongation::FaceAggregates)
		{
			AlgebraicMesh skeleton(_faceBlockSize, 0);
			//skeleton.Build(*A_F_F);
			skeleton.Build(*schur);
			skeleton.PairWiseAggregate(coarsestPossibleMeshReached);
			if (coarsestPossibleMeshReached)
				return { nullptr, nullptr, nullptr, nullptr, coarsestPossibleMeshReached };
			Q_F = new SparseMatrix(BuildQ_F_AllAggregated(skeleton));
		}
		else
			Utils::FatalError("Unmanaged -face-prolong");

		// Intermediate coarse operators
		// The products are evaluated from left to right, and the symmetric matrices are given by their lower triangular part
		// (non-symmetric: in full)
		auto full = [this](const SparseMatrix& M) { return Symmetric ? SparseMatrixOps::FullFromLower(M) : M; };
		SparseMatrix Q_Tt = SparseMatrixOps::Transpose(Q_T);
		SparseMatrix Q_Tt_A_T_F = SparseMatrixOps::Multiply(Q_Tt, *mesh.A_T_F);
		SparseMatrix* A_T_Tc = nullptr;
		SparseMatrix* A_T_Fc_tmp = nullptr;
		if (!onlyFacesUsed)
		{
			A_T_Tc     = new SparseMatrix(SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Q_Tt, full(*mesh.A_T_T)), Q_T));
			A_T_Fc_tmp = new SparseMatrix(SparseMatrixOps::Multiply(Q_Tt_A_T_F, *Q_F));
		}

		// The prolongation only uses its matrices and the faces of its elements (reconstruction, Theta())
		HybridAlgebraicMesh auxCoarseMesh(A_T_Tc, A_T_Fc_tmp, nullptr, _cellBlockSize, _faceBlockSize, _strongCouplingThreshold);
		auxCoarseMesh.Symmetric = Symmetric;
		auxCoarseMesh.BuildElementFaces();

		/*ExportMatrix(Q_T, "Q_T", 0);
		ExportMatrix(*Q_F, "Q_F", 0);
		ExportMatrix(*A_T_Tc, "A_T_Tc", 0);
		ExportMatrix(*A_T_Fc_tmp, "A_T_Fc", 0);*/

		// Multigrid prolongation
		SparseMatrix* P = BuildProlongation(this->_coarseningProlong, mesh, schur, auxCoarseMesh, Q_T, Q_F, local ? &LocalOp->Current : nullptr);

		SparseMatrix* A_T_Fc = new SparseMatrix(SparseMatrixOps::Multiply(Q_Tt_A_T_F, *P)); // Kills -prolong 1 or 2 because P is then very dense
		//SparseMatrix* A_T_Fc = A_T_Fc_tmp;

		SparseMatrix Pt; // for A_F_Fc, the global Galerkin product, and A_F_Tc (non-symmetric matrix)
		if (ComputeCoarseA_F_F || !local || !Symmetric)
			Pt = SparseMatrixOps::Transpose(*P);
		SparseMatrix* A_F_Fc = nullptr;
		if (ComputeCoarseA_F_F)
			A_F_Fc = new SparseMatrix(SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, full(*mesh.A_F_F)), *P));
		SparseMatrix* schurc = nullptr;
		if (local)
		{
			LocalOp->Next.GalerkinProduct(LocalOp->Current, mesh, *P);
			LocalOp->Current.Swap(LocalOp->Next);
			LocalOp->Assembled = nullptr;
		}
		else
			schurc = new SparseMatrix(SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, full(*schur)), *P));

		HybridAlgebraicMesh* coarseMesh = new HybridAlgebraicMesh(A_T_Tc, A_T_Fc, A_F_Fc, _cellBlockSize, _faceBlockSize, _strongCouplingThreshold);
		coarseMesh->Symmetric = Symmetric;
		if (!Symmetric)
			coarseMesh->A_F_T = new SparseMatrix(SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pt, *mesh.A_F_T), Q_T));
		
		return { coarseMesh, P, Q_F, schurc, coarsestPossibleMeshReached };
	}



	// The block Jacobi smoothing of the prolongations 4 and 6 uses the rows of the removed faces of the operator, schur,
	// or, if they are given, the local matrices of the operator (schur is then not used).
	SparseMatrix* BuildProlongation(UAMGProlongation prolong, HybridAlgebraicMesh& mesh, const SparseMatrix* schur, HybridAlgebraicMesh& coarseMesh,
									const SparseMatrix& Q_T, SparseMatrix* Q_F, const LocalMatrices* localSchur = nullptr)
	{
		if (prolong == UAMGProlongation::FindInteriorThatReconstructs)
			return BuildProlongationFindInteriorThatReconstructs(mesh, coarseMesh, Q_T, Q_F);
		return BuildProlongation(prolong, FaceAggregation(mesh), *mesh.A_T_T, *mesh.A_T_F, mesh.A_F_F, mesh.A_F_T, schur, coarseMesh, Q_T, Q_F, localSchur);
	}

	// Same, the mesh given by its blocks (A_F_F, A_F_T: null if not given) and the aggregation of its faces, for the
	// prolongations that only need these (all but FindInteriorThatReconstructs)
	SparseMatrix* BuildProlongation(UAMGProlongation prolong, const FaceAggregation& faces, const SparseMatrix& meshA_T_T, const SparseMatrix& meshA_T_F,
	                                const SparseMatrix* meshA_F_F, const SparseMatrix* meshA_F_T, const SparseMatrix* schur, HybridAlgebraicMesh& coarseMesh,
	                                const SparseMatrix& Q_T, SparseMatrix* Q_F, const LocalMatrices* localSchur = nullptr)
	{
		SparseMatrix* P = nullptr;
		if (prolong == UAMGProlongation::ReconstructionTrace) // 1
		{
			// Theta: reconstruction from the coarse faces to the coarse cells
			SparseMatrix Theta = coarseMesh.Theta();
			// Pi: average on both sides of each face
			SparseMatrix Pi = BuildTrace(faces);

			P = new SparseMatrix(SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pi, Q_T), Theta));
		}
		else if (prolong == UAMGProlongation::FaceProlongation) // 3
		{
			// -g 1 -prolong 3 -face-prolong 3 -cs z
			P = Q_F;
		}
		else if (prolong == UAMGProlongation::FaceProlongationAndInteriorSmoothing) // 4
		{
			const vector<bool>& isRemoved = faces.IsRemoved;

			// Smoothing (only the rows of the removed faces are kept)
			BlockJacobi blockJacobi(_faceBlockSize, 2.0 / 3.0);
			SparseMatrix removedRows;
			SetupBlockJacobiOnRemovedFaces(blockJacobi, isRemoved, schur, localSchur, removedRows);
			SparseMatrix J = blockJacobi.IterationMatrix(isRemoved);

			SparseMatrix smoothedQ_F = SparseMatrixOps::Multiply(J, *Q_F);

			P = new SparseMatrix(RemovedOrKeptFaceRows(isRemoved, smoothedQ_F, *Q_F));
		}
		else if (prolong == UAMGProlongation::ReconstructTraceOrInject) // 5
		{
			SparseMatrix Theta = coarseMesh.Theta();   // Reconstruct
			SparseMatrix Pi = BuildCoarseTraceOnFineRemovedFaces(faces); // Trace

			SparseMatrix ReconstructAndTrace = SparseMatrixOps::Multiply(Pi, Theta);

			P = new SparseMatrix(RemovedOrKeptFaceRows(faces.IsRemoved, ReconstructAndTrace, *Q_F));
		}
		else if (prolong == UAMGProlongation::ReconstructSmoothedTraceOrInject) // 6
		{
			const vector<bool>& isRemoved = faces.IsRemoved;

			SparseMatrix Theta = coarseMesh.Theta();   // Reconstruct
			SparseMatrix Pi = BuildCoarseTraceOnFineRemovedFaces(faces); // Trace

			SparseMatrix ReconstructAndTrace = SparseMatrixOps::Multiply(Pi, Theta);

			SparseMatrix ReconstructTraceOrInject = RemovedOrKeptFaceRows(isRemoved, ReconstructAndTrace, *Q_F);

			// Smoothing (only the rows of the removed faces are kept: the matrix J is not assembled for the others)
			BlockJacobi blockJacobi(_faceBlockSize, 2.0/3.0);
			SparseMatrix removedRows;
			SetupBlockJacobiOnRemovedFaces(blockJacobi, isRemoved, schur, localSchur, removedRows);
			SparseMatrix J = blockJacobi.IterationMatrix(isRemoved);

			SparseMatrix ReconstructAndSmoothedTrace = SparseMatrixOps::Multiply(J, ReconstructTraceOrInject);

			P = new SparseMatrix(RemovedOrKeptFaceRows(isRemoved, ReconstructAndSmoothedTrace, *Q_F));
		}
		else if (prolong == UAMGProlongation::HighOrder) // 8
		{
			SparseMatrix Theta = coarseMesh.Theta();
			SparseMatrix Pi = BuildHighOrderTraceOnRemovedFaces(faces, meshA_T_T, meshA_T_F, meshA_F_F, meshA_F_T);

			SparseMatrix ReconstructAndTrace1 = SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(Pi, Q_T), Theta);

			P = new SparseMatrix(RemovedOrKeptFaceRows(faces.IsRemoved, ReconstructAndTrace1, *Q_F));
		}
		else if (prolong == UAMGProlongation::ReconstructionTranspose2Steps) // 9
		{
			Utils::FatalError("The prolongation ReconstructionTranspose2Steps is not implemented.");
			/*SparseMatrix inv_A_T_T1 = Utils::InvertBlockDiagMatrix(A_T_T1, _cellBlockSize);
			// Theta: reconstruction from the coarse faces to the coarse cells
			SparseMatrix Theta1 = -inv_A_T_T1 * A_T_F1;
			// Pi: transpose of Theta
			SparseMatrix inv_A_T_T = Utils::InvertBlockDiagMatrix(*A_T_T, _cellBlockSize);
			SparseMatrix Theta = -inv_A_T_T * *A_T_F;
			SparseMatrix P1 = Theta.transpose() * Q_T1 * Theta1;

			this->inv_A_T_Tc = new SparseMatrix(Utils::InvertBlockDiagMatrix(A_T_Tc, _cellBlockSize));
			SparseMatrix Theta2 = -(*inv_A_T_Tc) * A_T_Fc;
			SparseMatrix P2 = Theta1.transpose() * Q_T2 * Theta2;
			this->P = P1 * P2;*/
		}
		else
			Utils::FatalError("Unmanaged prolongation");

		return P;
	}

	// Prolongation FindInteriorThatReconstructs (7): on the removed faces, the values whose reconstruction in the fine
	// cells best fits (least squares) the reconstruction in their coarse cell
	SparseMatrix* BuildProlongationFindInteriorThatReconstructs(HybridAlgebraicMesh& mesh, HybridAlgebraicMesh& coarseMesh, const SparseMatrix& Q_T, SparseMatrix* Q_F)
	{
		SparseMatrix* P;
		int cbs = _cellBlockSize;
		int fbs = _faceBlockSize;

		ThreadLocalCoeffs coeffs;
		#pragma omp parallel for
		for (BigNumber ceNumber = 0; ceNumber < mesh.CoarseElements.size(); ++ceNumber)
		{
			const HybridElementAggregate& ce = mesh.CoarseElements[ceNumber];

			if (ce.RemovedFineFaces.empty())
				continue;

			// Construction of Theta_Tc
			DenseMatrix A_Tc_Tc = coarseMesh.A_T_T->block(ce.Number, ce.Number, cbs, cbs);

			DenseMatrix A_Tc_F(cbs, ce.CoarseFaces.size()*fbs);
			for (int cfLocalNumber = 0; cfLocalNumber < ce.CoarseFaces.size(); cfLocalNumber++)
			{
				HybridFaceAggregate* cf = ce.CoarseFaces[cfLocalNumber];
				A_Tc_F.block(0, cfLocalNumber*fbs, cbs, fbs) = coarseMesh.A_T_F->block(ce.Number*cbs, cf->Number*fbs, cbs, fbs);
			}
			DenseMatrix Theta_Tc = Symmetric ? DenseMatrix(-A_Tc_Tc.llt().solve(A_Tc_F)) : DenseMatrix(-A_Tc_Tc.partialPivLu().solve(A_Tc_F));

			// Matrix for minimization problem
			DenseMatrix M(ce.FineElements.size()*cbs, ce.RemovedFineFaces.size()*fbs);

			// RHS for minimization problem
			DenseMatrix f = DenseMatrix::Zero(ce.FineElements.size()*cbs, ce.CoarseFaces.size()*fbs);

			for (int feLocalNumber = 0; feLocalNumber < ce.FineElements.size(); ++feLocalNumber)
			{
				HybridAlgebraicElement* fe = ce.FineElements[feLocalNumber];

				// Construction of Theta_Tf
				DenseMatrix A_Tf_Tf = mesh.A_T_T->block(fe->Number, fe->Number, cbs, cbs);
				DenseMatrix A_Tf_F(cbs, fe->Faces.size()*fbs);
				for (int ffLocalNumber = 0; ffLocalNumber < fe->Faces.size(); ffLocalNumber++)
				{
					HybridAlgebraicFace* ff = fe->Faces[ffLocalNumber];
					A_Tf_F.block(0, ffLocalNumber*fbs, cbs, fbs) = mesh.A_T_F->block(fe->Number*cbs, ff->Number*fbs, cbs, fbs);
				}
				DenseMatrix Theta_Tf = Symmetric ? DenseMatrix(-A_Tf_Tf.llt().solve(A_Tf_F)) : DenseMatrix(-A_Tf_Tf.partialPivLu().solve(A_Tf_F));
				//cout << "Theta_Tf = " << endl << Theta_Tf << endl;
				assert((Theta_Tf.array() > 0).all());

				// Construction of Theta_Tf_int (part of Theta_Tf of interior faces)
				//             and Theta_Tf_ext (part of Theta_Tf of exterior faces)
				int nInteriorFaces = 0;
				int nExteriorFaces = 0;
				for (HybridAlgebraicFace* ff : fe->Faces)
				{
					if (ff->IsRemovedOnCoarseMesh)
						nInteriorFaces++;
					else
						nExteriorFaces++;
				}
				DenseMatrix Theta_Tf_int = DenseMatrix::Zero(cbs, ce.RemovedFineFaces.size()*fbs);
				DenseMatrix Theta_Tf_ext = DenseMatrix::Zero(cbs, nExteriorFaces*fbs);
				int localExtFFNumber = 0;
				DenseMatrix Q_F_restrict_partialTc_corestrict_partialTf = DenseMatrix::Zero(nExteriorFaces*fbs, ce.CoarseFaces.size()*fbs);
				for (int ffLocalNumber = 0; ffLocalNumber < fe->Faces.size(); ffLocalNumber++)
				{
					HybridAlgebraicFace* ff = fe->Faces[ffLocalNumber];
					if (ff->IsRemovedOnCoarseMesh)
					{
						int localNumberInCE = ce.LocalRemovedFineFaceNumber(ff);
						Theta_Tf_int.block(0, localNumberInCE*fbs, cbs, fbs) = Theta_Tf.block(0, ffLocalNumber*fbs, cbs, fbs);
						assert(Theta_Tf_int.norm() != 0);
					}
					else
					{
						//int localNumberInCE = ce.LocalFineFaceNumber(ff);
						Theta_Tf_ext.block(0, localExtFFNumber*fbs, cbs, fbs) = Theta_Tf.block(0, ffLocalNumber*fbs, cbs, fbs);

						Q_F_restrict_partialTc_corestrict_partialTf.block(localExtFFNumber*fbs, ce.LocalCoarseFaceNumber(ff->CoarseFace)*fbs, fbs, fbs) = Q_F->block(ff->Number*fbs, ff->CoarseFace->Number*fbs, fbs, fbs);
						localExtFFNumber++;
					}
				}

				// Part of matrix for minimization problem
				M.middleRows(feLocalNumber*cbs, cbs) = Theta_Tf_int;

				// Part of RHS for minimization problem
				DenseMatrix Q_Tc_corestrict_Tf = Q_T.block(fe->Number*cbs, ce.Number*cbs, cbs, cbs);
				DenseMatrix coarseReconstructionThenInjection = Q_Tc_corestrict_Tf * Theta_Tc;
				DenseMatrix faceProlongThenFineReconstruction = Theta_Tf_ext * Q_F_restrict_partialTc_corestrict_partialTf;
				f.middleRows(feLocalNumber*cbs, cbs) = coarseReconstructionThenInjection - faceProlongThenFineReconstruction;
			}

			DenseMatrix x = M.colPivHouseholderQr().solve(f);
			/*if (std::isnan(x.norm()) || std::isinf(x.norm()))
			{
				cout << "M = " << endl << M << endl;
				cout << "f = " << endl << f << endl;
				assert(false);
			}*/
			for (HybridAlgebraicFace* ff : ce.RemovedFineFaces)
			{
				int localNumberInCE = ce.LocalRemovedFineFaceNumber(ff);
				for (int localCoarseFaceNumber = 0; localCoarseFaceNumber < ce.CoarseFaces.size(); ++localCoarseFaceNumber)
				{
					HybridFaceAggregate* cf = ce.CoarseFaces[localCoarseFaceNumber];
					coeffs.Local().Add(ff->Number*fbs, cf->Number*fbs, x.block(localNumberInCE*fbs, localCoarseFaceNumber*fbs, fbs, fbs));
				}
			}
		}

		SparseMatrix InteriorThatReconstruct(Q_F->rows(), Q_F->cols());
		coeffs.Fill(InteriorThatReconstruct);

		P = new SparseMatrix(RemovedOrKeptFaceRows(RemovedFaces(mesh), InteriorThatReconstruct, *Q_F));
		return P;
	}

	// Block Jacobi for the rows of the removed faces only: from the operator schur, or from its local matrices, whose
	// rows of the removed faces are assembled in removedRows (which must live as long as blockJacobi is used)
	void SetupBlockJacobiOnRemovedFaces(BlockJacobi& blockJacobi, const vector<bool>& isRemoved, const SparseMatrix* schur, const LocalMatrices* localSchur, SparseMatrix& removedRows)
	{
		if (localSchur)
		{
			removedRows = localSchur->Assemble(isRemoved.size(), &isRemoved);
			blockJacobi.SetupForIterationMatrix(removedRows, isRemoved);
		}
		else
			blockJacobi.SetupForIterationMatrix(*schur, isRemoved);
	}

	void SetupDiscretizedOperator() override
	{
		/*SparseMatrix inv_A_T_T = Utils::InvertBlockDiagMatrix(*A_T_T, _cellBlockSize);
		SparseMatrix* schur = new SparseMatrix(*A_F_F - (A_T_F->transpose()) * (inv_A_T_T) * (*A_T_F));
		this->OperatorMatrix = schur;*/

		if constexpr (std::is_same_v<T, double>) // the levels in single precision have the Galerkin operator
		{
			UncondensedLevelOf* fine = dynamic_cast<UncondensedLevelOf*>(this->FinerLevel);
			this->OperatorMatrix = new SparseMatrix(SparseMatrixOps::Multiply(SparseMatrixOps::Multiply(SparseMatrixOps::Transpose(fine->Q_F), *(fine->OperatorMatrix)), fine->Q_F));
		}
	}

public:
	void SetupOperatorByBlockExtraction()
	{
		// The finer level may be in another precision (single, above the level of the near null space functions, in
		// double): its blocks and its operator of the setup are in double
		UncondensedLevel* fine = dynamic_cast<UncondensedLevel*>(FinerLevel);
		if (fine->IsDistributed())
		{
			SetupOperatorByBlockExtractionDistributed(*fine);
			return;
		}

		int fineCellBlockSize = fine->CellBlockSize();
		int fineFaceBlockSize = fine->FaceBlockSize();
		auto nElems = fine->A_T_F->rows() / fineCellBlockSize;
		auto nFaces = fine->A_T_F->cols() / fineFaceBlockSize;

		if (FaceNearNullSpace && ComputeCoarseA_F_F)
			Utils::FatalError("UncondensedAMG: the options that need the block A_F_F are not available with near null space functions beyond the constants.");
		_extractedA = ExtractCoarseMatrix(*fine->OperatorMatrix, nFaces, nFaces, fineFaceBlockSize, fineFaceBlockSize, this->_faceBlockSize, this->_faceBlockSize, FaceNearNullSpace, FaceNearNullSpace);
		this->OperatorMatrix = &_extractedA; // in single precision, the operator of the cycle made by OnStartSetup()
		// HarmonicExtensionOrInject: no A_T_T (UsesCellBlocks())
		if (UsesCellBlocks())
			_extractedA_T_T = ExtractCoarseMatrix(*fine->A_T_T, nElems, nElems, fineCellBlockSize, fineCellBlockSize, this->_cellBlockSize, this->_cellBlockSize, CellNearNullSpace, CellNearNullSpace, Symmetric);
		this->A_T_T = UsesCellBlocks() ? &_extractedA_T_T : nullptr;
		_extractedA_T_F = ExtractCoarseMatrix(*fine->A_T_F, nElems, nFaces, fineCellBlockSize, fineFaceBlockSize, this->_cellBlockSize, this->_faceBlockSize, CellNearNullSpace, FaceNearNullSpace);
		this->A_T_F = &_extractedA_T_F;
		if (fine->A_F_T)
		{
			_extractedA_F_T = ExtractCoarseMatrix(*fine->A_F_T, nFaces, nElems, fineFaceBlockSize, fineCellBlockSize, this->_faceBlockSize, this->_cellBlockSize, FaceNearNullSpace, CellNearNullSpace);
			this->A_F_T = &_extractedA_F_T;
		}
		// A_F_F: only for the options that use it (see UncondensedAMG::A_F_FNeeded())
		this->A_F_F = nullptr;
		if (ComputeCoarseA_F_F)
		{
			if (!fine->A_F_F)
				Utils::FatalError("UncondensedAMG: the p-coarsening requires the block A_F_F, which has not been computed on the finer level (see UncondensedAMG::A_F_FNeeded()).");
			_extractedA_F_F = ExtractCoarseMatrix(*fine->A_F_F, nFaces, nFaces, fineFaceBlockSize, fineFaceBlockSize, this->_faceBlockSize, this->_faceBlockSize);
			this->A_F_F = &_extractedA_F_F;
		}
	}

	// On several processes: the same blocks of the rows of the process, the same faces (FaceMap, and the columns of the
	// operator), from those in double of the finer level (the finest level or a p-level, possibly in single precision).
	// The level of the near null space functions also needs them on the ghost faces (the columns of Offd and of A_T_F),
	// from their owners.
	void SetupOperatorByBlockExtractionDistributed(UncondensedLevel& fine)
	{
		if (ComputeCoarseA_F_F)
			Utils::FatalError("UncondensedAMG: on several processes, the p-coarsening runs without the block A_F_F.");
		const DistributedMatrix& fineA = *fine.DistributedOperator;
		int ffbs = fine.FaceBlockSize();
		int fcbs = fine.CellBlockSize();
		BigNumber nElems = fine.A_T_F->rows() / fcbs;
		BigNumber nOwnedFaces = fineA.RowMap->NOwned;
		BigNumber nGhostFaces = fineA.ColMap->NGhosts();
		DenseMatrix operatorGhostFunctions, faceMapFunctions; // the functions on the ghosts of ColMap, on the faces of FaceMap
		const DenseMatrix* ghostFunctions = nullptr;
		const DenseMatrix* localFunctions = nullptr;
		if (FaceNearNullSpace)
		{
			operatorGhostFunctions = GhostFunctions(*fineA.ColMap);
			faceMapFunctions.resize(fine.FaceMap->NLocal() * FaceNearNullSpaceDoFs, FaceNearNullSpace->cols());
			faceMapFunctions.topRows(FaceNearNullSpace->rows()) = *FaceNearNullSpace;
			faceMapFunctions.bottomRows(fine.FaceMap->NGhosts() * FaceNearNullSpaceDoFs) = GhostFunctions(*fine.FaceMap);
			ghostFunctions = &operatorGhostFunctions;
			localFunctions = &faceMapFunctions;
		}
		_extractedOperator.RowMap = fineA.RowMap;
		_extractedOperator.ColMap = fineA.ColMap;
		_extractedOperator.RowBlockSize = _faceBlockSize;
		_extractedOperator.ColBlockSize = _faceBlockSize;
		_extractedOperator.Diag = ExtractCoarseMatrix(fineA.Diag, nOwnedFaces, nOwnedFaces, ffbs, ffbs, _faceBlockSize, _faceBlockSize, FaceNearNullSpace, FaceNearNullSpace);
		_extractedOperator.Offd = ExtractCoarseMatrix(fineA.Offd, nOwnedFaces, nGhostFaces, ffbs, ffbs, _faceBlockSize, _faceBlockSize, FaceNearNullSpace, ghostFunctions);
		this->DistributedOperator = &_extractedOperator;
		this->OperatorMatrix = &_extractedOperator.Diag;
		if constexpr (std::is_same_v<T, float>)
		{
			// Diag in block CSR if UsesBlockCSR() (OnStartSetup()), in CSR otherwise
			_singleExtractedOperator = _extractedOperator.Cast<float>(!UsesBlockCSR());
			this->SingleDistributedOperator = &_singleExtractedOperator;
			if (!UsesBlockCSR())
				this->SingleOperatorMatrix = &_singleExtractedOperator.Diag;
		}
		if (UsesCellBlocks())
			_extractedA_T_T = ExtractCoarseMatrix(*fine.A_T_T, nElems, nElems, fcbs, fcbs, _cellBlockSize, _cellBlockSize, CellNearNullSpace, CellNearNullSpace, Symmetric);
		_extractedA_T_F = ExtractCoarseMatrix(*fine.A_T_F, nElems, fine.FaceMap->NLocal(), fcbs, ffbs, _cellBlockSize, _faceBlockSize, CellNearNullSpace, localFunctions);
		if (fine.A_F_T)
			_extractedA_F_T = ExtractCoarseMatrix(*fine.A_F_T, fine.FaceMap->NLocal(), nElems, ffbs, fcbs, _faceBlockSize, _cellBlockSize, localFunctions, CellNearNullSpace);
		this->A_T_T = UsesCellBlocks() ? &_extractedA_T_T : nullptr;
		this->A_T_F = &_extractedA_T_F;
		this->A_F_F = nullptr;
		this->A_F_T = fine.A_F_T ? &_extractedA_F_T : nullptr;
		this->FaceMap = fine.FaceMap;
	}

	// FaceNearNullSpace on the ghosts of faces, from their owners, one column after the other (collective on the halo)
	DenseMatrix GhostFunctions(const IndexMap& faces) const
	{
		DenseMatrix ghosts(faces.NGhosts() * FaceNearNullSpaceDoFs, FaceNearNullSpace->cols());
		for (Eigen::Index j = 0; j < ghosts.cols(); j++)
			faces.UpdateGhosts(FaceNearNullSpace->col(j).data(), ghosts.col(j).data(), FaceNearNullSpaceDoFs);
		return ghosts;
	}

private:
	// The first coarseBlockRows x coarseBlockCols coefficients of each block (hierarchical bases), without those of
	// absolute value <= NonZeroCoefficients::ZeroThreshold. The rows keep the order of their columns.
	// rowFunctions, colFunctions (both or none; the p-level of the near null space functions): instead, the block (i, j)
	// is B_i^T A_ij B_j, where B_i holds the coefficients of the coarseBlockRows functions on the first DoFs of the
	// block of rows i (the rows of rowFunctions of that block), B_j those of the block of columns j: the Galerkin
	// operator of the prolongation of blocks B. The blocks of a row are ordered by column. diagonalBlocksFromLower: the
	// diagonal blocks of the fine matrix are read from their lower triangular part (A_T_T of a symmetric system).
	static SparseMatrix ExtractCoarseMatrix(const SparseMatrix& fineMatrix, BigNumber nBlockRows, BigNumber nBlockCols, int fineBlockRows, int fineBlockCols, int coarseBlockRows, int coarseBlockCols,
	                                        const DenseMatrix* rowFunctions = nullptr, const DenseMatrix* colFunctions = nullptr, bool diagonalBlocksFromLower = false)
	{
		if (rowFunctions)
		{
			int lowRows = nBlockRows > 0 ? (int)(rowFunctions->rows() / nBlockRows) : 0; // no block (a process without cells, faces or ghosts): nothing read
			int lowCols = nBlockCols > 0 ? (int)(colFunctions->rows() / nBlockCols) : 0;
			assert(rowFunctions->cols() == coarseBlockRows && colFunctions->cols() == coarseBlockCols && lowRows <= fineBlockRows && lowCols <= fineBlockCols);
			return SparseMatrixOps::BuildByRows(nBlockRows * coarseBlockRows, nBlockCols * coarseBlockCols, coarseBlockRows,
				[&](BigNumber firstRow, BigNumber lastRow, SparseMatrixOps::RowChunk& chunk)
			{
				map<BigNumber, DenseMatrix> blocks; // the blocks A_ij of the block of rows i, then B_i^T A_ij B_j
				for (BigNumber i = firstRow / coarseBlockRows; i < lastRow / coarseBlockRows; ++i)
				{
					blocks.clear();
					for (int k = 0; k < lowRows; ++k)
					{
						for (RowMajorSparseMatrix::InnerIterator it(fineMatrix, i*fineBlockRows + k); it; ++it)
						{
							BigNumber j = it.col() / fineBlockCols;
							int l = (int)(it.col() - j * fineBlockCols);
							if (l >= lowCols)
								continue;
							DenseMatrix& block = blocks[j];
							if (block.size() == 0)
								block = DenseMatrix::Zero(lowRows, lowCols);
							block(k, l) = it.value();
						}
					}
					auto B_i = rowFunctions->middleRows(i * lowRows, lowRows);
					for (auto& [j, block] : blocks)
					{
						if (diagonalBlocksFromLower && j == i)
							block = DenseMatrix(block.selfadjointView<Eigen::Lower>());
						block = B_i.transpose() * block * colFunctions->middleRows(j * lowCols, lowCols);
					}
					for (int k = 0; k < coarseBlockRows; ++k)
					{
						for (const auto& [j, block] : blocks)
						{
							for (int l = 0; l < coarseBlockCols; ++l)
							{
								if (abs(block(k, l)) > NonZeroCoefficients::ZeroThreshold)
									chunk.Add(j*coarseBlockCols + l, block(k, l));
							}
						}
						chunk.EndRow();
					}
				}
			});
		}
		return SparseMatrixOps::BuildByRows(nBlockRows * coarseBlockRows, nBlockCols * coarseBlockCols, coarseBlockRows,
			[&](BigNumber firstRow, BigNumber lastRow, SparseMatrixOps::RowChunk& chunk)
		{
			for (BigNumber r = firstRow; r < lastRow; ++r)
			{
				BigNumber i = r / coarseBlockRows;
				int k = r % coarseBlockRows;
				for (RowMajorSparseMatrix::InnerIterator it(fineMatrix, i*fineBlockRows + k); it; ++it)
				{
					auto j = it.col() / fineBlockCols;
					int l = it.col() - j * fineBlockCols;
					if (l < coarseBlockCols && abs(it.value()) > NonZeroCoefficients::ZeroThreshold)
						chunk.Add(j*coarseBlockCols + l, it.value());
				}
				chunk.EndRow();
			}
		});
	}


	// For each face of the mesh, whether it is removed on the coarse mesh (i.e. interior to an aggregate)
	static vector<bool> RemovedFaces(const HybridAlgebraicMesh& mesh)
	{
		vector<bool> isRemoved(mesh.Faces.size());
		for (BigNumber faceNumber = 0; faceNumber < mesh.Faces.size(); ++faceNumber)
			isRemoved[faceNumber] = mesh.Faces[faceNumber].IsRemovedOnCoarseMesh;
		return isRemoved;
	}

	// Prolongation made of the rows of removedFaceRows for the removed faces, and of keptFaceRows for the others.
	// The coefficients of absolute value <= NonZeroCoefficients::ZeroThreshold are dropped.
	SparseMatrix RemovedOrKeptFaceRows(const vector<bool>& isRemoved, const SparseMatrix& removedFaceRows, const SparseMatrix& keptFaceRows)
	{
		return SparseMatrixOps::SelectRows(isRemoved, removedFaceRows, keptFaceRows, _faceBlockSize, NonZeroCoefficients::ZeroThreshold);
	}

	// Cell prolongation Q_T with only one 1 coefficient per row: (3.3a) of the paper. Like Q_F and the traces below, it
	// preserves the constants only if they have the same coordinate in all the bases, a restrictive assumption of the
	// paper that the rescaling of CoarsenMesh() makes hold.
	SparseMatrix BuildQ_T(const HybridAlgebraicMesh& mesh)
	{
		DenseMatrix Id = DenseMatrix::Identity(_cellBlockSize, _cellBlockSize);
		ThreadLocalCoeffs coeffsQ_T;
		#pragma omp parallel for
		for (BigNumber elemNumber = 0; elemNumber < mesh.Elements.size(); ++elemNumber)
		{
			const HybridAlgebraicElement& elem = mesh.Elements[elemNumber];
			coeffsQ_T.Local().Add(elem.Number*_cellBlockSize, elem.CoarseElement->Number*_cellBlockSize, Id);
		}
		SparseMatrix Q_T = SparseMatrix(mesh.Elements.size()*_cellBlockSize, mesh.CoarseElements.size()*_cellBlockSize);
		coeffsQ_T.Fill(Q_T);
		return Q_T;
	}

	// Face prolongation FaceProlongation: (3.3b-c) of the paper (same assumption as BuildQ_T())
	SparseMatrix BuildQ_F(const HybridAlgebraicMesh& mesh)
	{
		bool enableAnisotropyManagement = false;
		DenseMatrix Id = DenseMatrix::Identity(_faceBlockSize, _faceBlockSize);

		ThreadLocalCoeffs coeffs1;
		#pragma omp parallel for
		for (BigNumber faceNumber = 0; faceNumber < mesh.Faces.size(); ++faceNumber)
		{
			const HybridAlgebraicFace* face = &mesh.Faces[faceNumber];
			if (face->IsRemovedOnCoarseMesh && (!ManageAnisotropy || !face->CoarseFace))
			{
				// Take the average value of the coarse element faces
				HybridElementAggregate* elemAggreg = face->Elements[0]->CoarseElement;

				if (enableAnisotropyManagement)
				{
					map<HybridFaceAggregate*, double> couplings;
					double totalCouplings = 0;
					for (HybridFaceAggregate* coarseFace : elemAggreg->CoarseFaces)
					{
						double avgCouplingCoarseFace = 0;
						for (HybridAlgebraicFace* f : coarseFace->FineFaces)
						{
							DenseMatrix couplingBlock = mesh.A_F_F->block(face->Number*_faceBlockSize, f->Number*_faceBlockSize, _faceBlockSize, _faceBlockSize);
							double couplingFineFace = couplingBlock(0, 0);
							avgCouplingCoarseFace += couplingFineFace;
						}
						avgCouplingCoarseFace /= coarseFace->FineFaces.size();
						if (avgCouplingCoarseFace < 0)
						{
							couplings.insert({ coarseFace, avgCouplingCoarseFace });
							totalCouplings += avgCouplingCoarseFace;
						}
					}

					for (auto it = couplings.begin(); it != couplings.end(); it++)
					{
						HybridFaceAggregate* coarseFace = it->first;
						double coupling = it->second;
						coeffs1.Local().Add(face->Number, coarseFace->Number, -coupling / abs(totalCouplings) * Id);
					}
				}
				else
				{
					for (HybridFaceAggregate* coarseFace : elemAggreg->CoarseFaces)
						coeffs1.Local().Add(face->Number*_faceBlockSize, coarseFace->Number*_faceBlockSize, 1.0 / elemAggreg->CoarseFaces.size() * Id);
				}
			}
			else
				coeffs1.Local().Add(face->Number*_faceBlockSize, face->CoarseFace->Number*_faceBlockSize, Id);
		}


		SparseMatrix Q_F = SparseMatrix(mesh.Faces.size()*_faceBlockSize, mesh.CoarseFaces.size()*_faceBlockSize);
		coeffs1.Fill(Q_F);
		return Q_F;
	}

	SparseMatrix BuildQ_F_0Interior(const HybridAlgebraicMesh& mesh)
	{
		DenseMatrix Id = DenseMatrix::Identity(_faceBlockSize, _faceBlockSize);

		ThreadLocalCoeffs coeffs;
		#pragma omp parallel for
		for (BigNumber faceNumber = 0; faceNumber < mesh.Faces.size(); ++faceNumber)
		{
			const HybridAlgebraicFace* face = &mesh.Faces[faceNumber];
			if (!face->IsRemovedOnCoarseMesh)
				coeffs.Local().Add(face->Number*_faceBlockSize, face->CoarseFace->Number*_faceBlockSize, Id);
		}


		SparseMatrix Q_F = SparseMatrix(mesh.Faces.size()*_faceBlockSize, mesh.CoarseFaces.size()*_faceBlockSize);
		coeffs.Fill(Q_F);
		return Q_F;
	}

	SparseMatrix BuildQ_F_AllAggregated(const AlgebraicMesh& skeleton)
	{
		DenseMatrix Id = DenseMatrix::Identity(_faceBlockSize, _faceBlockSize);
		ThreadLocalCoeffs coeffs;
		#pragma omp parallel for
		for (BigNumber elemNumber = 0; elemNumber < skeleton.Elements.size(); ++elemNumber)
		{
			const AlgebraicElement& elem = skeleton.Elements[elemNumber];
			coeffs.Local().Add(elem.Number*_faceBlockSize, elem.CoarseElement->Number*_faceBlockSize, Id);
		}
		SparseMatrix Q_F = SparseMatrix(skeleton.Elements.size()*_faceBlockSize, skeleton.CoarseElements.size()*_faceBlockSize);
		coeffs.Fill(Q_F);
		return Q_F;
	}

	SparseMatrix BuildTrace(const FaceAggregation& faces)
	{
		// Pi: average on both sides of each face. Trace of the constant 1: see BuildCoarseTraceOnFineRemovedFaces().
		DenseMatrix traceOfConstant = DenseMatrix::Zero(_faceBlockSize, _cellBlockSize);
		traceOfConstant(0, 0) = 1;

		BigNumber nFaces = faces.IsRemoved.size();
		ThreadLocalCoeffs coeffsPi;
		#pragma omp parallel for
		for (BigNumber faceNumber = 0; faceNumber < nFaces; ++faceNumber)
		{
			const BigNumber* cells = faces.FaceCells[faceNumber];
			int nCells = faces.FaceCells.Size(faceNumber);
			if (faces.IsRemoved[faceNumber])
				coeffsPi.Local().Add(faceNumber*_faceBlockSize, cells[0]*_cellBlockSize, traceOfConstant);
			else
			{
				assert(nCells > 0);
				for (int q = 0; q < nCells; ++q)
					coeffsPi.Local().Add(faceNumber*_faceBlockSize, cells[q]*_cellBlockSize, 1.0 / nCells*traceOfConstant);
			}
		}
		SparseMatrix Pi = SparseMatrix(nFaces*_faceBlockSize, faces.NCells*_cellBlockSize);
		coeffsPi.Fill(Pi);
		return Pi;
	}

	// Trace Π^f_c of the paper (after (3.7)), from the coarse cells to the fine faces they contain
	SparseMatrix BuildCoarseTraceOnFineRemovedFaces(const FaceAggregation& faces)
	{
		// Restrictive assumption of the paper: the trace of the constant is 1, i.e. the constant has the same coordinate
		// c in the cell and face bases. In general, it is c_F/c_T (geometric trace M_F^-1 M_FT): CoarsenMesh() rescales
		// the matrices so that c = 1 everywhere. Only the constant modes are transferred, one per component (k >= 1 with
		// -hp-cs h: the higher modes of the faces are then only set by the smoothing of the prolongation).
		DenseMatrix traceOfConstant = DenseMatrix::Zero(_faceBlockSize, _cellBlockSize);
		for (int k = 0; k < VectorComponents; ++k)
			traceOfConstant(k, k) = 1;

		BigNumber nFaces = faces.IsRemoved.size();
		ThreadLocalCoeffs coeffsPi;
		#pragma omp parallel for
		for (BigNumber faceNumber = 0; faceNumber < nFaces; ++faceNumber)
		{
			if (faces.IsRemoved[faceNumber])
				coeffsPi.Local().Add(faceNumber*_faceBlockSize, faces.RemovedFaceAggregate[faceNumber]*_cellBlockSize, traceOfConstant);
		}
		SparseMatrix Pi = SparseMatrix(nFaces*_faceBlockSize, faces.NAggregates*_cellBlockSize);
		coeffsPi.Fill(Pi);
		return Pi;
	}

	// Same assumption as BuildCoarseTraceOnFineRemovedFaces()
	SparseMatrix BuildCoarseTraceOnFineFaces(const HybridAlgebraicMesh& mesh)
	{
		DenseMatrix traceOfConstant = DenseMatrix::Zero(_faceBlockSize, _cellBlockSize);
		traceOfConstant(0, 0) = 1;

		ThreadLocalCoeffs coeffsPi;
		#pragma omp parallel for
		for (BigNumber faceNumber = 0; faceNumber < mesh.Faces.size(); ++faceNumber)
		{
			const HybridAlgebraicFace& face = mesh.Faces[faceNumber];
			for (HybridElementAggregate* ce : face.CoarseElements)
				coeffsPi.Local().Add(faceNumber*_faceBlockSize, ce->Number*_cellBlockSize, (1.0 / face.CoarseElements.size())*traceOfConstant);
		}
		SparseMatrix Pi = SparseMatrix(mesh.Faces.size()*_faceBlockSize, mesh.CoarseElements.size()*_cellBlockSize);
		coeffsPi.Fill(Pi);
		return Pi;
	}

	// The mesh given by its blocks (A_F_T: null if the matrix is symmetric) and the aggregation of its faces
	SparseMatrix BuildHighOrderTraceOnRemovedFaces(const FaceAggregation& faces, const SparseMatrix& meshA_T_T, const SparseMatrix& meshA_T_F, const SparseMatrix* meshA_F_F, const SparseMatrix* meshA_F_T)
	{
		BigNumber nFaces = faces.IsRemoved.size();
		ThreadLocalCoeffs coeffsPi;
		#pragma omp parallel for
		for (BigNumber faceNumber = 0; faceNumber < nFaces; ++faceNumber)
		{
			if (faces.IsRemoved[faceNumber])
			{
				BigNumber elemNumber = faces.FaceCells[faceNumber][0];
				DenseMatrix faceMass     = meshA_F_F->block(faceNumber * _faceBlockSize, faceNumber * _faceBlockSize, _faceBlockSize, _faceBlockSize);
				DenseMatrix cellFaceMass = meshA_T_F.block(elemNumber * _cellBlockSize, faceNumber * _faceBlockSize, _cellBlockSize, _faceBlockSize);
				// Non-symmetric matrix: the block A_F_T(face, elem) instead of A_T_F(elem, face)^T
				DenseMatrix faceCellMass = meshA_F_T ? DenseMatrix(meshA_F_T->block(faceNumber * _faceBlockSize, elemNumber * _cellBlockSize, _faceBlockSize, _cellBlockSize)) : DenseMatrix(cellFaceMass.transpose());
				DenseMatrix trace = Symmetric ? DenseMatrix(-faceMass.llt().solve(faceCellMass)) : DenseMatrix(-faceMass.partialPivLu().solve(faceCellMass));
				//DenseMatrix trace = - cellFaceMass.transpose();
				coeffsPi.Local().Add(faceNumber*_faceBlockSize, elemNumber*_cellBlockSize, trace);
			}
		}
		SparseMatrix Pi = SparseMatrix(nFaces*_faceBlockSize, faces.NCells*_cellBlockSize);
		coeffsPi.Fill(Pi);
		return Pi;
	}

	SparseMatrix ReduceSparsity(const SparseMatrix& A, const HybridAlgebraicMesh& mesh)
	{
		ThreadLocalCoeffs coeffs;
		#pragma omp parallel for
		for (BigNumber coarseFaceNumber = 0; coarseFaceNumber < mesh.CoarseFaces.size(); ++coarseFaceNumber)
		{
			const HybridFaceAggregate& cf = mesh.CoarseFaces[coarseFaceNumber];

			for (int k = 0; k < _cellBlockSize; k++)
			{
				// RowMajor --> the following line iterates over the non-zeros of the elemNumber-th row.
				for (SparseMatrix::InnerIterator it(A, coarseFaceNumber*_faceBlockSize + k); it; ++it)
				{
					BigNumber coarseFaceNumber2 = it.col() / _faceBlockSize;
					const HybridFaceAggregate* cf2 = &mesh.CoarseFaces[coarseFaceNumber2];

					bool cf2IsInCf1Stencil = false;
					if (coarseFaceNumber == coarseFaceNumber2)
						cf2IsInCf1Stencil = true;
					else
					{
						for (HybridAlgebraicFace* ff : cf.FineFaces)
						{
							if (ff->IsRemovedOnCoarseMesh)
								continue;
							for (HybridElementAggregate* coarseElement : ff->CoarseElements)
							{
								if (find(coarseElement->CoarseFaces.begin(), coarseElement->CoarseFaces.end(), cf2) != coarseElement->CoarseFaces.end())
								{
									cf2IsInCf1Stencil = true;
									break;
								}
							}
							if (cf2IsInCf1Stencil)
								break;
						}
					}
					if (cf2IsInCf1Stencil)
						coeffs.Local().Add(it.row(), it.col(), it.value());
				}
			}
		}

		SparseMatrix A2(A.rows(), A.cols());
		coeffs.Fill(A2);

		Utils::Log() << "A.nonZeros()=" << A.nonZeros() << ", A2.nonZeros()=" << A2.nonZeros() << endl;

		return A2;
	}

public:
	void OnStartSetup() override
	{
		Utils::Log() << "\t\tk = " << this->PolynomialDegree() << endl;
		// On several processes: the cells and faces of all of them
		GlobalNumber nElements = Communicator::Current().Sum((GlobalNumber)(this->A_T_F->rows() / _cellBlockSize));
		GlobalNumber nFaces = this->NUnknowns() / _faceBlockSize;
		Utils::Log() << "\t\tMesh                : " << nElements << " elements, " << nFaces << " faces";
		if (!this->IsFinestLevel())
		{
			UncondensedLevel* fine = dynamic_cast<UncondensedLevel*>(this->FinerLevel);
			double nFine = fine->NUnknowns();
			double nCoarse = this->NUnknowns();
			Utils::Log() << ", coarsening factor = " << (nFine/nCoarse);
		}
		Utils::Log() << endl;
		SetupTimes::Scope phase(SetupTimes::Smoothers, this->Number); // their sweep order
		SetupDownwindOrder();
		phase.Switch(SetupTimes::CycleMatrices);
		const vector<BigNumber>* permutation = this->BlockPermutation;

		// The levels in single precision on one process, in CSR (in block CSR: below): the operator of the cycle, a copy
		// in float of the operator in double (the finest level: the solver's; a p-level: extracted from the finer one),
		// permuted in the same copy; on an h-level, which has no other, its operator (the finer level's Ac) permuted in
		// place (its coarsening, which read it, is done)
		if constexpr (std::is_same_v<T, float>)
		{
			if (!this->IsDistributed() && !UsesBlockCSR())
			{
				if (this->OperatorMatrix)
				{
					_singleOperator = permutation ? SparseMatrixOps::Permuted<float>(*this->OperatorMatrix, permutation, _faceBlockSize, permutation, _faceBlockSize) : SparseMatrixOps::Cast<float>(*this->OperatorMatrix);
					this->SingleOperatorMatrix = &_singleOperator;
				}
				else if (permutation)
				{
					FloatSparseMatrix& A = dynamic_cast<UncondensedLevelOf<float>&>(*this->FinerLevel).Ac;
					A = SparseMatrixOps::Permuted<float>(A, permutation, _faceBlockSize, permutation, _faceBlockSize);
				}
			}
		}

		// The operator of the cycle in block CSR, from the operator in double (that of the setup), or from the one in
		// single precision on the h-levels in single precision (which have no other); on several processes, their Diag
		if (UsesBlockCSR() && !this->IsCoarsestLevel())
		{
			if (this->OperatorMatrix)
				_blockOperator = BlockSparseMatrix<T>::FromCSR(*this->OperatorMatrix, _faceBlockSize, permutation);
			else
				_blockOperator = BlockSparseMatrix<T>::FromCSR(*this->SingleOperatorMatrix, _faceBlockSize, permutation);
			this->template BlockOperatorOf<T>() = &_blockOperator;
		}

		// Permuted: the rows of the prolongation to an h-level (of the first prolongation of the passes), whose
		// restriction is the transpose (SetupRestriction()); the transfers to a p-level follow it (_pLevelPositions)
		if (permutation && this->CoarserLevel->ComesFrom != CoarseningType::P)
		{
			SparseMatrixOf<T>& P = _passP.empty() ? Prolongation() : _passP[0];
			P = SparseMatrixOps::Permuted<T>(P, permutation, _faceBlockSize, nullptr, 0);
		}
		// The coarse side of the transfers of the finer level, set up before this level's order
		if (!this->IsFinestLevel())
			dynamic_cast<UncondensedLevel&>(*this->FinerLevel).SetCoarserPermutation(permutation);
	}

	// Called by the coarser level once its order is set (OnStartSetup()), with its permutation (Level::BlockPermutation;
	// null: none): the coarse side of the transfers of this level in its numbering. To an h-level: the columns of the
	// prolongation (of the last pass) and the rows of the restriction; to a p-level: the positions of the faces there.
	void SetCoarserPermutation(const vector<BigNumber>* coarserPermutation) override
	{
		if (this->CoarserLevel->ComesFrom == CoarseningType::P)
		{
			_pLevelPositions.clear();
			if (!this->BlockPermutation && !coarserPermutation)
				return;
			vector<BigNumber> coarserPosition = coarserPermutation ? SparseMatrixOps::Positions(*coarserPermutation) : vector<BigNumber>();
			BigNumber nFaces = this->NUnknowns() / _faceBlockSize;
			_pLevelPositions.resize(nFaces);
			for (BigNumber i = 0; i < nFaces; i++)
				_pLevelPositions[i] = coarserPermutation ? coarserPosition[FaceAt(i)] : FaceAt(i);
		}
		else if (coarserPermutation)
		{
			int coarseFaceBlockSize = dynamic_cast<UncondensedLevel&>(*this->CoarserLevel).FaceBlockSize();
			SparseMatrixOf<T>& P = _passP.empty() ? Prolongation() : _passP.back();
			P = SparseMatrixOps::Permuted<T>(P, nullptr, 0, coarserPermutation, coarseFaceBlockSize);
			SparseMatrixOf<T>& R = _passR.empty() ? Restriction() : _passR.back();
			R = SparseMatrixOps::Permuted<T>(R, coarserPermutation, coarseFaceBlockSize, nullptr, 0);
		}
	}

	// The operator of the cycle of this level in block CSR (its faces have several DoFs)
	bool UsesBlockCSR() const
	{
		return BlockCSRStorage && _faceBlockSize > 1;
	}

	// Non-symmetric matrix: the downwind order of the faces, followed by all the sweeps of the smoothers (pre- and
	// post-smoothing) if some couplings are one-sided (convection), the natural order otherwise. From the operator in
	// double, or in single precision on the h-levels in single precision (which have no other).
	void SetupDownwindOrder()
	{
		if (Symmetric || !DownwindOrdering || this->IsCoarsestLevel())
			return;
		BigNumber nOneSided, nCycleBreaks;
		if (this->OperatorMatrix)
			_downwindOrder = DownwindOrder(*this->OperatorMatrix, _faceBlockSize, FaceInterpOfOne, _strongCouplingThreshold, nOneSided, nCycleBreaks);
		else
			_downwindOrder = DownwindOrder(*this->SingleOperatorMatrix, _faceBlockSize, FaceInterpOfOne, _strongCouplingThreshold, nOneSided, nCycleBreaks);
		Utils::Log() << "\t\tDownwind order      : ";
		if (_downwindOrder.empty())
		{
			Utils::Log() << "none (no one-sided coupling): natural order" << endl;
			return;
		}
		Utils::Log() << nOneSided << " one-sided couplings, " << nCycleBreaks << " cycles broken";
		// Not a level gathered on the process 0: its rows are those of the gathered vectors of the finer level, which is
		// distributed (its transfers in their global numbering)
		bool permute = PermuteInDownwindOrder && std::is_same_v<T, float> && !this->IsDistributed() && !this->Redistributed;
		if (permute)
		{
			Utils::Log() << ", the matrices of the cycle permuted in this order" << endl;
			this->BlockPermutation = &_downwindOrder;
			this->BlockPermutationSize = _faceBlockSize;
			this->PreSmoother->SetForwardSweepsOnly();
			this->PostSmoother->SetForwardSweepsOnly();
			return;
		}
		if (PermuteInDownwindOrder)
			Utils::Log() << ", not permuted (" << (this->IsDistributed() ? "on several processes" : this->Redistributed ? "gathered on the process 0" : "in double precision") << ")";
		Utils::Log() << endl;
		this->PreSmoother->SetSweepOrder(&_downwindOrder);
		this->PostSmoother->SetSweepOrder(&_downwindOrder);
	}

	// The face at the position i of this level, in the numbering of the setup (that of the near null space functions),
	// and its position on the coarser p-level
	BigNumber FaceAt(BigNumber i) const
	{
		return this->BlockPermutation ? (*this->BlockPermutation)[i] : i;
	}

	BigNumber PLevelPosition(BigNumber i) const
	{
		return _pLevelPositions.empty() ? i : _pLevelPositions[i];
	}

	void SetupProlongation() override
	{}

	void SetupRestriction() override
	{
		if (this->CoarserLevel->ComesFrom == CoarseningType::P)
		{
			// nothing to do
		}
		else if (this->IsDistributed())
			DistributedProlongation().SetupTransposed();
		else if (!_passP.empty())
		{
			// R = P^T = P_n^T ... P_1^T: the transposes of the prolongations of the passes (R_i = P_i^T, fewer non-zeros
			// than R), applied from the fine side (Restrict()). The intermediate vectors of the transfers: buffers.
			_passR.resize(_passP.size());
			for (size_t i = 0; i < _passP.size(); i++)
				_passR[i] = SparseMatrixOps::Transpose(_passP[i]);
			_transferBuffers.resize(_passP.size());
			for (size_t i = 1; i < _passP.size(); i++)
				Parallel::SetZero(_transferBuffers[i], _passP[i].rows());
		}
		else
			Restriction() = SparseMatrixOps::Transpose(Prolongation());
	}

	string ProlongationInfo() override
	{
		if (_passP.empty())
			return Level::ProlongationInfo();
		BigNumber nnz = 0;
		for (const SparseMatrixOf<T>& P_i : _passP)
			nnz += P_i.nonZeros();
		return "the prolongations of the " + to_string(_passP.size()) + " coarsening passes, size(P_1)=" + to_string(_passP.front().rows()) + "x" + to_string(_passP.front().cols())
			+ ", ..., size(P_" + to_string(_passP.size()) + ")=" + to_string(_passP.back().rows()) + "x" + to_string(_passP.back().cols()) + ", nnz=" + to_string(nnz);
	}

	string RestrictionInfo() override
	{
		if (_passP.empty())
			return Level::RestrictionInfo();
		return "their transposes";
	}

	void ExportTransfers() override
	{
		if (_passP.empty())
		{
			Level::ExportTransfers();
			return;
		}
		if constexpr (std::is_same_v<T, double>) // no export in single precision (Level::Setup())
		{
			for (size_t i = 0; i < _passP.size(); i++)
			{
				this->ExportMatrix(_passP[i], "P" + to_string(i + 1));
				this->ExportMatrix(_passR[i], "R" + to_string(i + 1));
			}
		}
	}

	// The transfers of the vectors of the precision of the level: the restriction in a vector of the caller (its storage
	// reused), x += P e in x directly, or in a new vector
	void RestrictInto(Vector& vectorOnThisLevel, Vector& vectorOnTheCoarserLevel) override
	{
		if constexpr (std::is_same_v<T, double>)
			RestrictIn(vectorOnThisLevel, vectorOnTheCoarserLevel);
		else
			Utils::FatalError("UncondensedAMG: a level in single precision transfers vectors in single precision.");
	}

	void RestrictInto(FloatVector& vectorOnThisLevel, FloatVector& vectorOnTheCoarserLevel) override
	{
		if constexpr (std::is_same_v<T, float>)
			RestrictIn(vectorOnThisLevel, vectorOnTheCoarserLevel);
		else
			Utils::FatalError("UncondensedAMG: a level in double precision transfers vectors in double precision.");
	}

	void ProlongAndAdd(Vector& vectorOnTheCoarserLevel, Vector& x) override
	{
		if constexpr (std::is_same_v<T, double>)
			ProlongAndAddIn(vectorOnTheCoarserLevel, x);
		else
			Utils::FatalError("UncondensedAMG: a level in single precision transfers vectors in single precision.");
	}

	void ProlongAndAdd(FloatVector& vectorOnTheCoarserLevel, FloatVector& x) override
	{
		if constexpr (std::is_same_v<T, float>)
			ProlongAndAddIn(vectorOnTheCoarserLevel, x);
		else
			Utils::FatalError("UncondensedAMG: a level in double precision transfers vectors in double precision.");
	}

	Vector Prolong(Vector& vectorOnTheCoarserLevel) override
	{
		Vector vectorOnThisLevel;
		if constexpr (std::is_same_v<T, double>)
			ProlongIn(vectorOnTheCoarserLevel, vectorOnThisLevel);
		else
			Utils::FatalError("UncondensedAMG: a level in single precision transfers vectors in single precision.");
		return vectorOnThisLevel;
	}

	FloatVector Prolong(FloatVector& vectorOnTheCoarserLevel) override
	{
		FloatVector vectorOnThisLevel;
		if constexpr (std::is_same_v<T, float>)
			ProlongIn(vectorOnTheCoarserLevel, vectorOnThisLevel);
		else
			Utils::FatalError("UncondensedAMG: a level in double precision transfers vectors in double precision.");
		return vectorOnThisLevel;
	}

	Vector Restrict(Vector& vectorOnThisLevel) override
	{
		Vector vectorOnTheCoarserLevel;
		RestrictInto(vectorOnThisLevel, vectorOnTheCoarserLevel);
		return vectorOnTheCoarserLevel;
	}

	FloatVector Restrict(FloatVector& vectorOnThisLevel) override
	{
		FloatVector vectorOnTheCoarserLevel;
		RestrictInto(vectorOnThisLevel, vectorOnTheCoarserLevel);
		return vectorOnTheCoarserLevel;
	}

private:
	void ProlongIn(VectorOf<T>& vectorOnTheCoarserLevel, VectorOf<T>& vectorOnThisLevel)
	{
		if (this->CoarserLevel->ComesFrom == CoarseningType::P)
		{
			// This is possible only if the basis is hierarchical
			UncondensedLevel* coarseLevel = dynamic_cast<UncondensedLevel*>(CoarserLevel); // possibly in another precision
			auto nHigherDegreeUnknowns = this->_faceBlockSize;
			auto nLowerDegreeUnknowns = coarseLevel->FaceBlockSize();
			auto nFaces = vectorOnTheCoarserLevel.rows() / nLowerDegreeUnknowns;
			vectorOnThisLevel.setZero(nFaces * nHigherDegreeUnknowns);
			if (const DenseMatrix* functions = coarseLevel->FaceNearNullSpace)
			{
				// The coarse coefficients are those of the near null space functions, on the first DoFs of each face
				int nFunctionDoFs = coarseLevel->FaceNearNullSpaceDoFs;
				for (BigNumber i = 0; i < nFaces; i++)
					vectorOnThisLevel.segment(i*nHigherDegreeUnknowns, nFunctionDoFs) = functions->middleRows(FaceAt(i)*nFunctionDoFs, nFunctionDoFs).template cast<T>() * vectorOnTheCoarserLevel.segment(PLevelPosition(i)*nLowerDegreeUnknowns, nLowerDegreeUnknowns);
				return;
			}
			for (BigNumber i = 0; i < nFaces; i++)
				vectorOnThisLevel.segment(i*nHigherDegreeUnknowns, nLowerDegreeUnknowns) = vectorOnTheCoarserLevel.segment(PLevelPosition(i)*nLowerDegreeUnknowns, nLowerDegreeUnknowns);
		}
		else if (!_passP.empty())
		{
			// P_1 (P_2 (... P_n e)): e_{i-1} = P_i e_i, from the coarse vector e_n
			const deque<SparseMatrixOf<T>>& passP = _passP;
			vector<VectorOf<T>>& buffers = _transferBuffers;
			const VectorOf<T>* e = &vectorOnTheCoarserLevel;
			for (size_t i = passP.size() - 1; i > 0; i--)
			{
				buffers[i].noalias() = passP[i] * *e;
				e = &buffers[i];
			}
			vectorOnThisLevel.noalias() = passP[0] * *e;
		}
		else if (this->IsDistributed())
			DistributedProlongation().Multiply(vectorOnTheCoarserLevel, nullptr, vectorOnThisLevel);
		else
			vectorOnThisLevel.noalias() = Prolongation() * vectorOnTheCoarserLevel; // as Level::Prolong()
	}

	// x += P e, the product added to x directly: the same sums as ProlongIn() then x += P e, but the sign of a zero (the
	// P-levels face by face, through the product of the face with near null space functions); on several processes,
	// Diag e then Offd e_ghosts added to x (another rounding)
	void ProlongAndAddIn(VectorOf<T>& e, VectorOf<T>& x)
	{
		if (this->CoarserLevel->ComesFrom == CoarseningType::P)
		{
			UncondensedLevel* coarseLevel = dynamic_cast<UncondensedLevel*>(CoarserLevel); // possibly in another precision
			auto nHigherDegreeUnknowns = this->_faceBlockSize;
			auto nLowerDegreeUnknowns = coarseLevel->FaceBlockSize();
			auto nFaces = e.rows() / nLowerDegreeUnknowns;
			if (const DenseMatrix* functions = coarseLevel->FaceNearNullSpace)
			{
				int nFunctionDoFs = coarseLevel->FaceNearNullSpaceDoFs;
				#pragma omp parallel if (nFaces > 20000)
				{
					VectorOf<T> faceValues(nFunctionDoFs);
					#pragma omp for
					for (BigNumber i = 0; i < nFaces; i++)
					{
						faceValues.noalias() = functions->middleRows(FaceAt(i)*nFunctionDoFs, nFunctionDoFs).template cast<T>() * e.segment(PLevelPosition(i)*nLowerDegreeUnknowns, nLowerDegreeUnknowns);
						x.segment(i*nHigherDegreeUnknowns, nFunctionDoFs) += faceValues;
					}
				}
				return;
			}
			#pragma omp parallel for if (nFaces > 20000)
			for (BigNumber i = 0; i < nFaces; i++)
				x.segment(i*nHigherDegreeUnknowns, nLowerDegreeUnknowns) += e.segment(PLevelPosition(i)*nLowerDegreeUnknowns, nLowerDegreeUnknowns);
		}
		else if (!_passP.empty())
		{
			// P_1 (P_2 (... P_n e)): e_{i-1} = P_i e_i, from the coarse vector e_n
			const deque<SparseMatrixOf<T>>& passP = _passP;
			vector<VectorOf<T>>& buffers = _transferBuffers;
			const VectorOf<T>* e_i = &e;
			for (size_t i = passP.size() - 1; i > 0; i--)
			{
				SparseMatrixOps::MultiplyInto(passP[i], *e_i, buffers[i]);
				e_i = &buffers[i];
			}
			SparseMatrixOps::MultiplyInto(passP[0], *e_i, x, true);
		}
		else if (this->IsDistributed())
			DistributedProlongation().MultiplyAdd(e, x);
		else
			SparseMatrixOps::MultiplyInto(Prolongation(), e, x, true);
	}

	void RestrictIn(VectorOf<T>& vectorOnThisLevel, VectorOf<T>& vectorOnTheCoarserLevel)
	{
		if (this->CoarserLevel->ComesFrom == CoarseningType::P)
		{
			// This makes sense only if the basis is hierarchical and orthogonal
			UncondensedLevel* coarseLevel = dynamic_cast<UncondensedLevel*>(CoarserLevel); // possibly in another precision
			auto nHigherDegreeUnknowns = this->_faceBlockSize;
			auto nLowerDegreeUnknowns = coarseLevel->FaceBlockSize();
			auto nFaces = vectorOnThisLevel.rows() / nHigherDegreeUnknowns;
			vectorOnTheCoarserLevel.resize(nFaces * nLowerDegreeUnknowns);
			if (const DenseMatrix* functions = coarseLevel->FaceNearNullSpace)
			{
				// The transpose of the prolongation
				int nFunctionDoFs = coarseLevel->FaceNearNullSpaceDoFs;
				#pragma omp parallel for if (nFaces > 20000)
				for (BigNumber i = 0; i < nFaces; i++)
					vectorOnTheCoarserLevel.segment(PLevelPosition(i)*nLowerDegreeUnknowns, nLowerDegreeUnknowns) = functions->middleRows(FaceAt(i)*nFunctionDoFs, nFunctionDoFs).transpose().template cast<T>() * vectorOnThisLevel.segment(i*nHigherDegreeUnknowns, nFunctionDoFs);
				return;
			}
			#pragma omp parallel for if (nFaces > 20000)
			for (BigNumber i = 0; i < nFaces; i++)
				vectorOnTheCoarserLevel.segment(PLevelPosition(i)*nLowerDegreeUnknowns, nLowerDegreeUnknowns) = vectorOnThisLevel.segment(i*nHigherDegreeUnknowns, nLowerDegreeUnknowns);
		}
		else if (!_passR.empty())
		{
			// R_n (... (R_1 r)): r_i = R_i r_{i-1}, from the vector r_0 of this level
			const deque<SparseMatrixOf<T>>& passR = _passR;
			vector<VectorOf<T>>& buffers = _transferBuffers;
			const VectorOf<T>* r = &vectorOnThisLevel;
			for (size_t i = 0; i + 1 < passR.size(); i++)
			{
				SparseMatrixOps::MultiplyInto(passR[i], *r, buffers[i + 1]);
				r = &buffers[i + 1];
			}
			SparseMatrixOps::MultiplyInto(passR.back(), *r, vectorOnTheCoarserLevel);
		}
		else if (this->IsDistributed())
			DistributedProlongation().MultiplyTransposed(vectorOnThisLevel, vectorOnTheCoarserLevel);
		else
			SparseMatrixOps::MultiplyInto(Restriction(), vectorOnThisLevel, vectorOnTheCoarserLevel); // as Level::Restrict()
	}

public:
	Flops ProlongCost() override
	{
		if (this->CoarserLevel->ComesFrom == CoarseningType::P)
			return 0;
		else if (!_passP.empty())
			return PassesCost(_passP);
		else
			return Level::ProlongCost();
	}

	Flops RestrictCost() override
	{
		if (this->CoarserLevel->ComesFrom == CoarseningType::P)
			return 0;
		else if (!_passR.empty())
			return PassesCost(_passR);
		else
			return Level::RestrictCost();
	}

	static Flops PassesCost(const deque<SparseMatrixOf<T>>& factors)
	{
		Flops cost = 0;
		for (const SparseMatrixOf<T>& M : factors)
			cost += 2 * M.nonZeros();
		return cost;
	}

	void OnEndSetup() override
	{
		if (this->CoarserLevel)
		{
			UncondensedLevelOf* coarse = dynamic_cast<UncondensedLevelOf*>(this->CoarserLevel);
			if (this->CoarserLevel->ComesFrom == CoarseningType::P)
			{
				SetupTimes::Scope phase(SetupTimes::CoarseOperators, this->Number); // of the coarser level
				// The p-level may be in another precision (that of the near null space functions, in double)
				if (auto* inDouble = dynamic_cast<UncondensedLevelOf<double>*>(this->CoarserLevel))
					inDouble->SetupOperatorByBlockExtraction();
				else
					dynamic_cast<UncondensedLevelOf<float>*>(this->CoarserLevel)->SetupOperatorByBlockExtraction();
				// The lower-degree bases start with the same constant function
				UncondensedLevel* pLevel = dynamic_cast<UncondensedLevel*>(this->CoarserLevel);
				pLevel->CellInterpOfOne = this->CellInterpOfOne;
				pLevel->FaceInterpOfOne = this->FaceInterpOfOne;
			}
			else if (this->IsDistributed())
			{
				// Redistributed onto fewer processes: its operator there, of one process or distributed on its faces there;
				// on all the processes, its blocks and its faces (FaceMap: the layout of the coarse vectors of this level,
				// on the processes that don't hold it)
				coarse->Redistributed = _coarseLevelRedistributed;
				if (!_coarseLevelRedistributed || _redistributedFaceMap)
				{
					coarse->template DistributedOperatorOf<T>() = &_distributedAc;
					coarse->Op() = &_distributedAc.Diag;
				}
				else if (this->CoarseLevelGather->IsRoot())
					coarse->Op() = &Ac;
				coarse->A_T_T = UsesCellBlocks() ? &A_T_Tc : nullptr;
				coarse->A_T_F = &A_T_Fc;
				coarse->A_F_F = nullptr;
				coarse->A_F_T = Symmetric ? nullptr : &A_F_Tc;
				coarse->FaceMap = _redistributedFaceMap ? _redistributedFaceMap : _coarseFaceMap;
			}
			else
			{
				coarse->Op() = &Ac;
				coarse->A_T_T = UsesCellBlocks() ? &A_T_Tc : nullptr;
				coarse->A_T_F = &A_T_Fc;
				coarse->A_F_F = ComputeCoarseA_F_F ? &A_F_Fc : nullptr;
				coarse->A_F_T = Symmetric ? nullptr : &A_F_Tc;
			}
		}
	}

	~UncondensedLevelOf()
	{
		if constexpr (std::is_same_v<T, double>) // the operator of SetupDiscretizedOperator()
		{
			if (!this->IsFinestLevel() && !this->UseGalerkinOperator)
				delete OperatorMatrix;
		}
	}
};