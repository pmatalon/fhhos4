#pragma once
#include <functional>
#include "Smoother.h"
#include "SmootherFactory.h"
#include "../Krylov/FlexibleConjugateGradient.h"
#include "../../Utils/ExportModule.h"
#include "../../Utils/PhaseTimes.h"
using namespace std;

class Level
{
public:
	int Number;
	const SparseMatrix* OperatorMatrix = nullptr;
	// On several processes (MPI): the operator distributed by rows (OperatorMatrix is then its block Diag); null on one
	// process
	const DistributedMatrix* DistributedOperator = nullptr;
	// Mixed precision: the operator of a level in single precision (U-AMG, Multigrid::MixedPrecision), whose smoothers
	// and transfers are in single precision; OperatorMatrix is then null, but on the finest level (the matrix of the
	// solver, in double) and on the coarsest one (a copy in double, for the coarse solver). Null otherwise.
	const FloatSparseMatrix* SingleOperatorMatrix = nullptr;
	// The same on several processes: the operator in single precision distributed by rows (SingleOperatorMatrix is then
	// its block Diag), DistributedOperator null but on the finest and coarsest levels
	const DistributedMatrixOf<float>* SingleDistributedOperator = nullptr;
	// The operator of the cycle stored by blocks (block CSR, BlockSparseMatrix), in double or in single precision: the
	// smoothers and the products of the cycle in that precision use it instead of the CSR matrix, which may then be
	// null (single precision). On several processes, the block Diag of the distributed operator (whose Diag may then be
	// empty: single precision). U-AMG: the levels whose faces have several DoFs (UncondensedLevel::BlockCSRStorage).
	// Null otherwise.
	const BlockSparseMatrix<double>* BlockOperator = nullptr;
	const BlockSparseMatrix<float>* SingleBlockOperator = nullptr;
	// A level in single precision whose matrices of the cycle (operator, smoothers, transfers, vectors) are permuted
	// (U-AMG: in the downwind order, UncondensedAMG::PermuteInDownwindOrder): their block I, of BlockPermutationSize
	// rows, is the block (*BlockPermutation)[I] of the level in the numbering of the setup (on the finest level, that of
	// the matrix of the solver, OperatorMatrix). Null otherwise.
	const vector<BigNumber>* BlockPermutation = nullptr;
	int BlockPermutationSize = 1;
	bool OneKCycleIteration = false; // K-cycle: never a second Krylov iteration on this level (Multigrid::KCycleMinimumOperatorReduction)
	bool UseGalerkinOperator = false;
	// Set by Multigrid (RedistributeCoarseLevels) on a level on several processes, before its coarsening: whether its
	// coarse level, of nUnknowns rows (of all the processes of comm, those of this level), is to be redistributed onto
	// fewer processes (Redistributed), and if so the transfer onto them (CoarseLevelGather); null: not redistributed.
	// Null: never.
	function<unique_ptr<GatherOnRootByNodes>(const Communicator& comm, GlobalNumber nUnknowns)> RedistributeCoarseLevel;
	// Its coarse level redistributed: the gathers onto its processes, the targets (the process 0, or processes of its
	// node), and the scatters back, through the first process of each node. Null otherwise.
	unique_ptr<GatherOnRootByNodes> CoarseLevelGather;
	// Redistributed by the finer level onto fewer processes (Multigrid::RedistributeCoarseLevels), the targets of its
	// CoarseLevelGather, in the global numbering of the coarse vectors of the finer level: on the process 0, a level of
	// one process (IsDistributed() false), coarsened further there as on one process if it is too large; on several
	// (Multigrid::RedistributeCoarseLevelsOnFirstNode), a level distributed on them, coarsened further there. No
	// operator on the other processes, whose coarsest level it is.
	bool Redistributed = false;

	// Whether this process holds the level: all of them but one redistributed onto other processes
	bool OnThisProcess() const
	{
		return !this->Redistributed || this->FinerLevel->CoarseLevelGather->IsRoot();
	}
private:
	SparseMatrix _galerkinOperator;

public:
	Smoother* PreSmoother = nullptr;
	Smoother* PostSmoother = nullptr;

	Level* FinerLevel = nullptr;
	Level* CoarserLevel = nullptr;
	CoarseningType ComesFrom = CoarseningType::H;

	bool ExportComponents = false;
	BigNumber SetupComputationalWork = 0;

	//FlexibleConjugateGradient* FCG = nullptr; // used in K-cycle

protected:
	ExportModule Out;
	SparseMatrix R;
	SparseMatrix P;
	FloatSparseMatrix SingleR, SingleP; // a level in single precision (SingleOperatorMatrix): its transfers
	// On several processes: the prolongation, its rows the owned unknowns of this level, its columns those of the coarser
	// level; the restriction is its transpose (MultiplyTransposed()). In single precision: SingleDistributedP.
	DistributedMatrix DistributedP;
	DistributedMatrixOf<float> SingleDistributedP;

public:
	Level(int number)
	{
		this->Number = number;
	}

	bool IsFinestLevel()
	{
		return this->FinerLevel == nullptr;
	}

	bool IsDistributed() const
	{
		return this->DistributedOperator != nullptr || this->SingleDistributedOperator != nullptr;
	}

	bool InSinglePrecision() const
	{
		return this->SingleOperatorMatrix != nullptr || this->SingleBlockOperator != nullptr;
	}

	// The operator, the prolongation and the restriction in precision T (float: a level in single precision)
	template <typename T>
	const SparseMatrixOf<T>*& OperatorOf()
	{
		if constexpr (std::is_same_v<T, float>)
			return this->SingleOperatorMatrix;
		else
			return this->OperatorMatrix;
	}

	template <typename T>
	const BlockSparseMatrix<T>*& BlockOperatorOf()
	{
		if constexpr (std::is_same_v<T, float>)
			return this->SingleBlockOperator;
		else
			return this->BlockOperator;
	}

	template <typename T>
	const DistributedMatrixOf<T>*& DistributedOperatorOf()
	{
		if constexpr (std::is_same_v<T, float>)
			return this->SingleDistributedOperator;
		else
			return this->DistributedOperator;
	}

	template <typename T>
	DistributedMatrixOf<T>& DistributedProlongationOf()
	{
		if constexpr (std::is_same_v<T, float>)
			return this->SingleDistributedP;
		else
			return this->DistributedP;
	}

	template <typename T>
	SparseMatrixOf<T>& ProlongationOf()
	{
		if constexpr (std::is_same_v<T, float>)
			return this->SingleP;
		else
			return this->P;
	}

	template <typename T>
	SparseMatrixOf<T>& RestrictionOf()
	{
		if constexpr (std::is_same_v<T, float>)
			return this->SingleR;
		else
			return this->R;
	}

	// b - A x, A x with the operator (distributed or not, block CSR or not)
	Vector ResidualOf(const Vector& b, const Vector& x) const
	{
		if (this->DistributedOperator)
			return b - this->DistributedOperator->Multiply(x, this->BlockOperator);
		if (this->BlockOperator)
			return b - *this->BlockOperator * x;
		return b - *this->OperatorMatrix * x;
	}

	Vector Apply(const Vector& x) const
	{
		if (this->DistributedOperator)
			return this->DistributedOperator->Multiply(x, this->BlockOperator);
		if (this->BlockOperator)
			return *this->BlockOperator * x;
		return *this->OperatorMatrix * x;
	}

	// A level in single precision
	FloatVector ResidualOf(const FloatVector& b, const FloatVector& x) const
	{
		if (this->SingleDistributedOperator)
			return b - this->SingleDistributedOperator->Multiply(x, this->SingleBlockOperator);
		if (this->SingleBlockOperator)
			return b - *this->SingleBlockOperator * x;
		return b - *this->SingleOperatorMatrix * x;
	}

	FloatVector Apply(const FloatVector& x) const
	{
		if (this->SingleDistributedOperator)
			return this->SingleDistributedOperator->Multiply(x, this->SingleBlockOperator);
		if (this->SingleBlockOperator)
			return *this->SingleBlockOperator * x;
		return *this->SingleOperatorMatrix * x;
	}

	// The same in a vector of the caller, its storage reused if it has the size (the vectors of the cycle, see
	// CycleVectors), in precision T; the arithmetic of ResidualOf() and Apply()
	template <typename T>
	void ResidualInto(const VectorOf<T>& b, const VectorOf<T>& x, VectorOf<T>& r)
	{
		if (DistributedOperatorOf<T>() || BlockOperatorOf<T>())
		{
			ApplyInto(x, r);
			r = b - r;
		}
		else
		{
			r = b;
			r.noalias() -= *OperatorOf<T>() * x; // as Eigen evaluates b - A x
		}
	}

	template <typename T>
	void ApplyInto(const VectorOf<T>& x, VectorOf<T>& Ax)
	{
		if (const DistributedMatrixOf<T>* distributed = DistributedOperatorOf<T>())
			distributed->Multiply(x, BlockOperatorOf<T>(), Ax);
		else if (const BlockSparseMatrix<T>* blocks = BlockOperatorOf<T>())
		{
			Ax.resize(blocks->Rows());
			blocks->Multiply(x.data(), Ax.data());
		}
		else
			SparseMatrixOps::MultiplyInto(*OperatorOf<T>(), x, Ax);
	}

	// The vectors of the cycle on this level (Multigrid::CycleIn()), in precision T, allocated at the setup
	// (AllocateCycleVectors(), written first there by the threads: Parallel::SetZero()): the solve allocates nothing. A
	// large vector (more than 32 MB, glibc's largest reused block) would otherwise be fresh memory at each allocation, its
	// page faults paid together by the threads of the process.
	template <typename T>
	struct CycleVectors
	{
		VectorOf<T> Residual;             // after the pre-smoothing
		VectorOf<T> CoarseResidual;       // its restriction
		VectorOf<T> CoarseCorrection;     // the correction of the coarser level
		VectorOf<T> KrylovC, KrylovV, KrylovD, KrylovW; // the K-cycle's iterations on this level (Multigrid::KrylovForKCycle())
		Vector CoarseResidualInDouble, CoarseCorrectionInDouble; // a level in single precision above one in double
	};

	template <typename T>
	CycleVectors<T>& CycleVectorsOf()
	{
		if constexpr (std::is_same_v<T, float>)
			return _singleCycleVectors;
		else
			return _cycleVectors;
	}

	// The rows of the operator on this process, in precision T, and in that of the level
	template <typename T>
	BigNumber LocalRowsOf()
	{
		if (const BlockSparseMatrix<T>* blocks = BlockOperatorOf<T>())
			return blocks->Rows();
		if (const DistributedMatrixOf<T>* distributed = DistributedOperatorOf<T>())
			return distributed->Diag.rows();
		return OperatorOf<T>()->rows();
	}

	BigNumber LocalRows()
	{
		return InSinglePrecision() ? LocalRowsOf<float>() : LocalRowsOf<double>();
	}

	// At the end of the setup of the multigrid (all the levels set up), in the precision of the level; krylov: the vectors
	// of the K-cycle's iterations on this level
	void AllocateCycleVectors(bool krylov)
	{
		if (InSinglePrecision())
			AllocateCycleVectors<float>(krylov);
		else
			AllocateCycleVectors<double>(krylov);
	}

private:
	template <typename T>
	void AllocateCycleVectors(bool krylov)
	{
		if (IsCoarsestLevel()) // no vectors (nor K-cycle iterations): its solve's are the coarse solver's
			return;
		CycleVectors<T>& vectors = CycleVectorsOf<T>();
		BigNumber n = LocalRowsOf<T>();
		if (krylov)
		{
			Parallel::SetZero(vectors.KrylovC, n);
			Parallel::SetZero(vectors.KrylovV, n);
			Parallel::SetZero(vectors.KrylovD, n);
			Parallel::SetZero(vectors.KrylovW, n);
		}
		Parallel::SetZero(vectors.Residual, n);
		if (CoarserLevel->Redistributed) // redistributed onto fewer processes: rc and ec, the rows of this process, sized by the transfers
			return;
		BigNumber nCoarse = CoarserLevel->LocalRows();
		Parallel::SetZero(vectors.CoarseResidual, nCoarse);
		Parallel::SetZero(vectors.CoarseCorrection, nCoarse);
		if (std::is_same_v<T, float> && !CoarserLevel->IsCoarsestLevel() && !CoarserLevel->InSinglePrecision())
		{
			Parallel::SetZero(vectors.CoarseResidualInDouble, nCoarse);
			Parallel::SetZero(vectors.CoarseCorrectionInDouble, nCoarse);
		}
	}

	CycleVectors<double> _cycleVectors;
	CycleVectors<float> _singleCycleVectors;

public:

	// The number of non-zeros of the operator of the products in precision T, on this process (the cost of the products)
	template <typename T>
	BigNumber LocalOperatorNonZeros()
	{
		const DistributedMatrixOf<T>* distributed = this->template DistributedOperatorOf<T>();
		if (const BlockSparseMatrix<T>* blocks = this->template BlockOperatorOf<T>())
			return blocks->NonZeros() + (distributed ? distributed->Offd.nonZeros() : 0);
		if (distributed)
			return distributed->LocalNonZeros();
		return this->template OperatorOf<T>()->nonZeros();
	}

	// The number of non-zeros of the operator (of all the processes): beyond BigNumber on many processes (2.3e9 at k=1 on
	// 1024, PERFORMANCE.md, 2026-12-31)
	GlobalNumber OperatorNonZeros() const
	{
		if (this->DistributedOperator)
			return this->DistributedOperator->GlobalNonZeros();
		if (this->SingleDistributedOperator)
			return this->SingleDistributedOperator->GlobalNonZeros();
		if (this->OperatorMatrix)
			return this->OperatorMatrix->nonZeros();
		if (this->SingleOperatorMatrix)
			return this->SingleOperatorMatrix->nonZeros();
		if (this->SingleBlockOperator)
			return this->SingleBlockOperator->NonZeros();
		return 0; // a level redistributed onto other processes (Redistributed)
	}

	// The bytes of the values of the operator (of all the processes), in the precision of the level. Not the indices:
	// they depend on the storage (CSR or by blocks), and a system of n components must weigh n^2 times the scalar one.
	double OperatorBytes() const
	{
		return (double)this->OperatorNonZeros() * (this->InSinglePrecision() ? sizeof(float) : sizeof(double));
	}

	string OperatorInfo() const
	{
		string blocks;
		if (this->SingleBlockOperator)
			blocks = "in block CSR (blocks of " + to_string(this->SingleBlockOperator->BlockSize) + ")";
		else if (this->BlockOperator)
			blocks = "in block CSR (blocks of " + to_string(this->BlockOperator->BlockSize) + ")";
		string single = this->InSinglePrecision() ? "in single precision" : "";
		string also = single.empty() ? blocks : (blocks.empty() ? single : single + " " + blocks);
		if (this->IsDistributed())
		{
			auto info = [](const auto& A) { return "size(A)=" + to_string(A.GlobalRows()) + "x" + to_string(A.GlobalCols()) + ", \tnnz(A)=" + to_string(A.GlobalNonZeros()) + " on " + to_string(A.Comm().Size()) + " processes"; };
			if (!this->DistributedOperator) // an h-level in single precision: Diag in CSR
				return info(*this->SingleDistributedOperator) + " (single precision" + (blocks.empty() ? "" : ", " + blocks) + ")";
			return info(*this->DistributedOperator) + (also.empty() ? "" : " (and " + also + ")");
		}
		if (!this->OperatorMatrix && !this->SingleOperatorMatrix)
		{
			const BlockSparseMatrix<float>& A = *this->SingleBlockOperator;
			return "size(A)=" + to_string(A.Rows()) + "x" + to_string(A.Rows()) + ", \tnnz(A)=" + to_string(A.NonZeros()) + " (" + blocks + ", single precision)";
		}
		if (!this->OperatorMatrix)
			return Utils::MatrixInfo(*this->SingleOperatorMatrix, "A") + " (single precision" + (blocks.empty() ? "" : ", " + blocks) + ")";
		return Utils::MatrixInfo(*this->OperatorMatrix, "A") + (also.empty() ? "" : " (and " + also + ")");
	}

	bool IsCoarsestLevel()
	{
		return this->CoarserLevel == nullptr;
	}

	void SetExportModule(const ExportModule& out)
	{
		this->Out = ExportModule(out);
		this->Out.AddFilePrefix("level" + to_string(this->Number));
	}

	void Setup()
	{
		Utils::Log() << "\tSetup level " << this->Number << endl;

		OnStartSetup();

		if (this->IsFinestLevel())
		{
			Utils::Log() << "\t\tFine grid operator  : "; Utils::Log().flush();
			Utils::Log() << OperatorInfo() << endl;
		}
		else
		{
			SetupTimes::Scope phase(SetupTimes::CoarseOperators, this->FinerLevel->Number); // as in the coarsening of the finer level
			if (this->Redistributed) // assembled by the finer level, on its processes only
			{
				if (this->OperatorMatrix || this->SingleOperatorMatrix)
					Utils::Log() << "\t\tGathered operator   : " << OperatorInfo() << (this->IsDistributed() ? "" : ", on the process 0") << endl;
			}
			else
			{
				if (this->UseGalerkinOperator)
				{
					Utils::Log() << "\t\tGalerkin operator   : "; Utils::Log().flush();
					if (!this->OperatorMatrix && !this->SingleOperatorMatrix)
						ComputeGalerkinOperator();
				}
				else
				{
					Utils::Log() << "\t\tDiscretized operator: "; Utils::Log().flush();
					SetupDiscretizedOperator();
				}
				Utils::Log() << OperatorInfo() << endl;
			}
		}

		if (!this->IsCoarsestLevel())
		{
			Utils::Log() << "\t\tProlongation        : "; Utils::Log().flush();
			SetupTimes::Scope phase(SetupTimes::Prolongations, this->Number);
			SetupProlongation();
			phase.Stop();
			Utils::Log() << ProlongationInfo() << endl;

			Utils::Log() << "\t\tRestriction         : "; Utils::Log().flush();
			phase.Switch(SetupTimes::Restrictions);
			SetupRestriction();
			phase.Stop();
			Utils::Log() << RestrictionInfo() << endl;

			Utils::Log() << "\t\tPreSmoothing        : "; Utils::Log().flush();
			phase.Switch(SetupTimes::Smoothers);
			// In single precision first, by blocks first (Diag on several processes)
			if (this->SingleBlockOperator)
				PreSmoother->Setup(*this->SingleBlockOperator, this->SingleDistributedOperator);
			else if (this->SingleDistributedOperator)
				PreSmoother->Setup(*this->SingleDistributedOperator);
			else if (this->SingleOperatorMatrix)
				PreSmoother->Setup(*this->SingleOperatorMatrix);
			else if (this->BlockOperator)
				PreSmoother->Setup(*this->BlockOperator, this->DistributedOperator);
			else if (this->DistributedOperator)
				PreSmoother->Setup(*this->DistributedOperator);
			else
				PreSmoother->Setup(*this->OperatorMatrix);
			if (PreSmoother->Iterations() == 0)
				Utils::Log() << "none" << endl;
			else
				Utils::Log() << PreSmoother->Iterations() << " iteration" << (PreSmoother->Iterations() > 1 ? "s" : "") << " of " << (*PreSmoother) << endl;

			Utils::Log() << "\t\tPostSmoothing       : "; Utils::Log().flush();
			if (this->SingleBlockOperator)
				PostSmoother->Setup(*this->SingleBlockOperator, this->SingleDistributedOperator, *PreSmoother);
			else if (this->SingleDistributedOperator)
				PostSmoother->Setup(*this->SingleDistributedOperator, *PreSmoother);
			else if (this->SingleOperatorMatrix)
				PostSmoother->Setup(*this->SingleOperatorMatrix, *PreSmoother);
			else if (this->BlockOperator)
				PostSmoother->Setup(*this->BlockOperator, this->DistributedOperator, *PreSmoother);
			else if (this->DistributedOperator)
				PostSmoother->Setup(*this->DistributedOperator, *PreSmoother);
			else
				PostSmoother->Setup(*this->OperatorMatrix, *PreSmoother); // reuses the setup of the pre-smoother if they are of the same kind
			if (PostSmoother->Iterations() == 0)
				Utils::Log() << "none" << endl;
			else
				Utils::Log() << PostSmoother->Iterations() << " iteration" << (PostSmoother->Iterations() > 1 ? "s" : "") << " of " << (*PostSmoother) << endl;
		}

		if (ExportComponents && (this->IsDistributed() || this->InSinglePrecision()))
			Utils::FatalError("The export of the multigrid's matrices is not available on several processes nor in single precision.");
		if (ExportComponents)
		{
			this->ExportMatrix(*this->OperatorMatrix, "A");
			
			if (!this->IsCoarsestLevel())
				ExportTransfers();
		}

		//if (FCG)
			//FCG->Setup(A);

		OnEndSetup();
	}

	// The printouts of the setup: the prolongation and the restriction
	virtual string ProlongationInfo()
	{
		if (this->IsDistributed())
			return this->DistributedP.Diag.rows() == 0 && this->SingleDistributedP.Diag.rows() == 0 && this->P.rows() == 0 ? "matrix free" : "distributed";
		if (this->SingleP.rows() > 0)
			return Utils::MatrixInfo(this->SingleP, "P");
		return this->P.rows() == 0 ? "matrix free" : Utils::MatrixInfo(this->P, "P");
	}

	virtual string RestrictionInfo()
	{
		if (this->IsDistributed())
			return this->DistributedP.Diag.rows() == 0 && this->SingleDistributedP.Diag.rows() == 0 && this->R.rows() == 0 ? "matrix free" : "transpose of the prolongation";
		if (this->SingleR.rows() > 0)
			return Utils::MatrixInfo(this->SingleR, "R");
		return this->R.rows() == 0 ? "matrix free" : Utils::MatrixInfo(this->R, "R");
	}

	// The export of the prolongation and the restriction (-export mg)
	virtual void ExportTransfers()
	{
		this->ExportMatrix(P, "P");
		this->ExportMatrix(R, "R");
	}

	void ComputeGalerkinOperator()
	{
		this->_galerkinOperator = FinerLevel->R * *(FinerLevel->OperatorMatrix) * FinerLevel->P;
		this->OperatorMatrix = &this->_galerkinOperator;
	}

	virtual Vector Restrict(Vector& vectorOnThisLevel)
	{
		if (this->IsDistributed())
			return this->DistributedP.MultiplyTransposed(vectorOnThisLevel);
		Vector coarseVector = R * vectorOnThisLevel;
		return coarseVector;
	}

	virtual FloatVector Restrict(FloatVector& vectorOnThisLevel)
	{
		if (this->IsDistributed())
			return this->SingleDistributedP.MultiplyTransposed(vectorOnThisLevel);
		return SingleR * vectorOnThisLevel;
	}

	// The transfers in a vector of the caller, its storage reused if it has the size (the vectors of the cycle); here
	// through Restrict() and Prolong(), whose result is allocated: UncondensedLevel writes in place
	virtual void RestrictInto(Vector& vectorOnThisLevel, Vector& vectorOnTheCoarserLevel)
	{
		vectorOnTheCoarserLevel = Restrict(vectorOnThisLevel);
	}

	virtual void RestrictInto(FloatVector& vectorOnThisLevel, FloatVector& vectorOnTheCoarserLevel)
	{
		vectorOnTheCoarserLevel = Restrict(vectorOnThisLevel);
	}

	// x += P e: here through Prolong(), whose result is allocated; UncondensedLevel adds the product to x directly
	virtual void ProlongAndAdd(Vector& vectorOnTheCoarserLevel, Vector& x)
	{
		x += Prolong(vectorOnTheCoarserLevel);
	}

	virtual void ProlongAndAdd(FloatVector& vectorOnTheCoarserLevel, FloatVector& x)
	{
		x += Prolong(vectorOnTheCoarserLevel);
	}

	virtual Flops RestrictCost()
	{
		if (this->IsDistributed())
			return 2 * (this->DistributedP.LocalNonZeros() + this->SingleDistributedP.LocalNonZeros()); // one of them is empty
		return 2 * (R.nonZeros() + SingleR.nonZeros()); // one of them is empty
	}

	virtual Vector Prolong(Vector& vectorOnTheCoarserLevel)
	{
		if (this->IsDistributed())
			return this->DistributedP * vectorOnTheCoarserLevel;
		Vector vectorOnThisLevel = P * vectorOnTheCoarserLevel;
		return vectorOnThisLevel;
	}

	virtual FloatVector Prolong(FloatVector& vectorOnTheCoarserLevel)
	{
		if (this->IsDistributed())
			return this->SingleDistributedP * vectorOnTheCoarserLevel;
		return SingleP * vectorOnTheCoarserLevel;
	}

	virtual Flops ProlongCost()
	{
		if (this->IsDistributed())
			return 2 * (this->DistributedP.LocalNonZeros() + this->SingleDistributedP.LocalNonZeros()); // one of them is empty
		return 2 * (P.nonZeros() + SingleP.nonZeros()); // one of them is empty
	}

	// Used for full Neumann boundary conditions. Fixes the constant in order to have a well-posed problem.
	virtual void ApplyZeroMeanCondition(Vector& x) {}
	virtual Flops ApplyZeroMeanConditionCost(Vector& x) { return 0; }

	// Used for full Neumann boundary conditions. Ensures solvability (existence of a solution)
	virtual void EnforceCompatibilityCondition(Vector& b) {}
	virtual Flops EnforceCompatibilityConditionCost(Vector& b) { return 0; }

	// Of all the processes on several of them
	virtual GlobalNumber NUnknowns()
	{
		if (this->OperatorMatrix)
			return this->OperatorMatrix->rows();
		else if (this->SingleOperatorMatrix)
			return this->SingleOperatorMatrix->rows();
		else if (this->SingleBlockOperator)
			return this->SingleBlockOperator->Rows();
		else if (!this->IsFinestLevel())
			return this->FinerLevel->P.cols();
		Utils::FatalError("Level::NUnknowns() must be overridden to use this level");
		return 0;
	}

	virtual int PolynomialDegree() = 0;

	virtual int BlockSizeForBlockSmoothers()
	{
		Utils::FatalError("Level::BlockSizeForBlockSmoothers() must be overridden to use this level in a p-multigrid");
		return 0;
	}

	virtual void CoarsenMesh(H_CoarsStgy coarseningStgy, FaceCoarseningStrategy faceCoarseningStgy, FaceCollapsing bdryFaceCollapsing, double coarseningFactor, bool& noCoarserMeshProvided, bool& coarsestPossibleMeshReached)
	{
		Utils::FatalError("Level::CoarsenMesh() must be overridden to use this level in an h-multigrid");
	}

	void ExportVector(const Vector& v, string suffix)
	{
		Out.ExportVector(v, suffix);
	}
	void ExportMatrix(const SparseMatrix& M, string suffix)
	{
		Out.ExportMatrix(M, suffix);
	}

	virtual Smoother* CreateSmoother(SmootherType smoother, int nSmootherIterations, int blockSize, double omega, double l1Theta)
	{
		return SmootherFactory::Create(smoother, nSmootherIterations, blockSize, omega, l1Theta);
	}

	virtual ~Level()
	{
		delete PreSmoother;
		delete PostSmoother;
		if (CoarserLevel)
			delete CoarserLevel;
		//if (FCG)
			//delete FCG;
	}

protected:
	virtual void OnStartSetup() {}
	virtual void OnEndSetup() {}
	virtual void SetupDiscretizedOperator() {}
	virtual void SetupRestriction() {}
	virtual void SetupProlongation() {}
};