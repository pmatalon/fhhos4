#pragma once
#include "../IterativeSolver.h"
#include "../../Utils/SparseMatrixOps.h"
#include "../../Utils/PhaseTimes.h"
#include "../Direct/GatheredOnRoot.h"
#include "SmootherFactory.h"
#include "Level.h"
using namespace std;

class Multigrid : public IterativeSolver
{
protected:
	Level* _fineLevel = nullptr;
	bool _mixedPrecision = false; // the levels in single precision (MixedPrecision, if the subclass supports it)
private:
	bool _automaticNumberOfLevels;
	int _nLevels;
	SparseMatrix _coarseOperator;  // levels in single precision: the coarsest operator in double, for the coarse solver
	DistributedMatrix _coarseDistributedOperator; // the same on several processes
	// MixedPrecisionCycle(): its vectors, allocated at the setup (as Level::CycleVectors)
	Vector _mixedPrecisionResidual;
	FloatVector _singleResidual, _singleCorrection;
	// SolveInto(): the caller's vectors for the residual and A x of the last cycle (ExecuteOneIteration())
	Vector* _residualOutput = nullptr;
	Vector* _AxOutput = nullptr;
public:
	ExportModule Out;
	Solver* CoarseSolver = nullptr;
	CycleType Cycle = CycleType::V;
	int WLoops = 1; // 1 --> V-cycle, >= 2 --> W-cycle 
	KrylovMethod KCycleKrylov = KrylovMethod::FCG; // the iterations of the K-cycle on the coarse levels
	// K-cycle: a level gets a second Krylov iteration only if its operator is at least this many times smaller, in
	// bytes (Level::OperatorBytes()), than the finer level's. Two visits of a level less than twice smaller cost more
	// than the finer level: the work of the cycle is not bounded. 0: no such rule (the papers).
	double KCycleMinimumOperatorReduction = 0;
	// Mixed precision (U-AMG only; otherwise ignored): the matrices of the levels stored and the cycles run in single
	// precision. The operators, transfers and smoothers of the levels in float (the setup in double, its results rounded
	// when stored), the vectors of the cycle in float, its sums and dot products in double, the coarsest solve in double
	// (on a copy of the coarsest operator). Out of the cycle, in double: the matrix of the solver (A x for the outer Krylov method), the residuals
	// (each cycle corrects the residual of the current x: iterative refinement), x. With the options that the single
	// precision doesn't support (see UncondensedAMG::MixedPrecisionApplies()), the levels are in double.
	bool MixedPrecision = false;

	// After the setup: the levels are in single precision (MixedPrecision, applied)
	bool LevelsInSinglePrecision() const
	{
		return _mixedPrecision;
	}
	int MatrixMaxSizeForCoarsestLevel;
	// On several processes, the coarsening also stops at this many rows per process on average (0: no such stop): the
	// aggregation stays within each process, so MatrixMaxSizeForCoarsestLevel may be out of reach on many of them
	int CoarseLevelMinRowsPerProcess = 0;
	// On several processes (U-AMG): the coarsest level, if an h-level, gathered on the process 0 instead of assembled on
	// the processes (Level::Redistributed), and solved there by the coarse solver of one process (Eigen's, or MUMPS on
	// that process alone); at each visit, the restricted residual gathered there and the correction scattered back
	// (CoarseCorrection()). Off: the coarsest level on all the processes, solved by MUMPS (ADR-0021), or gathered on the
	// process 0 by the coarse solver in the reproducible modes (ADR-0024).
	bool RedistributeCoarseLevels = false;
	// With RedistributeCoarseLevels, on several nodes: the coarse level redistributed first onto processes of the node of
	// the process 0, one per node (the groups of GatherOnRootByNodes), if it would still be coarsened on them
	// (CoarseLevelNeeded()), and coarsened further there in distributed passes, all their exchanges within the node, down
	// to the next redistribution, onto the process 0. RedistributionGroupSize: the groups, 0 those of the nodes, otherwise
	// that many consecutive ranks (the tests: several groups on one machine).
	bool RedistributeCoarseLevelsOnFirstNode = false;
	int RedistributionGroupSize = 0;
	bool UseGalerkinOperator = false;
	SmootherType PreSmoother = SmootherType::BlockGaussSeidel;
	SmootherType PostSmoother = SmootherType::BackwardBlockGaussSeidel;
	int PreSmoothingIterations = 1;
	int PostSmoothingIterations = 1;
	int CoarseLevelChangeSmoothingCoeff = 0;
	SmoothingChangeOperator CoarseLevelChangeSmoothingOperator = SmoothingChangeOperator::Add;
	int BlockSizeForBlockSmoothers = -1;
	double RelaxationParameter = 1;
	double L1Theta = 0.5; // the theta of the l1 Gauss-Seidel smoothers (see IterativeSolver::L1Terms())
	HP_CoarsStgy HP_CS = HP_CoarsStgy::H_only;
	H_CoarsStgy H_CS = H_CoarsStgy::StandardCoarsening;
	P_CoarsStgy P_CS = P_CoarsStgy::Minus2;
	FaceCoarseningStrategy FaceCoarseningStgy = FaceCoarseningStrategy::InterfaceCollapsing;
	FaceCollapsing BdryFaceCollapsing = FaceCollapsing::OnlyCollinear;
	double CoarseningFactor = 2;
	int CoarsePolyDegree = 1; // used in p-Multigrid
	int NumberOfMeshes = 0;
	bool ApplyZeroMeanCondition = false;
	bool EnforceCompatibilityCondition = false;
	bool ExportComponents = false;
	bool ExportIterationVectors = false; // the vectors of each step of the cycle, at each iteration (-export mgit)
	bool DoNotCreateLevels = false;

	Timer IntergridTransferTimer;
	Timer CoarseSolverTimer;
	MFlops IntergridTransferCost = 0;
	MFlops CoarseSolverCost = 0;

	Multigrid(int nLevels) : IterativeSolver()
	{
		//this->MultigridType = multigridType;
		//if (multigridType == MGType::h_Multigrid)
		//{
			this->_automaticNumberOfLevels = nLevels <= 0;

			if (this->_automaticNumberOfLevels)
			{
				this->_nLevels = 0;
				this->MatrixMaxSizeForCoarsestLevel = 1000;
			}
			else
			{
				this->_nLevels = nLevels;
				this->MatrixMaxSizeForCoarsestLevel = 0;
			}
		/*}
		else
		{
			this->_automaticNumberOfLevels = true;
			this->_nLevels = 0;
			this->MatrixMaxSizeForCoarsestLevel = 0;
		}*/
	}

	bool CanOptimizeResidualComputation() override
	{
		return this->_nLevels > 1 && this->_fineLevel->PostSmoother->CanOptimizeResidualComputation();
	}

protected:
	Multigrid() {};

public:
	int NumberOfLevels()
	{
		return _nLevels;
	}

	// After the setup: the finest level, then its CoarserLevel... (the tests)
	Level* FineLevel() const
	{
		return _fineLevel;
	}

	void Setup(const SparseMatrix& A) override
	{
		IterativeSolver::Setup(A);

		if (DoNotCreateLevels)
			return;

		SetupLevels(A, nullptr);
	}

	// On several processes: the levels distributed by rows (see Level::DistributedOperator)
	void Setup(const DistributedMatrix& A) override
	{
		SetDistributedMatrix(A);
		SetupLevels(A.Diag, &A);
	}

private:
	// The levels of the fine operator A, distributed (distributedA, A being its block Diag) or not (null)
	void SetupLevels(const SparseMatrix& A, const DistributedMatrix* distributedA)
	{
		Utils::Log() << "Setup..." << endl;

		if (!this->_fineLevel)
			this->_fineLevel = this->CreateFineLevel();

		this->_fineLevel->OperatorMatrix = &A;
		this->_fineLevel->DistributedOperator = distributedA;
		this->_fineLevel->PreSmoother = this->_fineLevel->CreateSmoother(PreSmoother, PreSmoothingIterations, BlockSizeForBlockSmoothers, RelaxationParameter, L1Theta);
		this->_fineLevel->PostSmoother = this->_fineLevel->CreateSmoother(PostSmoother, PostSmoothingIterations, BlockSizeForBlockSmoothers, RelaxationParameter, L1Theta);
		this->_fineLevel->ExportComponents = ExportComponents;
		this->_fineLevel->SetExportModule(this->Out);

		Level* currentLevel = this->_fineLevel;
		bool noCoarserMeshProvided = false;
		bool coarsestPossibleMeshReached = false;
		int levelNumber = 0;
		int numberOfMeshes = 1;
		double operatorComplexity = 0;
		double fineNNZ = (double)this->_fineLevel->OperatorNonZeros();
		double gridComplexity = 0;
		double fineNUnknowns = (double)this->_fineLevel->NUnknowns();

		// Type of coarsening that must be performed
		CoarseningType coarseningType = FirstCoarseningType();
		bool redistribute = this->RedistributeCoarseLevels && distributedA && distributedA->Comm().IsDistributed();


		// Creation of the coarse levels, until one redistributed onto fewer processes (Level::Redistributed): its coarser
		// levels below
		auto createCoarseLevels = [&]()
		{
			while (CoarseLevelNeeded(currentLevel, levelNumber))
			{
				coarseningType = ChangeCoarseningType(currentLevel, coarseningType);

				// Mesh coarsening if needed
				if (coarseningType == CoarseningType::H || coarseningType == CoarseningType::HP)
				{
					if (this->NumberOfMeshes == 0 || numberOfMeshes < this->NumberOfMeshes)
					{
						// The coarse level redistributed if it is the coarsest on the processes of this level, by the rule of
						// this loop: the same decision on all of them (the size of the coarse level is that of all of them).
						// Onto the process 0, or first onto the processes of its node (RedistributeCoarseLevelsOnFirstNode) if
						// it would still be coarsened on them.
						currentLevel->RedistributeCoarseLevel = nullptr;
						if (redistribute)
						{
							currentLevel->RedistributeCoarseLevel = [this, levelNumber, degree = currentLevel->PolynomialDegree()](const Communicator& comm, GlobalNumber nUnknowns) -> unique_ptr<GatherOnRootByNodes>
							{
								if (CoarseLevelNeeded(nUnknowns, degree, levelNumber + 1, comm.Size()))
									return nullptr;
								function<bool(int)> ontoTargets;
								if (this->RedistributeCoarseLevelsOnFirstNode)
									ontoTargets = [this, nUnknowns, degree, levelNumber](int nTargets) { return CoarseLevelNeeded(nUnknowns, degree, levelNumber + 1, nTargets); };
								return make_unique<GatherOnRootByNodes>(comm, this->RedistributionGroupSize, ontoTargets);
							};
						}
						// Mesh coarsening
						currentLevel->CoarsenMesh(this->H_CS, this->FaceCoarseningStgy, this->BdryFaceCollapsing, this->CoarseningFactor, noCoarserMeshProvided, coarsestPossibleMeshReached);

						if (noCoarserMeshProvided || coarsestPossibleMeshReached)
						{
							// If no coarser mesh, then p-coarsening if needed
							if ((this->HP_CS == HP_CoarsStgy::H_then_P || this->HP_CS == HP_CoarsStgy::HP_then_P) && currentLevel->PolynomialDegree() > this->CoarsePolyDegree)
							{
								if (currentLevel->PolynomialDegree() > this->CoarsePolyDegree)
									coarseningType = CoarseningType::P;
								else
								{
									if (coarsestPossibleMeshReached)
										Utils::Warning("Cannot define a lower level because the mesh cannot be coarsened any more and the degree cannot be lowered.");
									if (noCoarserMeshProvided)
										Utils::Warning("Cannot define a lower level because no coarser mesh has been provided and the degree cannot be lowered.");
									break; // stop building levels
								}
							}
							else
							{
								if (coarsestPossibleMeshReached)
									Utils::Warning("Cannot define a lower level because the mesh cannot be coarsened any more.");
								if (noCoarserMeshProvided)
									Utils::Warning("Cannot define a lower level because no coarser mesh has been provided.");
								break; // stop building levels
							}
						}
						else
							numberOfMeshes++;
					}
					else if (this->HP_CS == HP_CoarsStgy::H_then_P || this->HP_CS == HP_CoarsStgy::HP_then_P)
					{
						if (currentLevel->PolynomialDegree() > this->CoarsePolyDegree)
							coarseningType = CoarseningType::P;
						else
						{
							Utils::Warning("Cannot define a lower level because the requested number of meshes is reached and the degree cannot be lowered.");
							break; // stop building levels
						}
					}
					else
					{
						Utils::Warning("Cannot define a lower level because the requested number of meshes is reached.");
						break; // stop building levels
					}
				}

				if (coarseningType == CoarseningType::P && currentLevel->PolynomialDegree() == this->CoarsePolyDegree)
				{
					Utils::Warning("Cannot define a lower level because the degree cannot be lowered.");
					break; // stop building levels
				}

				int coarseDegree = -1;
				int currentDegree = currentLevel->PolynomialDegree();
				if (coarseningType == CoarseningType::P || coarseningType == CoarseningType::HP)
				{
					if (coarseningType == CoarseningType::P)
					{
						if (this->P_CS == P_CoarsStgy::Minus1)
							coarseDegree = currentDegree - 1;
						else if (this->P_CS == P_CoarsStgy::Minus2)
							coarseDegree = currentDegree - 2;
						else if (this->P_CS == P_CoarsStgy::DivideBy2)
							coarseDegree = currentDegree / 2;
						else if (this->P_CS == P_CoarsStgy::DirectToLow)
							coarseDegree = this->CoarsePolyDegree;
						else
							assert(false);
					}
					else
						coarseDegree = currentDegree - 1;

					if (this->HP_CS == HP_CoarsStgy::P_then_HP)
					{
						int degreeWhenHPCoarseningMustStart = (this->NumberOfMeshes - 1) + this->CoarsePolyDegree;
						coarseDegree = max(coarseDegree, degreeWhenHPCoarseningMustStart);
					}
					else
						coarseDegree = max(coarseDegree, this->CoarsePolyDegree);
				}
				else
					coarseDegree = currentDegree;

				// Build coarse level
				levelNumber++;
				if (this->HP_CS != HP_CoarsStgy::H_only)
					Utils::Log() << "\tCreation of level " << levelNumber << " (" << (coarseningType == CoarseningType::H ? "h" : (coarseningType == CoarseningType::P ? "p" : "hp")) << "-coarsening)" << endl;
				Level* coarseLevel = CreateCoarseLevel(currentLevel, coarseningType, coarseDegree);
				coarseLevel->ComesFrom = coarseningType;
				coarseLevel->SetExportModule(this->Out);

				// Smoothers on coarse level
				int preSmoothingIterations = currentLevel->PreSmoother->Iterations();
				int postSmoothingIterations = currentLevel->PostSmoother->Iterations();
				if (CoarseLevelChangeSmoothingOperator == SmoothingChangeOperator::Add)
				{
					preSmoothingIterations += CoarseLevelChangeSmoothingCoeff;
					postSmoothingIterations += CoarseLevelChangeSmoothingCoeff;
				}
				else if (CoarseLevelChangeSmoothingOperator == SmoothingChangeOperator::Subtract)
				{
					preSmoothingIterations -= CoarseLevelChangeSmoothingCoeff;
					postSmoothingIterations -= CoarseLevelChangeSmoothingCoeff;
				}
				else if (CoarseLevelChangeSmoothingOperator == SmoothingChangeOperator::Multiply)
				{
					preSmoothingIterations *= CoarseLevelChangeSmoothingCoeff;
					postSmoothingIterations *= CoarseLevelChangeSmoothingCoeff;
				}
				else
					assert(false);


				int blockSize = this->HP_CS == HP_CoarsStgy::H_only ? BlockSizeForBlockSmoothers : coarseLevel->BlockSizeForBlockSmoothers();
				coarseLevel->PreSmoother  = coarseLevel->CreateSmoother( PreSmoother,  preSmoothingIterations, blockSize, RelaxationParameter, L1Theta);
				coarseLevel->PostSmoother = coarseLevel->CreateSmoother(PostSmoother, postSmoothingIterations, blockSize, RelaxationParameter, L1Theta);

				coarseLevel->UseGalerkinOperator = UseGalerkinOperator;
				coarseLevel->ExportComponents = ExportComponents;

				/*// FCG if K-cycle
				if (this->Cycle == CycleType::K)
				{
					FlexibleConjugateGradient* fcg = new FlexibleConjugateGradient();
					coarseLevel->FCG = fcg;

					Multigrid* mg = new Multigrid();
					mg->_fineLevel = coarseLevel;
					mg->DoNotCreateLevels = true;
					mg->Cycle = this->Cycle;
					mg->WLoops = this->WLoops;
					fcg->Precond = SolverPreconditioner(mg);

					fcg->ComputeExactSolution = false;
					fcg->PrintIterationResults = false;
					fcg->MaxIterations = 2;
					fcg->StoppingCrit = StoppingCriteria::NormalizedResidual;
					fcg->Tolerance = 0.25;
				}*/

				// Link between levels
				currentLevel->CoarserLevel = coarseLevel;
				coarseLevel->FinerLevel = currentLevel;

				// Setup fine level
				currentLevel->Setup();

				operatorComplexity += currentLevel->OperatorNonZeros() / fineNNZ;
				gridComplexity += currentLevel->NUnknowns() / fineNUnknowns;

				currentLevel = coarseLevel;
				if (currentLevel->Redistributed)
					return;
			}
		};
		auto setupCoarsestLevel = [&]()
		{
			currentLevel->Setup();
			operatorComplexity += currentLevel->OperatorNonZeros() / fineNNZ;
			gridComplexity += currentLevel->NUnknowns() / fineNUnknowns;
		};

		createCoarseLevels();
		if (currentLevel->Redistributed)
		{
			// The levels under one redistributed onto fewer processes coarsened and set up on them, with their reductions
			// alone (the passes' decisions, Chebyshev's estimate, the logs' sums): on the process 0 as on one process (the
			// flat passes, the smoothers, the coarse solver) until MatrixMaxSizeForCoarsestLevel; on several, in
			// distributed passes until the next redistribution (CoarseLevelNeeded()), the same again under it. The other
			// processes stop at it. The errors raised on all the processes of the finer level, the levels counted on all
			// (those of the process 0, the most).
			function<void(const Communicator&)> underRedistributedLevel = [&](const Communicator& finerProcesses)
			{
				CollectiveCheck(finerProcesses, [&]()
				{
					Communicator self;
					const Communicator& processes = currentLevel->OnThisProcess() ? currentLevel->FinerLevel->CoarseLevelGather->Targets() : self;
					CurrentCommunicator onItsProcesses(processes);
					Level* redistributed = currentLevel;
					createCoarseLevels();
					if (currentLevel != redistributed && currentLevel->Redistributed)
						underRedistributedLevel(processes);
					else
						setupCoarsestLevel();
				});
			};
			underRedistributedLevel(this->Distributed->Comm());
			_nLevels = this->Distributed->Comm().Max(levelNumber + 1);
		}
		else
		{
			_nLevels = levelNumber + 1;
			setupCoarsestLevel();
		}

		this->InitializeCoarseSolver();
		this->SetupCoarseSolver();

		if (this->Cycle == CycleType::K && this->KCycleMinimumOperatorReduction > 0)
		{
			// Each level's bytes once (those of the levels on several processes: a sum over them), the next one's finer
			// bytes: the levels under a redistributed one on its processes only, the sums over them
			double finerBytes = this->_fineLevel->OperatorBytes();
			for (Level* level = this->_fineLevel->CoarserLevel; level && !level->IsCoarsestLevel(); level = level->CoarserLevel)
			{
				double bytes = level->OperatorBytes();
				double operatorReduction = finerBytes / bytes;
				finerBytes = bytes;
				level->OneKCycleIteration = operatorReduction < this->KCycleMinimumOperatorReduction;
				if (level->OneKCycleIteration)
					Utils::Log() << "\tLevel " << level->Number << ": one iteration of the K-cycle (operator " << operatorReduction << " times smaller in bytes than the level " << level->FinerLevel->Number << "'s, less than " << this->KCycleMinimumOperatorReduction << ")" << endl;
			}
		}

		// The vectors of the cycle, allocated once: the solve allocates nothing (but the coarse solver's solution)
		for (Level* level = this->_fineLevel; level; level = level->CoarserLevel)
			level->AllocateCycleVectors(this->Cycle == CycleType::K && level != this->_fineLevel && !level->IsCoarsestLevel());
		if (this->_mixedPrecision)
		{
			BigNumber n = A.rows();
			Parallel::SetZero(_mixedPrecisionResidual, n);
			Parallel::SetZero(_singleResidual, n);
			Parallel::SetZero(_singleCorrection, n);
		}

		/*if (this->Cycle == CycleType::K)
		{
			Level* level = this->_fineLevel->CoarserLevel;
			while (level)
			{
				Multigrid* mg = static_cast<Multigrid*>(level->FCG->Precond.GetSolver());
				mg->CoarseSolver = this->CoarseSolver;
				level = level->CoarserLevel;
			}
		}*/

		Utils::Log() << endl;
		Utils::Log() << "\tLevels             : " << _nLevels << endl;
		Utils::Log() << "\tOperator complexity: " << operatorComplexity << endl;
		Utils::Log() << "\tGrid complexity    : " << gridComplexity << endl;
		Utils::Log() << endl;

		if (this->WLoops > 1)
			PrintCycleSchema();
	}

protected:
	void DoBeforeSolving() override
	{
		this->IntergridTransferCost = 0;
		this->CoarseSolverCost = 0;
	}

	virtual Level* CreateFineLevel() const
	{
		Utils::FatalError("The method CreateFineLevel() must be implemented in the Level subclass.");
		return nullptr;
	}
	virtual Level* CreateCoarseLevel(Level* fineLevel, CoarseningType coarseningType, int coarseDegree)
	{
		Utils::FatalError("The method CreateCoarseLevel() must be implemented in the Level subclass.");
		return nullptr;
	}

	virtual void InitializeCoarseSolver()
	{
		if (!this->CoarseSolver)
			this->CoarseSolver = new EigenSparseLU();
	}

	void SetupCoarseSolver()
	{
		Utils::Log() << "\t\tSetup coarse solver..." << endl;

		Level* level = this->_fineLevel;
		bool redistributed = false; // a level redistributed onto fewer processes: the coarsest on the others
		while (level->CoarserLevel != nullptr)
		{
			level = level->CoarserLevel;
			redistributed = redistributed || level->Redistributed;
		}
		SetupTimes::Scope phase(SetupTimes::CoarseSolver, level->Number);

		auto setup = [&]()
		{
			if (level->IsDistributed())
			{
				if (!level->DistributedOperator) // a level in single precision (not the finest): its operator in double
				{
					_coarseDistributedOperator = level->SingleDistributedOperator->Cast<double>();
					level->DistributedOperator = &_coarseDistributedOperator;
					level->OperatorMatrix = &_coarseDistributedOperator.Diag;
				}
				this->CoarseSolver->Setup(*level->DistributedOperator);
			}
			else
				SetupCoarseSolverOfOneProcess(*level);
		};
		if (!redistributed)
		{
			setup();
			return;
		}
		// Under a redistribution: the coarse solver on the processes of the coarsest level (the process 0, or several
		// if the coarsening on them stopped before the next redistribution), their reductions alone (the kernel of a
		// singular matrix), its errors raised on all the processes
		CollectiveCheck(this->Distributed->Comm(), [&]()
		{
			if (!level->OnThisProcess())
				return;
			CurrentCommunicator onItsProcesses(ProcessesOf(level));
			setup();
		});
	}

	// The processes of a level that this process holds: the targets of the last redistribution at or above it
	// (Level::Redistributed), or those of the solver
	const Communicator& ProcessesOf(Level* level) const
	{
		for (; level->FinerLevel; level = level->FinerLevel)
		{
			if (level->Redistributed)
				return level->FinerLevel->CoarseLevelGather->Targets();
		}
		return this->Distributed->Comm();
	}

private:
	void SetupCoarseSolverOfOneProcess(Level& level)
	{
		if (!level.OperatorMatrix) // a level in single precision (not the finest): its operator in double
		{
			_coarseOperator = SparseMatrixOps::Cast<double>(*level.SingleOperatorMatrix);
			level.OperatorMatrix = &_coarseOperator;
		}
		this->CoarseSolver->Setup(*level.OperatorMatrix);
	}

private:
	CoarseningType FirstCoarseningType()
	{
		if (this->HP_CS == HP_CoarsStgy::H_only || this->HP_CS == HP_CoarsStgy::H_then_P)
			return CoarseningType::H;
		else if (this->HP_CS == HP_CoarsStgy::P_only)
		{
			if (_fineLevel->PolynomialDegree() > this->CoarsePolyDegree)
				return CoarseningType::P;
			else
				Utils::FatalError("p-coarsening cannot be performed because the polynomial degree of the fine level = " + to_string(_fineLevel->PolynomialDegree()));
		}
		else if (this->HP_CS == HP_CoarsStgy::P_then_H)
			return _fineLevel->PolynomialDegree() > this->CoarsePolyDegree ? CoarseningType::P : CoarseningType::H;
		else if (this->HP_CS == HP_CoarsStgy::P_then_HP)
		{
			if (_fineLevel->PolynomialDegree() > this->CoarsePolyDegree)
			{
				if (this->NumberOfMeshes == 0)
					Utils::FatalError("With -hp-cs p_hp, the number of meshes must be fixed using -num-meshes.");
				return CoarseningType::P;
			}
			else
				Utils::FatalError("Neither p- or hp-coarsening can be performed because the polynomial degree of the fine level = " + to_string(_fineLevel->PolynomialDegree()));
		}
		else if (this->HP_CS == HP_CoarsStgy::HP_then_H)
			return _fineLevel->PolynomialDegree() > this->CoarsePolyDegree ? CoarseningType::HP : CoarseningType::H;
		else if (this->HP_CS == HP_CoarsStgy::HP_then_P)
		{
			if (_fineLevel->PolynomialDegree() > this->CoarsePolyDegree)
				return CoarseningType::HP;
			else
				Utils::FatalError("Neither hp- or p-coarsening can be performed because the polynomial degree of the fine level = " + to_string(_fineLevel->PolynomialDegree()));
		}
		else if (this->HP_CS == HP_CoarsStgy::Alternate)
			return _fineLevel->PolynomialDegree() > this->CoarsePolyDegree ? CoarseningType::H : CoarseningType::P; // return H if we want to start with P, because ChangeCoarseningType() is applied after
		else
			Utils::FatalError("This hp-cs is not implemented.");

		return CoarseningType::H; // just to avoid warning
	}

	CoarseningType ChangeCoarseningType(Level* currentLevel, CoarseningType currentCoarseningType)
	{
		if (this->HP_CS == HP_CoarsStgy::P_then_HP && currentCoarseningType == CoarseningType::P)
		{
			if (this->NumberOfMeshes == 0)
				Utils::FatalError("With -hp-cs p_hp, the number of meshes must be fixed using -num-meshes.");

			int degreeWhenHPCoarseningMustStart = (this->NumberOfMeshes - 1) + this->CoarsePolyDegree;
			return currentLevel->PolynomialDegree() > degreeWhenHPCoarseningMustStart ? CoarseningType::P : CoarseningType::HP;
		}
		else if (this->HP_CS == HP_CoarsStgy::P_then_H && currentCoarseningType == CoarseningType::P && currentLevel->PolynomialDegree() == this->CoarsePolyDegree)
			return CoarseningType::H;
		else if (currentCoarseningType == CoarseningType::HP && currentLevel->PolynomialDegree() == this->CoarsePolyDegree)
		{
			if (this->HP_CS == HP_CoarsStgy::HP_then_H)
				return CoarseningType::H;
		}
		else if (this->HP_CS == HP_CoarsStgy::Alternate)
		{
			if (currentCoarseningType == CoarseningType::H && currentLevel->PolynomialDegree() > this->CoarsePolyDegree)
				return CoarseningType::P;
			else
				return CoarseningType::H;
		}
		return currentCoarseningType;
	}

	bool CoarseLevelNeeded(Level* currentLevel, int levelNumber)
	{
		if (!currentLevel->OnThisProcess()) // redistributed onto other processes: its coarser levels there only
			return false;
		return CoarseLevelNeeded(currentLevel->NUnknowns(), currentLevel->PolynomialDegree(), levelNumber, currentLevel->IsDistributed() ? ProcessesOf(currentLevel).Size() : 0);
	}

	// The same for the level levelNumber of nUnknowns rows (of all its processes) and of degree degree, distributed on
	// nProcesses processes (CoarseLevelMinRowsPerProcess applies), or of one process (0: a level redistributed onto the
	// process 0, and those under it: MatrixMaxSizeForCoarsestLevel alone)
	bool CoarseLevelNeeded(GlobalNumber nUnknowns, int degree, int levelNumber, int nProcesses)
	{
		GlobalNumber maxSize = MatrixMaxSizeForCoarsestLevel;
		if (nProcesses > 0)
			maxSize = max(maxSize, (GlobalNumber)CoarseLevelMinRowsPerProcess * nProcesses);
		bool stillNeedToCoarsen = (_automaticNumberOfLevels && nUnknowns > maxSize) || (levelNumber < _nLevels - 1);
		if (!stillNeedToCoarsen)
			return false;
		if (this->HP_CS == HP_CoarsStgy::P_only && degree == CoarsePolyDegree)
			return false; // cannot p-coarsen anymore
		return true;
	}

protected:
	IterationResult ExecuteOneIteration(const Vector& b, Vector& x, bool& xEquals0, bool computeResidual, bool computeAx, const IterationResult& oldResult) override
	{
		IterationResult result(oldResult);
		// The residual and A x in the caller's vectors (SolveInto()), otherwise in the result's
		Vector* residual = computeResidual ? (_residualOutput ? _residualOutput : &result.Residual) : nullptr;
		Vector* Ax = computeAx ? (_AxOutput ? _AxOutput : &result.Ax) : nullptr;
		if (_mixedPrecision)
			MixedPrecisionCycle(b, x, xEquals0, residual, Ax, result);
		else
			CycleIn<double>(this->_fineLevel, b, x, xEquals0, residual, Ax, result);
		result.SetX(x);
		return result;
	}

public:
	// A fixed number of cycles (the preconditioner of FCG: one), the residual and A x of the last one in the caller's
	// vectors. Otherwise (the stopping criteria of a stand-alone solver, which read the result's residual), Solve().
	void SolveInto(const Vector& b, Vector& x, bool xEquals0, Vector* residual, Vector* Ax) override
	{
		if (this->StoppingCrit != StoppingCriteria::MaxIterations)
		{
			IterativeSolver::SolveInto(b, x, xEquals0, residual, Ax);
			return;
		}
		_residualOutput = residual;
		_AxOutput = Ax;
		this->Solve(b, x, xEquals0, residual != nullptr, Ax != nullptr);
		_residualOutput = nullptr;
		_AxOutput = nullptr;
	}

private:
	// Mixed precision: one cycle in single precision on the residual r = b - A x (b if x = 0), in double with the matrix of
	// the solver, its correction e added to x (x = e if x = 0); the residual and A x in double (A full: a parallel product;
	// on several processes, the distributed operator). A permuted finest level (Level::BlockPermutation): r and e
	// permuted in the same loops.
	void MixedPrecisionCycle(const Vector& b, Vector& x, bool& xEquals0, Vector* residual, Vector* Ax, IterationResult& result)
	{
		Level& fine = *this->_fineLevel;
		SolveTimes::Scope phase(SolveTimes::RestOfCycles, fine.Number);
		BigNumber n = b.rows();
		Vector& r = _mixedPrecisionResidual;
		if (!xEquals0)
		{
			phase.Switch(SolveTimes::Residuals);
			fine.ResidualInto(b, x, r);                                            result.AddWorkInFlops(Cost::DAXPY(fine.LocalOperatorNonZeros<double>()));
			phase.Switch(SolveTimes::RestOfCycles);
		}
		const Vector& rhs = xEquals0 ? b : r;
		FloatVector& rSingle = _singleResidual;
		FloatVector& eSingle = _singleCorrection;
		const vector<BigNumber>* permutation = fine.BlockPermutation;
		int blockSize = fine.BlockPermutationSize;
		auto solverRow = [&](BigNumber i) { return permutation ? (*permutation)[i / blockSize] * blockSize + i % blockSize : i; }; // of the row i of the cycle
		#pragma omp parallel for if (n > 20000)
		for (BigNumber i = 0; i < n; i++)
			rSingle[i] = (float)rhs[solverRow(i)];
		bool eSingleEquals0 = true;
		CycleIn<float>(this->_fineLevel, rSingle, eSingle, eSingleEquals0, nullptr, nullptr, result);
		if (xEquals0)
			x.resize(n);
		#pragma omp parallel for if (n > 20000)
		for (BigNumber i = 0; i < n; i++)
		{
			BigNumber j = solverRow(i);
			x[j] = xEquals0 ? (double)eSingle[i] : x[j] + eSingle[i];
		}
		xEquals0 = false;
		if (Ax || residual)
		{
			phase.Switch(SolveTimes::Residuals);
			Vector& ax = Ax ? *Ax : r; // A x alone (r is no longer used)
			fine.ApplyInto(x, ax);                                                 result.AddWorkInFlops(Cost::SpMatVec(fine.LocalOperatorNonZeros<double>()));
			if (residual)
			{
				*residual = b - ax;                                                result.AddWorkInFlops(Cost::AddVec(b));
			}
		}
	}

	// The cycle on the level in precision T: double, or float (the levels set up in single precision, the coarsest solve
	// in double); the residual and A x after the post-smoothing in residual and Ax if not null
	template <typename T>
	void CycleIn(Level* level, const VectorOf<T>& b, VectorOf<T>& x, bool& xEquals0, VectorOf<T>* residual, VectorOf<T>* Ax, IterationResult& result)
	{
		constexpr bool single = std::is_same_v<T, float>;
		SolveTimes::Scope phase(SolveTimes::RestOfCycles, level->Number);
		SolveTimes::Current.CountVisit(level->Number);

		if constexpr (!single)
		{
			if (this->ExportIterationVectors)
				level->ExportVector(b, "it" + to_string(this->IterationCount) + "_b");
		}

		if (level->IsCoarsestLevel())
		{
			phase.Switch(SolveTimes::CoarseSolve);
			                                                                         CoarseSolverTimer.Start();
			if constexpr (single)
				x = CoarseSolver->Solve(Vector(b.template cast<double>())).template cast<float>();
			else
				x = CoarseSolver->Solve(b);
			                                                                         result.AddWorkInMFlops(CoarseSolver->SolvingComputationalWork);
			                                                                         CoarseSolverTimer.Pause();
																					 CoarseSolverCost += CoarseSolver->SolvingComputationalWork;
			xEquals0 = false;
		}
		else
		{
			if constexpr (!single)
			{
				if (this->ExportIterationVectors)
					level->ExportVector(x, "it" + to_string(this->IterationCount) + "_sol_beforePreSmoothing");
			}

			//---------------//
			// Pre-smoothing //
			//---------------//

			//auto flopBeforePreSmooth = result.IterationComputationalWork();

			Level::CycleVectors<T>& vectors = level->template CycleVectorsOf<T>();
			VectorOf<T>& r = vectors.Residual;
			phase.Switch(SolveTimes::Smoothing);
			if (level->PreSmoother->CanOptimizeResidualComputation())
			{
				// Smooth and compute residual
				level->PreSmoother->SmoothAndComputeResidualOrAx(x, b, xEquals0, &r, (VectorOf<T>*)nullptr); result.AddWorkInMFlops(level->PreSmoother->SolvingComputationalWork());
			}
			else
			{
				// Smooth
				level->PreSmoother->Smooth(x, b, xEquals0);                               result.AddWorkInMFlops(level->PreSmoother->SolvingComputationalWork());
				// Residual computation
				phase.Switch(SolveTimes::Residuals);
				level->ResidualInto(b, x, r);                                             result.AddWorkInFlops(Cost::DAXPY(level->template LocalOperatorNonZeros<T>()));
			}
			
			if constexpr (!single)
			{
				if (this->ExportIterationVectors)
					level->ExportVector(x, "it" + to_string(this->IterationCount) + "_sol_afterPreSmoothing");
			}

			//auto flopPreSmoothAndRes = result.IterationComputationalWork() - flopBeforePreSmooth;
			//cout << "- flopPreSmoothAndRes = " << flopPreSmoothAndRes << endl;

			//------------------------------------------------//
			// Restriction of the residual on the coarse grid //
			//------------------------------------------------//

			auto flopBeforeRestrict = result.IterationComputationalWork();
			phase.Switch(SolveTimes::Restrictions);
			IntergridTransferTimer.Start();

			VectorOf<T>& rc = vectors.CoarseResidual;
			level->RestrictInto(r, rc);                                                   result.AddWorkInFlops(level->RestrictCost());
			                                                                              this->IntergridTransferCost += level->RestrictCost()*1e-6;
			IntergridTransferTimer.Pause();
			phase.Switch(SolveTimes::RestOfCycles);
			auto flopRestrict = result.IterationComputationalWork() - flopBeforeRestrict;
			assert(abs(round(flopRestrict*1e6 - level->RestrictCost())) == 0);
			//cout << "- flopRestrict = " << flopRestrict << endl;

			//--------------------------------------------------//
			// Residual equation Ae=r solved on the coarse grid //
			//--------------------------------------------------//

			VectorOf<T>& ec = vectors.CoarseCorrection;
			CoarseCorrection<T>(level, rc, ec, result);

			//------------------------//
			// Coarse-grid correction //
			//------------------------//

			if constexpr (!single)
			{
				if (this->ExportIterationVectors)
				{
					level->ExportVector(ec, "it" + to_string(this->IterationCount) + "_ce");
					level->ExportVector(x, "it" + to_string(this->IterationCount) + "_sol");
					Vector cgc = level->Prolong(ec);
					level->ExportVector(cgc, "it" + to_string(this->IterationCount) + "_cgc");
				}
			}

			// Prolongation
			phase.Switch(SolveTimes::Prolongations);
			IntergridTransferTimer.Start();

			level->ProlongAndAdd(ec, x);                                              result.AddWorkInFlops(level->ProlongCost() + Cost::AddVec(x));
			                                                                          this->IntergridTransferCost += (level->ProlongCost() + Cost::AddVec(x))*1e-6;
			IntergridTransferTimer.Pause();

			if constexpr (!single)
			{
				if (this->ExportIterationVectors)
					level->ExportVector(x, "it" + to_string(this->IterationCount) + "_sol_cgc");
			}

			//----------------//
			// Post-smoothing //
			//----------------//

			assert(!xEquals0);
			phase.Switch(SolveTimes::Smoothing);

			//auto flopBeforePostSmooth = result.IterationComputationalWork();

			if (level->PostSmoother->CanOptimizeResidualComputation() && (residual || Ax))
			{
				// Smooth and compute residual
				level->PostSmoother->SmoothAndComputeResidualOrAx(x, b, xEquals0, residual, Ax); result.AddWorkInMFlops(level->PostSmoother->SolvingComputationalWork());
			}
			else
			{
				// Smooth
				level->PostSmoother->Smooth(x, b, xEquals0);                          result.AddWorkInMFlops(level->PostSmoother->SolvingComputationalWork());
				phase.Switch(SolveTimes::Residuals);
				if (Ax)
				{
					// Residual computation
					level->ApplyInto(x, *Ax);                                         result.AddWorkInFlops(Cost::SpMatVec(level->template LocalOperatorNonZeros<T>()));
					if (residual)
					{
						*residual = b - *Ax;                                          result.AddWorkInFlops(Cost::AddVec(b));
					}
				}
				else if (residual)
				{
					level->ResidualInto(b, x, *residual);                             result.AddWorkInFlops(Cost::DAXPY(level->template LocalOperatorNonZeros<T>()));
				}
			}

			if constexpr (!single)
			{
				if (this->ExportIterationVectors)
					level->ExportVector(x, "it" + to_string(this->IterationCount) + "_sol_afterPostSmoothing");
			}

			//auto flopPostSmooth = result.IterationComputationalWork() - flopBeforePostSmooth;
			//cout << "- flopPostSmooth = " << flopPostSmooth << endl;
			phase.Switch(SolveTimes::RestOfCycles);

			if constexpr (!single)
			{
				if (this->ApplyZeroMeanCondition)
				{
					level->ApplyZeroMeanCondition(x);                                 result.AddWorkInFlops(level->ApplyZeroMeanConditionCost(x));
				}
			}
		}
	}

	// The correction ec of the coarser level for the restricted residual rc of level, in precision T, that of level (see
	// CoarseCorrectionOnTheSameProcesses()), on fewer processes if the coarser level is redistributed onto them
	template <typename T>
	void CoarseCorrection(Level* level, VectorOf<T>& rc, VectorOf<T>& ec, IterationResult& result)
	{
		if (level->CoarserLevel->Redistributed)
			GatheredCoarseCorrection<T>(level, rc, ec, result);
		else
			CoarseCorrectionOnTheSameProcesses<T>(level, rc, ec, result);
	}

	// The coarser level redistributed onto fewer processes (Level::Redistributed): rc gathered on them in rank order (the
	// global numbering of the coarser level, each target its rows; through the first process of each node,
	// Level::CoarseLevelGather), its correction there, with their reductions alone, and ec scattered back to the owners
	// of its rows; the other processes wait. The gather and the scatter timed as the coarse solve of the coarser level
	// (whose cycles, if it is not the coarsest there, time their own phases).
	template <typename T>
	void GatheredCoarseCorrection(Level* level, VectorOf<T>& rc, VectorOf<T>& ec, IterationResult& result)
	{
		SolveTimes::Scope phase(SolveTimes::CoarseSolve, level->CoarserLevel->Number);
		ec = GatheredOnRoot::SolveWith<T>(*level->CoarseLevelGather, rc, [&](const Eigen::Map<const VectorOf<T>>& allRc)
		{
			CurrentCommunicator onItsProcesses(level->CoarseLevelGather->Targets());
			VectorOf<T> gatheredRc = allRc;
			VectorOf<T> gatheredEc;
			CoarseCorrectionOnTheSameProcesses<T>(level, gatheredRc, gatheredEc, result);
			return gatheredEc;
		});
	}

	// CoarseCorrection() with the coarser level on the processes of rc (after the gather, on its processes): the
	// compatibility condition of the coarser level on rc, then its correction in its precision (CyclesOnTheCoarserLevel())
	template <typename T>
	void CoarseCorrectionOnTheSameProcesses(Level* level, VectorOf<T>& rc, VectorOf<T>& ec, IterationResult& result)
	{
		constexpr bool single = std::is_same_v<T, float>;
		// The compatibility condition of the coarser level, in double (under a level in single precision: below)
		if constexpr (!single)
		{
			if (this->EnforceCompatibilityCondition)
			{
				level->CoarserLevel->EnforceCompatibilityCondition(rc);               result.AddWorkInFlops(level->CoarserLevel->EnforceCompatibilityConditionCost(rc));
			}
		}

		// In the precision of the coarser level: double under a level in single precision if the coarser level is set up
		// in double (the coarsest level: its solve, in CycleIn())
		if (single && !level->CoarserLevel->IsCoarsestLevel() && !level->CoarserLevel->InSinglePrecision())
		{
			Level::CycleVectors<T>& vectors = level->template CycleVectorsOf<T>();
			Vector& rcInDouble = vectors.CoarseResidualInDouble;
			rcInDouble = rc.template cast<double>();
			if (this->EnforceCompatibilityCondition)
			{
				level->CoarserLevel->EnforceCompatibilityCondition(rcInDouble);       result.AddWorkInFlops(level->CoarserLevel->EnforceCompatibilityConditionCost(rcInDouble));
			}
			Vector& ecInDouble = vectors.CoarseCorrectionInDouble;
			CyclesOnTheCoarserLevel<double>(level, rcInDouble, ecInDouble, result);
			ec = ecInDouble.template cast<T>();
		}
		else
			CyclesOnTheCoarserLevel<T>(level, rc, ec, result);
	}

	// The correction ec of the coarser level for rc, in precision T, that of the coarser level: V, W: cycles from zero;
	// K: the Krylov iterations of KrylovForKCycle()
	template <typename T>
	void CyclesOnTheCoarserLevel(Level* level, VectorOf<T>& rc, VectorOf<T>& ec, IterationResult& result)
	{
		if (this->Cycle == CycleType::V || this->Cycle == CycleType::W)
		{
			Parallel::SetZero(ec, rc.rows());
			bool ecEquals0 = true;
			for (int i = 0; i < this->WLoops; ++i)
			{
				IterationResult coarseResult;
				CycleIn<T>(level->CoarserLevel, rc, ec, ecEquals0, nullptr, nullptr, coarseResult);   result.AddWorkInMFlops(coarseResult.SolvingComputationalWork());
				if (level->CoarserLevel->IsCoarsestLevel())
					break;
			}
		}
		else if (this->Cycle == CycleType::K)
		{
			IterationResult coarseResult;
			if (level->CoarserLevel->IsCoarsestLevel())
			{
				bool ecEquals0 = true;
				CycleIn<T>(level->CoarserLevel, rc, ec, ecEquals0, nullptr, nullptr, coarseResult); // exact solution
				                                                                               result.AddWorkInMFlops(coarseResult.SolvingComputationalWork());
			}
			else
			{
				//level->CoarserLevel->FCG->Solve(rc, ecEqualZero, ec);                    result.AddWorkInMFlops(level->CoarserLevel->FCG->SolvingComputationalWork);
				KrylovForKCycle<T>(level->CoarserLevel, rc, ec, coarseResult);                 result.AddWorkInMFlops(coarseResult.SolvingComputationalWork());
			}
		}
	}

	// 1 or 2 iterations of FCG or GCR (KCycleKrylov) preconditioned by the cycle on this level: Notay, "An
	// aggregation-based algebraic multigrid method", ETNA 37 (2010), Algorithm 3.2, step 4. The second one if the
	// first does not reduce the residual by 4, and never on a level whose operator is not small enough beside the
	// finer level's (Level::OneKCycleIteration). The two methods differ by
	// their inner products only: FCG minimizes the A-norm of the error, GCR the residual norm. In precision T (the dot
	// products in double). The solution in x.
	template <typename T>
	void KrylovForKCycle(Level* level, VectorOf<T>& r, VectorOf<T>& x, IterationResult& result)
	{
		//const SparseMatrix& A = *level->OperatorMatrix;
		SolveTimes::Scope phase(SolveTimes::KCycleKrylov, level->Number); // without its cycles
		double t = 0.25;
		bool gcr = this->KCycleKrylov == KrylovMethod::GCR;
		Level::CycleVectors<T>& vectors = level->template CycleVectorsOf<T>();
		// The vector operations by blocks of rows in parallel, the reductions of a pass fused (see FlexibleConjugateGradient)
		const Communicator& comm = Communicator::Current();
		BigNumber n = r.rows();

		// Apply multigrid preconditioner: c = Prec(r)
		VectorOf<T>& c = vectors.KrylovC;
		Parallel::SetZero(c, n);
		bool cEquals0 = true;
		IterationResult precResult1;
		VectorOf<T>& v = vectors.KrylovV; // v = A*c
		CycleIn<T>(level, r, c, cEquals0, nullptr, &v, precResult1);             result.AddWorkInMFlops(precResult1.SolvingComputationalWork());

		// 1st iteration (and the norm of r, not needed with one iteration)
		//Vector v = A * c;                                                         result.AddWorkInFlops(Cost::MatVec(A));
		bool one = level->OneKCycleIteration; // decided at the setup (KCycleMinimumOperatorReduction): no residual to compare
		array<double, 3> sums1 = Parallel::SumsOverRowBlocks<3>(n, [&](BigNumber i, BigNumber m)
		{
			return array<double, 3>{ gcr ? Parallel::SquaredNormOfRows(v, i, m) : Parallel::DotOfRows(c, v, i, m),
			                         gcr ? Parallel::DotOfRows(v, r, i, m) : Parallel::DotOfRows(c, r, i, m),
			                         one ? 0.0 : Parallel::SquaredNormOfRows(r, i, m) };
		});
		double rho1 = comm.Sum(sums1[0]);                                         result.AddWorkInFlops(Cost::Dot(c));
		double alpha1 = comm.Sum(sums1[1]);                                       result.AddWorkInFlops(Cost::Dot(c));
		auto scaledC = [&](T a) { Parallel::ForEachRowBlock(n, [&](BigNumber i, BigNumber m) { x.segment(i, m) = a * c.segment(i, m); }); };

		if (one)
		{
			x.resize(n);
			scaledC(T(alpha1 / rho1));                                            result.AddWorkInFlops(Cost::ConstantVec(x));
			return;
		}

		double r_norm_old = std::sqrt(comm.Sum(sums1[2]));                        result.AddWorkInFlops(Cost::Norm(r));
		T a1 = T(alpha1 / rho1);
		double r_norm_new = std::sqrt(comm.Sum(Parallel::SumsOverRowBlocks<1>(n, [&](BigNumber i, BigNumber m)
		{
			r.segment(i, m) -= a1 * v.segment(i, m);
			return array<double, 1>{ Parallel::SquaredNormOfRows(r, i, m) };
		})[0]));                                                                  result.AddWorkInFlops(Cost::VectorDAXPY(r) + Cost::Norm(r));
		x.resize(n);
		if (r_norm_new <= t * r_norm_old)
		{
			scaledC(T(alpha1 / rho1));                                            result.AddWorkInFlops(Cost::ConstantVec(x));
		}
		else
		{
			// Apply multigrid preconditioner: d = Prec(r)
			VectorOf<T>& d = vectors.KrylovD;
			Parallel::SetZero(d, n);
			bool dEquals0 = true;
			IterationResult precResult2;
			VectorOf<T>& w = vectors.KrylovW; // w = A*d
			CycleIn<T>(level, r, d, dEquals0, nullptr, &w, precResult2);         result.AddWorkInMFlops(precResult2.SolvingComputationalWork());

			// 2nd iteration
			//Vector w = A * d;                                                     result.AddWorkInFlops(Cost::MatVec(A));
			array<double, 3> sums2 = Parallel::SumsOverRowBlocks<3>(n, [&](BigNumber i, BigNumber m)
			{
				return array<double, 3>{ gcr ? Parallel::DotOfRows(w, v, i, m) : Parallel::DotOfRows(d, v, i, m),
				                         gcr ? Parallel::SquaredNormOfRows(w, i, m) : Parallel::DotOfRows(d, w, i, m),
				                         gcr ? Parallel::DotOfRows(w, r, i, m) : Parallel::DotOfRows(d, r, i, m) };
			});
			double gamma = comm.Sum(sums2[0]);                                    result.AddWorkInFlops(Cost::Dot(d));
			double beta = comm.Sum(sums2[1]);                                     result.AddWorkInFlops(Cost::Dot(d));
			double alpha2 = comm.Sum(sums2[2]);                                   result.AddWorkInFlops(Cost::Dot(d));
			double rho2 = beta - gamma * gamma / rho1;
			T coeffC = T(alpha1/rho1 - gamma*alpha2/(rho1*rho2));
			T coeffD = T(alpha2 / rho2);
			Parallel::ForEachRowBlock(n, [&](BigNumber i, BigNumber m) { x.segment(i, m) = coeffC * c.segment(i, m) + coeffD * d.segment(i, m); });
			                                                                      result.AddWorkInFlops(2*Cost::ConstantVec(x) + Cost::AddVec(x));
		}
	}

protected:
	virtual void BeginSerialize(ostream& os) const
	{
		os << "Multigrid" << endl;
	}
	virtual void EndSerialize(ostream& os) const {}

public:
	virtual void Serialize(ostream& os) const override
	{
		BeginSerialize(os);

		os << "\t" << "Cycle                   : ";
		if (this->Cycle == CycleType::K)
			os << "K";
		else if (this->WLoops == 1)
			os << "V";
		else if (this->WLoops == 2)
			os << "W";
		else
			os << "W(" << this->WLoops << " loops)";
		os << "(" << PreSmoothingIterations << "," << PostSmoothingIterations;
		switch (CoarseLevelChangeSmoothingOperator)
		{
			case SmoothingChangeOperator::Add:
				if (CoarseLevelChangeSmoothingCoeff > 0)
					os << ",+" << CoarseLevelChangeSmoothingCoeff;
				break;
			case SmoothingChangeOperator::Subtract:
				if (CoarseLevelChangeSmoothingCoeff > 0)
					os << ",-" << CoarseLevelChangeSmoothingCoeff;
				break;
			case SmoothingChangeOperator::Multiply:
				if (CoarseLevelChangeSmoothingCoeff > 1)
					os << ",*" << CoarseLevelChangeSmoothingCoeff;
				break;
		}
		os << ")";
		if (this->Cycle == CycleType::K)
			os << ", " << (this->KCycleKrylov == KrylovMethod::GCR ? "GCR" : "FCG") << " on the coarse levels";
		if (this->Cycle == CycleType::K && this->KCycleMinimumOperatorReduction > 0)
			os << ", one iteration on the levels less than " << this->KCycleMinimumOperatorReduction << " times smaller in bytes [-kcycle-min-reduction]";
		os << endl;

		if (this->HP_CS != HP_CoarsStgy::P_only)
		{
			os << "\t" << "Levels                  : ";
			if (_automaticNumberOfLevels && _nLevels == 0)
				os << "automatic coarsening until matrix size <= " << MatrixMaxSizeForCoarsestLevel << endl;
			else if (_automaticNumberOfLevels && _nLevels > 0)
				os << _nLevels << " (automatic)" << endl;
			else
				os << _nLevels << endl;

			os << "\t" << "Coarsening strategy     : ";
			if (H_CS == H_CoarsStgy::StandardCoarsening)
				os << "standard [-cs s]" << endl;
			else if (H_CS == H_CoarsStgy::GMSHSplittingRefinement)
				os << "GMSH refinement by splitting from coarse mesh [-cs r]" << endl;
			else if (H_CS == H_CoarsStgy::BeyRefinement)
				os << "Bey's refinement from coarse mesh [-cs b]" << endl;
			else if (H_CS == H_CoarsStgy::IndependentRemeshing)
				os << "independant remeshing [-cs m]" << endl;
			else if (H_CS == H_CoarsStgy::DoublePairwiseAggregation)
				os << "double pairwise aggregation [-cs dpa]" << endl;
			else if (H_CS == H_CoarsStgy::MultiplePairwiseAggregation)
				os << "multiple pairwise aggregation [-cs mpa -coarsening-factor " << CoarseningFactor << "]" << endl;
			else if (H_CS == H_CoarsStgy::AgglomerationCoarseningByFaceNeighbours)
				os << "agglomeration by face neighbours [-cs n]" << endl;
			else if (H_CS == H_CoarsStgy::MultipleAgglomerationCoarseningByFaceNeighbours)
				os << "multiple agglomeration by face neighbours [-cs mn -coarsening-factor " << CoarseningFactor << "]" << endl;
			else if (H_CS == H_CoarsStgy::AgglomerationCoarseningByMostCoplanarFaces)
				os << "agglomeration by most coplanar faces [-cs mcf]" << endl;
			else if (H_CS == H_CoarsStgy::AgglomerationCoarseningByClosestCenter)
				os << "agglomeration by closest element center [-cs cc]" << endl;
			else if (H_CS == H_CoarsStgy::AgglomerationCoarseningByClosestFace)
				os << "agglomeration by closest face center [-cs clf]" << endl;
			else if (H_CS == H_CoarsStgy::AgglomerationCoarseningByLargestInterface)
				os << "agglomeration by largest interface [-cs li]" << endl;
			else if (H_CS == H_CoarsStgy::FaceCoarsening)
				os << "face coarsening [-cs f]" << endl;
			else
				os << "unknown" << endl;

			if (!Utils::IsRefinementStrategy(H_CS) && H_CS != H_CoarsStgy::IndependentRemeshing)
			{
				os << "\t" << "Face coarsening strategy: ";
				if (FaceCoarseningStgy == FaceCoarseningStrategy::None)
					os << "none [-fcs n]" << endl;
				else if (FaceCoarseningStgy == FaceCoarseningStrategy::InterfaceCollapsing)
					os << "interface collapsing [-fcs c]" << endl;
				else if (FaceCoarseningStgy == FaceCoarseningStrategy::InterfaceCollapsingAndTryAggregInteriorToInterfaces)
					os << "interface collapsing and try aggregate interior faces too [-fcs i]" << endl;
				else
					os << "unknown" << endl;

				os << "\t" << "Boundary face collapsing: ";
				if (BdryFaceCollapsing == FaceCollapsing::Disabled)
					os << "disabled [-bfc d]" << endl;
				else if (BdryFaceCollapsing == FaceCollapsing::OnlyCollinear)
					os << "collinear only [-bfc c]" << endl;
				else if (BdryFaceCollapsing == FaceCollapsing::ByPairs)
					os << "by pairs [-bfc p]" << endl;
				else if (BdryFaceCollapsing == FaceCollapsing::Max)
					os << "maximum [-bfc m]" << endl;
				else
					os << "unknown" << endl;
			}
		}

		//Level* level = this->CreateFineLevel();
		Smoother* preSmoother = SmootherFactory::Create(PreSmoother, PreSmoothingIterations, BlockSizeForBlockSmoothers, RelaxationParameter, L1Theta);
		Smoother* postSmoother = SmootherFactory::Create(PostSmoother, PostSmoothingIterations, BlockSizeForBlockSmoothers, RelaxationParameter, L1Theta);
		os << "\t" << "Pre-smoothing           : " << *preSmoother << endl;
		os << "\t" << "Post-smoothing          : " << *postSmoother;
		os.flush();
		//delete level;
		delete preSmoother;
		delete postSmoother;
		if (PreSmoother == SmootherType::BlockJacobi || PostSmoother == SmootherType::BlockJacobi)
		{
			os << endl;
			Utils::Warning("Note that without relaxation parameter, the (block) Jacobi iteration is not a smoother. You can use 'bj23' (under-relaxation parameter = 2/3) instead.");
		}
		if (this->CoarseSolver)
		{
			os << endl;
			os << "\t" << "Coarse solver           : ";
			Multigrid* coarseMG = dynamic_cast<Multigrid*>(this->CoarseSolver);
			if (coarseMG)
				os << endl << "\t------------------------" << endl << "\t";
			os << (*this->CoarseSolver);
		}

		EndSerialize(os);
	}

	void PrintCycleSchema()
	{
		// Level number of each successive step of the cycle
		vector<int> schema;
		Level* lastStoredLevel = nullptr;
		StoreCycleSchema(this->_fineLevel, schema, lastStoredLevel);

		for (int levelNumber = 0; levelNumber < this->NumberOfLevels(); levelNumber++)
		{
			for (int stepLevel : schema)
				Utils::Log() << (stepLevel == levelNumber ? " o" : "  ");
			Utils::Log() << endl;
		}
		Utils::Log() << endl;
	}

private:
	void StoreCycleSchema(Level* level, vector<int>& schema, Level*& lastStoredLevel)
	{
		if (lastStoredLevel != level)
		{
			schema.push_back(level->Number);
			lastStoredLevel = level;
		}

		if (!level->IsCoarsestLevel())
		{
			for (int i = 0; i < this->WLoops; ++i)
			{
				StoreCycleSchema(level->CoarserLevel, schema, lastStoredLevel);
				if (level->CoarserLevel->IsCoarsestLevel())
					break;
			}

			if (lastStoredLevel != level)
			{
				schema.push_back(level->Number);
				lastStoredLevel = level;
			}
		}
	}

public:
	virtual ~Multigrid()
	{
		delete CoarseSolver; // first: on a level redistributed onto several processes, it uses their communicator, which the levels own
		delete _fineLevel;
	}
};