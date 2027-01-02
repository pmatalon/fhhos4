#include <random>
#include <gtest/gtest.h>
#include <sstream>
#include <Eigen/Cholesky>
#include <Eigen/SparseCholesky>
#include "ProgramArgumentsDefaults.h"
#include "Solver/AlgebraicSolverFactory.h"
#include "support/CartesianHybridSystem.h"
#include "support/Kronecker.h"
#include "support/PartitionedSystem.h"

using namespace fhhos4_tests;

namespace
{
	const Communicator& World()
	{
		return Communicator::Current();
	}

	// U-AMG preconditioning FCG, with the library's defaults (library/Solver.cpp): K-cycle, block Chebyshev of the fourth
	// kind of degree 2, Cholesky on the coarsest level. A non-symmetric matrix: GCR (outside and in the K-cycle), the l1
	// hybrid block Gauss-Seidel, LU. configure: changes the arguments, if not null.
	struct UAMGWithFCG
	{
		unique_ptr<UncondensedAMG> Multigrid;
		unique_ptr<IterativeSolver> Krylov;

		UAMGWithFCG(int dim, int faceDegree, int cellBlockSize, int faceBlockSize, double tolerance, bool symmetric = true, const function<void(ProgramArguments&)>& configure = nullptr)
		{
			ProgramArguments args;
			args.Solver.Tolerance = tolerance;
			args.Solver.MaxIterations = 200;
			args.Solver.PrintIterationResults = false;
			MultigridArguments& mg = args.Solver.MG;
			mg.Cycle = CycleType::K;
			mg.KCycleKrylov = symmetric ? KrylovMethod::FCG : KrylovMethod::GCR;
			mg.PreSmoother = UncondensedAMGDefaultPreSmoother(symmetric, ReproducibilityMode::None);
			mg.PostSmoother = SmootherType::Default;
			mg.PreSmoothingIterations = 2;
			mg.PostSmoothingIterations = 2;
			mg.CoarseningFactor = 3.8;
			mg.CoarseSolverCode = symmetric ? "ch" : "lu";
			ApplyUncondensedAMGDefaults(mg, faceDegree, true, false, true);
			if (configure)
				configure(args);
			ExportModule out;
			Multigrid.reset(AlgebraicSolverFactory::CreateUncondensedAMG(args, dim, faceDegree, false, cellBlockSize, faceBlockSize, faceBlockSize, out, AlgebraicSolverFactory::AlgebraicCoarseSolvers(dim, out)));
			if (symmetric)
			{
				auto fcg = make_unique<FlexibleConjugateGradient>(1);
				fcg->ResidualRecomputation = 20;
				fcg->Precond = SolverPreconditioner(Multigrid.get());
				Krylov = std::move(fcg);
			}
			else
			{
				auto gcr = make_unique<GeneralizedConjugateResidual>();
				gcr->Precond = SolverPreconditioner(Multigrid.get());
				Krylov = std::move(gcr);
			}
			Krylov->Tolerance = tolerance;
			Krylov->MaxIterations = 200;
			Krylov->PrintIterationResults = false;
		}
	};

	// GatheredOnRoot::SolveWith() in precision T through group (a Communicator or a GatherOnRootByNodes of all the
	// processes), on rows of nOwned rows on each process: the process 0 (or each target of a GatherOnRootByNodes, the
	// first processes) sees the rows of its processes at their global numbers, in rank order, the targets all of them;
	// the result goes back to their owners
	template <typename T, class Group>
	void ExpectGathersInRankOrder(const Group& group, BigNumber nOwned)
	{
		IndexMap rows(World(), nOwned);
		VectorOf<T> x(nOwned);
		for (BigNumber i = 0; i < nOwned; i++)
			x[i] = T(rows.Begin + i);
		vector<T> received;
		VectorOf<T> y = GatheredOnRoot::SolveWith<T>(group, x, [&](const Eigen::Map<const VectorOf<T>>& all)
		{
			received.assign(all.data(), all.data() + all.rows());
			return VectorOf<T>(2 * all);
		});
		GlobalNumber first = World().ExclusiveScan((GlobalNumber)received.size()); // the targets are the first processes
		EXPECT_EQ(World().Sum((GlobalNumber)received.size()), rows.GlobalSize);
		for (size_t g = 0; g < received.size(); g++)
			EXPECT_EQ(received[g], T(first + g));
		ASSERT_EQ(y.rows(), nOwned);
		for (BigNumber i = 0; i < nOwned; i++)
			EXPECT_EQ(y[i], 2 * x[i]);
	}

	// The solve of the Cartesian system partitioned among the processes (singular: the pure Neumann one, the right-hand
	// side onto its image) by U-AMG preconditioning FCG (GCR if not symmetric), configured by configure: the solution
	// gathered on all the processes, the iterations, the levels, the log
	struct PartitionedRun
	{
		Vector X;
		int Iterations;
		int Levels;
		bool LevelsInSinglePrecision;
		string Log;
	};

	// inspect: after the solve, on the multigrid, if not null
	PartitionedRun SolvePartitioned(const PartitionedSystem& system, bool symmetric, bool singular, const function<void(ProgramArguments&)>& configure, const function<void(UncondensedAMG&)>& inspect = nullptr)
	{
		Vector cellOnes = Vector::Ones(system.Cells->NOwned), faceOnes = Vector::Ones(system.Faces->NOwned);
		SparseMatrix A_TF = system.A_TF.LocalColumns();
		SparseMatrix A_FT; // non-symmetric: the rows of the local faces, the columns of the own cells
		if (!symmetric)
		{
			DistributedMatrix ownA_FT = DistributedMatrix::FromGlobalColumns(system.Faces, *system.Cells, SparseMatrix(system.Global.A_FT.middleRows(system.Faces->Begin, system.Faces->NOwned)), 1, 1);
			A_FT = ownA_FT.RowsWithGhosts(*system.A_TF.ColMap, *system.Cells);
		}
		Vector b = Vector::LinSpaced(system.Faces->NOwned, 1, 2);
		if (singular) // onto the image (the orthogonal of the constants)
			b.array() -= World().Sum(b.sum()) / system.Faces->GlobalSize;
		ostringstream log;
		ostream* savedLog = Utils::LogStream;
		Utils::LogStream = &log;
		UAMGWithFCG solver(2, 0, 1, 1, 1e-10, symmetric, configure);
		solver.Multigrid->SingularMatrix = singular;
		solver.Krylov->Setup(system.S, system.A_TT, A_TF, A_FT, system.A_TF.ColMap, cellOnes, faceOnes);
		Vector x = solver.Krylov->Solve(b);
		if (inspect)
			inspect(*solver.Multigrid);
		Utils::LogStream = savedLog;
		EXPECT_TRUE(solver.Krylov->IterationCount < solver.Krylov->MaxIterations);
		vector<double> all = World().AllGatherV(vector<double>(x.data(), x.data() + x.rows()));
		return { Eigen::Map<Vector>(all.data(), all.size()), solver.Krylov->IterationCount, solver.Multigrid->NumberOfLevels(), solver.Multigrid->LevelsInSinglePrecision(), log.str() };
	}

	// The first level redistributed onto fewer processes (Level::Redistributed), null if none
	Level* RedistributedLevel(Multigrid& multigrid)
	{
		Level* level = multigrid.FineLevel();
		while (level && !level->Redistributed)
			level = level->CoarserLevel;
		return level;
	}

	// The operator (in double) of the first redistributed level, gathered from its processes in rank order, on the
	// process 0 (empty elsewhere); processes: on its processes, how many they are (0 elsewhere)
	SparseMatrix RedistributedOperator(Multigrid& multigrid, int& processes)
	{
		Level* level = RedistributedLevel(multigrid);
		SparseMatrix A;
		processes = 0;
		if (!level || !level->OnThisProcess())
			return A;
		if (!level->IsDistributed())
		{
			processes = 1;
			return *level->OperatorMatrix;
		}
		processes = level->DistributedOperator->Comm().Size();
		GatheredOnRoot gathered(*level->DistributedOperator, [&](const SparseMatrix& M) { A = M; });
		return A;
	}

	// The rows of the first h-level of the Cartesian system, gathered by stage 1 at half the rows of the finest level per
	// process; CoarseLevelMinRowsPerProcess a third of them (rounded up) gathers it from 3 processes on, and 2 processes
	// would still coarsen it
	int ThirdOfTheFirstHLevel(const PartitionedSystem& system, bool symmetric, bool singular)
	{
		GlobalNumber rows = 0;
		SolvePartitioned(system, symmetric, singular, [&](ProgramArguments& args)
		{
			args.Solver.MG.CoarseLevelMinRowsPerProcess = (int)(system.Faces->GlobalSize / (2 * World().Size()));
			args.Solver.MG.RedistributeCoarseLevels = true;
		}, [&](UncondensedAMG& amg) { rows = RedistributedLevel(amg)->NUnknowns(); });
		return (int)((rows + 2) / 3);
	}

	// The targets of a GatherOnRootByNodes of groups of groupSize processes that accepts them all: the first processes of
	// the group of the process 0, one per group
	int ExpectedTargets(int groupSize)
	{
		int nGroups = (World().Size() + groupSize - 1) / groupSize;
		return min(nGroups, min(groupSize, World().Size()));
	}

	Vector DirectSolution(const SparseMatrix& S, const Vector& b)
	{
		ColMajorSparseMatrix colMajor = S;
		return Eigen::SimplicialLDLT<ColMajorSparseMatrix>(colMajor).solve(b);
	}
}

// The distributed U-AMG (each process aggregates its cells) on the Cartesian system partitioned in strips or blocks:
// the solution of the direct solver, in about as many iterations as on one process
TEST(DistributedUAMG, CartesianSystem)
{
	ostream silent(nullptr);
	ostream* savedLog = Utils::LogStream;
	Utils::LogStream = &silent;
	for (PartitionShape shape : { PartitionShape::Strips, PartitionShape::Blocks })
	{
		int n = 100;
		CartesianHybridSystem global(n, 0);
		PartitionedSystem system(global, n, shape, World());
		Vector b = Vector::Ones(system.Global.S.rows()); // the permuted system

		// One process: the sequential code on the whole system
		int sequentialIterations;
		Vector sequentialSolution;
		{
			CurrentCommunicator self(system.Self);
			UAMGWithFCG solver(2, 0, 1, 1, 1e-10);
			Vector ones = Vector::Ones(system.Global.A_TT.rows()), facesOnes = Vector::Ones(system.Global.S.rows());
			solver.Krylov->Setup(system.Global.S, system.Global.A_TT, system.Global.A_TF, SparseMatrix(), SparseMatrix(), ones, facesOnes);
			sequentialSolution = solver.Krylov->Solve(b);
			sequentialIterations = solver.Krylov->IterationCount;
		}

		UAMGWithFCG solver(2, 0, 1, 1, 1e-10);
		Vector cellOnes = Vector::Ones(system.Cells->NOwned), faceOnes = Vector::Ones(system.Faces->NOwned);
		SparseMatrix A_TF = system.A_TF.LocalColumns();
		solver.Krylov->Setup(system.S, system.A_TT, A_TF, SparseMatrix(), system.A_TF.ColMap, cellOnes, faceOnes);
		Vector localB = b.segment(system.Faces->Begin, system.Faces->NOwned);
		Vector x = solver.Krylov->Solve(localB);
		int iterations = solver.Krylov->IterationCount;

		vector<double> local(x.data(), x.data() + x.rows());
		vector<double> all = World().AllGatherV(local);
		Vector solution = Eigen::Map<Vector>(all.data(), all.size());
		Vector exact = DirectSolution(system.Global.S, b);
		EXPECT_LE((solution - exact).norm(), 1e-8 * exact.norm()) << "shape " << (int)shape;
		if (World().Size() == 1) // the distributed code on one process: the sequential one, up to the product by the lower triangle of S
		{
			EXPECT_EQ(iterations, sequentialIterations);
			EXPECT_LE((solution - sequentialSolution).norm(), 1e-12 * exact.norm());
		}
		EXPECT_LE(iterations, sequentialIterations + 4) << "shape " << (int)shape << ", " << World().Size() << " processes";
		EXPECT_GE(solver.Multigrid->NumberOfLevels(), 3);
		if (World().IsRoot())
			cout << "\t" << World().Size() << " processes, " << (shape == PartitionShape::Strips ? "strips" : "blocks") << ": " << iterations << " iterations (" << sequentialIterations << " on one), " << solver.Multigrid->NumberOfLevels() << " levels" << endl;
	}
	Utils::LogStream = savedLog;
}

// GatheredOnRoot::SolveWith(), the transfers of a coarse level gathered on the process 0 (Multigrid::
// RedistributeCoarseLevels): in rank order there, back on the owners, in both precisions; with the first process empty;
// by the gather of Communicator and in two hops (GatherOnRootByNodes): the groups of the nodes (one here), and the
// groups forced to 2 processes (several, the last one shorter on 3) and to 1
TEST(DistributedUAMG, GatherAndScatterOnRoot)
{
	GatherOnRootByNodes byNodes(World());
	GatherOnRootByNodes byTwo(World(), 2);
	GatherOnRootByNodes byOne(World(), 1);
	for (bool firstProcessEmpty : { false, true })
	{
		BigNumber nOwned = firstProcessEmpty && World().IsRoot() ? 0 : 3 + World().Rank();
		ExpectGathersInRankOrder<double>(World(), nOwned);
		ExpectGathersInRankOrder<float>(World(), nOwned);
		for (const GatherOnRootByNodes* gather : { &byNodes, &byTwo, &byOne })
		{
			ExpectGathersInRankOrder<double>(*gather, nOwned);
			ExpectGathersInRankOrder<float>(*gather, nOwned);
		}
	}
}

// GatherOnRootByNodes onto several targets (Multigrid::RedistributeCoarseLevelsOnFirstNode): the groups forced to 1-4
// processes, the first processes of the group of the process 0 the targets, one per group (2 on 3 or 4 processes by
// groups of 2; on 8, 2 by groups of 2, two groups each, and of 4); each the rows of consecutive processes in rank order,
// the targets all of them, the results back on the owners; with the first process empty; the targets refused by
// ontoTargets: the process 0 alone
TEST(DistributedUAMG, GatherAndScatterOnTargets)
{
	for (int groupSize : { 1, 2, 3, 4 })
	{
		for (bool accepted : { true, false })
		{
			int asked = 0;
			GatherOnRootByNodes gather(World(), groupSize, [&](int nTargets) { asked = nTargets; return accepted; });
			int nTargets = accepted ? ExpectedTargets(groupSize) : 1;
			EXPECT_EQ(asked, ExpectedTargets(groupSize) > 1 ? ExpectedTargets(groupSize) : 0) << "groups of " << groupSize;
			EXPECT_EQ(gather.IsRoot(), World().Rank() < nTargets) << "groups of " << groupSize;
			if (gather.IsRoot())
				EXPECT_EQ(gather.Targets().Size(), nTargets) << "groups of " << groupSize;
			for (bool firstProcessEmpty : { false, true })
			{
				BigNumber nOwned = firstProcessEmpty && World().IsRoot() ? 0 : 3 + World().Rank();
				ExpectGathersInRankOrder<double>(gather, nOwned);
				ExpectGathersInRankOrder<float>(gather, nOwned);
			}
		}
	}
}

// RedistributeCoarseLevels: the coarsest level gathered on the process 0 (at most MatrixMaxSizeForCoarsestLevel rows:
// not coarsened there), assembled there from the local matrices of the cells of all the processes, solved by Eigen's
// factorization there; against the coarsest level on the processes, whose
// matrix the coarse solver gathers on the process 0 for the same factorization (the reproducible mode OnFixedNThreads,
// both): the same levels and iterations, the solutions equal up to the order of the sums of the coarse operator (on the
// process 0 by cells in rank order; on the processes, the rows of the ghosts added to their owners'). Symmetric or not,
// in double or mixed precision (the coarsest level in single precision, solved in double), the K- and V-cycles, singular
// (the pure Neumann system: SingularSolver on the process 0, the solutions compared up to the constants), the first
// process empty; MUMPS on the process 0 alone against MUMPS on one process of the coarse matrix gathered there.
TEST(DistributedUAMG, CoarsestLevelGatheredOnRoot)
{
	if (World().Size() == 1)
		GTEST_SKIP() << "several processes";
	int n = 100;
	for (PartitionShape shape : { PartitionShape::Blocks, PartitionShape::StripsWithFirstProcessEmpty })
	{
		for (bool symmetric : { true, false })
		{
			for (bool singular : { false, true })
			{
				if (singular && !symmetric) // SingularSolver: a symmetric matrix
					continue;
				CartesianHybridSystem global(n, symmetric ? 0 : 0.5, singular);
				PartitionedSystem system(global, n, shape, World());

				// The variants: mixed precision, the V-cycle, MUMPS (on the process 0 alone; not gathered, on one of the
				// processes, its group's root: below CoarseSolverMaxRowsPerProcess; outside the reproducible modes)
				struct Variant { bool MixedPrecision; CycleType Cycle; bool MUMPS; };
				for (Variant variant : { Variant{ false, CycleType::K, false }, Variant{ true, CycleType::K, false }, Variant{ false, CycleType::V, false }, Variant{ false, CycleType::K, true } })
				{
					int iterations[2], levels[2];
					Vector solutions[2];
					for (bool redistribute : { false, true })
					{
						PartitionedRun run = SolvePartitioned(system, symmetric, singular, [&](ProgramArguments& args)
						{
							args.Solver.Reproducibility = variant.MUMPS ? ReproducibilityMode::None : ReproducibilityMode::OnFixedNThreads;
							args.Solver.MG.UAMGMixedPrecision = variant.MixedPrecision;
							args.Solver.MG.Cycle = variant.Cycle;
							if (variant.MUMPS)
								args.Solver.MG.CoarseSolverCode = symmetric ? "mumpsch" : "mumpslu";
							args.Solver.MG.RedistributeCoarseLevels = redistribute;
						});
						if (symmetric && variant.MixedPrecision)
							EXPECT_TRUE(run.LevelsInSinglePrecision);
						if (World().IsRoot()) // the coarsest level gathered or not
							EXPECT_EQ(run.Log.find("Gathered operator") != string::npos, redistribute);
						iterations[redistribute] = run.Iterations;
						levels[redistribute] = run.Levels;
						solutions[redistribute] = run.X;
					}
					string name = string(shape == PartitionShape::Blocks ? "blocks" : "strips, the first process empty") + (symmetric ? ", symmetric" : ", non-symmetric")
						+ (singular ? ", singular" : "") + (variant.MixedPrecision ? ", mixed precision" : "") + (variant.Cycle == CycleType::V ? ", V-cycle" : "") + (variant.MUMPS ? ", MUMPS" : "");
					Vector difference = solutions[1] - solutions[0];
					if (singular)
						difference.array() -= difference.mean();
					EXPECT_EQ(iterations[1], iterations[0]) << name;
					EXPECT_EQ(levels[1], levels[0]) << name;
					EXPECT_LE(difference.norm(), 1e-10 * solutions[0].norm()) << name;
					if (World().IsRoot())
						cout << "\t" << World().Size() << " processes, " << name << ": " << iterations[1] << " iterations (" << iterations[0] << " not gathered), " << levels[1] << " levels, difference " << difference.norm() / solutions[0].norm() << endl;
				}
			}
		}
	}
}

// RedistributeCoarseLevels above the coarsest level: CoarseLevelMinRowsPerProcess at half the rows of the finest level
// per process, so that the first h-level (about 5k rows) is gathered on the process 0, which coarsens it on as one
// process down to
// MatrixMaxSizeForCoarsestLevel and runs these levels at each visit. Against the switch off (the gathered level as the
// coarsest, on the processes, solved exactly): the same solution, more levels, as many on all the processes, a few
// more iterations (the V-cycle: against the same depth on the processes). Symmetric or not, singular (the compatibility condition and the pinned DoFs on the process 0), the
// first process empty; the K-cycle with and without its rule (KCycleMinimumOperatorReduction: the bytes of the levels
// of the process 0 read there only), in mixed precision (the levels of the process 0 in single precision), the V-cycle;
// in the reproducible mode OnFixedNThreads, bit for bit from run to run.
TEST(DistributedUAMG, CoarseLevelsOnRoot)
{
	if (World().Size() == 1)
		GTEST_SKIP() << "several processes";
	int n = 100;
	for (PartitionShape shape : { PartitionShape::Blocks, PartitionShape::StripsWithFirstProcessEmpty })
	{
		for (auto [symmetric, singular] : { pair{ true, false }, { false, false }, { true, true } })
		{
			CartesianHybridSystem global(n, symmetric ? 0 : 0.5, singular);
			PartitionedSystem system(global, n, shape, World());
			int minRowsPerProcess = (int)(system.Faces->GlobalSize / (2 * World().Size()));
			struct Variant { CycleType Cycle; double KCycleMinimumOperatorReduction; bool MixedPrecision; ReproducibilityMode Reproducibility; };
			for (Variant variant : { Variant{ CycleType::K, 0, false, ReproducibilityMode::None }, Variant{ CycleType::K, 2, false, ReproducibilityMode::None },
			                         Variant{ CycleType::K, 0, true, ReproducibilityMode::None }, Variant{ CycleType::V, 0, false, ReproducibilityMode::None },
			                         Variant{ CycleType::K, 2, false, ReproducibilityMode::OnFixedNThreads } })
			{
				auto configure = [&](bool redistribute)
				{
					return [&, redistribute](ProgramArguments& args)
					{
						args.Solver.Reproducibility = variant.Reproducibility;
						args.Solver.MG.UAMGMixedPrecision = variant.MixedPrecision;
						args.Solver.MG.Cycle = variant.Cycle;
						args.Solver.MG.KCycleMinimumOperatorReduction = variant.KCycleMinimumOperatorReduction;
						args.Solver.MG.CoarseLevelMinRowsPerProcess = minRowsPerProcess;
						args.Solver.MG.MatrixMaxSizeForCoarsestLevel = 200; // several levels on the process 0
						args.Solver.MG.RedistributeCoarseLevels = redistribute;
					};
				};
				PartitionedRun off = SolvePartitioned(system, symmetric, singular, configure(false));
				PartitionedRun on = SolvePartitioned(system, symmetric, singular, configure(true));
				// The V-cycle loses the exact solve of the gathered level (a V-cycle on rank 0's levels instead): its
				// iterations against the same depth on the processes (CoarseLevelMinRowsPerProcess 1), as many (2026-12-31:
				// 31-40 there)
				PartitionedRun reference = off;
				if (variant.Cycle == CycleType::V)
					reference = SolvePartitioned(system, symmetric, singular, [&](ProgramArguments& args) { configure(false)(args); args.Solver.MG.CoarseLevelMinRowsPerProcess = 1; });
				string name = string(shape == PartitionShape::Blocks ? "blocks" : "strips, the first process empty") + (symmetric ? ", symmetric" : ", non-symmetric")
					+ (singular ? ", singular" : "") + (variant.Cycle == CycleType::V ? ", V-cycle" : "") + (variant.KCycleMinimumOperatorReduction > 0 ? ", K-cycle rule" : "")
					+ (variant.MixedPrecision ? ", mixed precision" : "") + (variant.Reproducibility != ReproducibilityMode::None ? ", reproducible" : "");
				Vector difference = on.X - off.X;
				if (singular)
					difference.array() -= difference.mean();
				EXPECT_LE(difference.norm(), 1e-7 * off.X.norm()) << name;
				EXPECT_GT(on.Levels, off.Levels) << name;
				EXPECT_EQ(World().Min(on.Levels), World().Max(on.Levels)) << name;
				EXPECT_LE(on.Iterations, reference.Iterations + 4) << name;
				if (symmetric && variant.MixedPrecision)
					EXPECT_TRUE(on.LevelsInSinglePrecision) << name;
				if (variant.Reproducibility != ReproducibilityMode::None)
				{
					PartitionedRun again = SolvePartitioned(system, symmetric, singular, configure(true));
					EXPECT_TRUE((again.X.array() == on.X.array()).all()) << name;
				}
				if (World().IsRoot())
					cout << "\t" << World().Size() << " processes, " << name << ": " << on.Iterations << " iterations, " << on.Levels << " levels (" << off.Iterations << " and "
						<< off.Levels << " not gathered), difference " << difference.norm() / off.X.norm() << endl;
			}
		}
	}
}

// RedistributeCoarseLevelsOnFirstNode: the coarse level redistributed onto the first processes of the group of the
// process 0, one per group (the groups forced to RedistributionGroupSize consecutive ranks: several on one machine),
// coarsened there in distributed passes, then gathered onto the process 0 (stage 1 from them), which coarsens it down to
// MatrixMaxSizeForCoarsestLevel. CoarseLevelMinRowsPerProcess a third of the rows of the first h-level: stage 1 gathers
// that level (from 3 processes on), which 2 targets still coarsen. Against stage 1 (the switch off): the operator of the
// redistributed level, gathered in rank order, the same up to the order of the sums (the global numbering unchanged);
// the same solution, the iterations within 2 (the K-cycle; -1 to +2 on 3-8 processes, 2027-01-02: the levels under it
// differ, each target aggregating its cells), as many levels on all the processes. Symmetric,
// non-symmetric, singular, the first process empty; with the K-cycle rule, in mixed precision, reproducible (bit for bit
// from run to run). One target (a single group; one process per group): stage 1's results, bit for bit.
TEST(DistributedUAMG, CoarseLevelsOnTargets)
{
	if (World().Size() == 1)
		GTEST_SKIP() << "several processes";
	int n = 100;
	for (PartitionShape shape : { PartitionShape::Blocks, PartitionShape::StripsWithFirstProcessEmpty })
	{
		for (auto [symmetric, singular] : { pair{ true, false }, { false, false }, { true, true } })
		{
			CartesianHybridSystem global(n, symmetric ? 0 : 0.5, singular);
			PartitionedSystem system(global, n, shape, World());
			int minRowsPerProcess = ThirdOfTheFirstHLevel(system, symmetric, singular);
			struct Variant { double KCycleMinimumOperatorReduction; bool MixedPrecision; ReproducibilityMode Reproducibility; };
			for (Variant variant : { Variant{ 0, false, ReproducibilityMode::None }, Variant{ 2, false, ReproducibilityMode::None }, Variant{ 0, true, ReproducibilityMode::None },
			                         Variant{ 2, false, ReproducibilityMode::OnFixedNThreads } })
			{
				auto configure = [&](bool onFirstNode, int groupSize)
				{
					return [&, onFirstNode, groupSize](ProgramArguments& args)
					{
						args.Solver.Reproducibility = variant.Reproducibility;
						args.Solver.MG.UAMGMixedPrecision = variant.MixedPrecision;
						args.Solver.MG.KCycleMinimumOperatorReduction = variant.KCycleMinimumOperatorReduction;
						args.Solver.MG.CoarseLevelMinRowsPerProcess = minRowsPerProcess;
						args.Solver.MG.MatrixMaxSizeForCoarsestLevel = 200; // several levels on the process 0
						args.Solver.MG.RedistributeCoarseLevels = true;
						args.Solver.MG.RedistributeCoarseLevelsOnFirstNode = onFirstNode;
						args.Solver.MG.RedistributionGroupSize = groupSize;
					};
				};
				int processes;
				SparseMatrix stage1Operator;
				auto keepOperator = [&](SparseMatrix& A) { return [&](UncondensedAMG& amg) { if (!variant.MixedPrecision) A = RedistributedOperator(amg, processes); }; };
				PartitionedRun stage1 = SolvePartitioned(system, symmetric, singular, configure(false, 0), keepOperator(stage1Operator));
				vector<int> groupSizes = { 1, 2, 4 };
				if (World().Size() > 4)
					groupSizes.push_back(World().Size()); // a single group
				for (int groupSize : groupSizes)
				{
					int nTargets = ExpectedTargets(groupSize);
					SparseMatrix stage2Operator;
					processes = 0;
					PartitionedRun stage2 = SolvePartitioned(system, symmetric, singular, configure(true, groupSize), keepOperator(stage2Operator));
					string name = string(shape == PartitionShape::Blocks ? "blocks" : "strips, the first process empty") + (symmetric ? ", symmetric" : ", non-symmetric")
						+ (singular ? ", singular" : "") + (variant.KCycleMinimumOperatorReduction > 0 ? ", K-cycle rule" : "") + (variant.MixedPrecision ? ", mixed precision" : "")
						+ (variant.Reproducibility != ReproducibilityMode::None ? ", reproducible" : "") + ", groups of " + to_string(groupSize);
					if (World().IsRoot() && !variant.MixedPrecision)
					{
						EXPECT_EQ(processes, nTargets) << name;
						ASSERT_EQ(stage2Operator.rows(), stage1Operator.rows()) << name;
						EXPECT_LE((stage2Operator - stage1Operator).norm(), 1e-14 * stage1Operator.norm()) << name;
					}
					EXPECT_EQ(World().Min(stage2.Levels), World().Max(stage2.Levels)) << name;
					if (nTargets == 1)
					{
						EXPECT_TRUE((stage2.X.array() == stage1.X.array()).all()) << name;
						EXPECT_EQ(stage2.Iterations, stage1.Iterations) << name;
						EXPECT_EQ(stage2.Levels, stage1.Levels) << name;
						continue;
					}
					Vector difference = stage2.X - stage1.X;
					if (singular)
						difference.array() -= difference.mean();
					EXPECT_LE(difference.norm(), 1e-7 * stage1.X.norm()) << name;
					EXPECT_LE(abs(stage2.Iterations - stage1.Iterations), 2) << name;
					if (symmetric && variant.MixedPrecision)
						EXPECT_TRUE(stage2.LevelsInSinglePrecision) << name;
					if (variant.Reproducibility != ReproducibilityMode::None)
					{
						PartitionedRun again = SolvePartitioned(system, symmetric, singular, configure(true, groupSize));
						EXPECT_TRUE((again.X.array() == stage2.X.array()).all()) << name;
					}
					if (World().IsRoot())
						cout << "\t" << World().Size() << " processes, " << name << ": " << nTargets << " targets, " << stage2.Iterations << " iterations, " << stage2.Levels << " levels ("
							<< stage1.Iterations << " and " << stage1.Levels << " on the process 0 alone), difference " << difference.norm() / stage1.X.norm() << endl;
				}
			}
		}
	}
}

// RedistributeCoarseLevelsOnFirstNode with the coarsening stopped at the level redistributed onto 2 targets
// (NumberOfMeshes 2: a stop the rule doesn't predict, as a stalled aggregation): that level the coarsest there, solved
// by the distributed coarse solver on their communicator (MUMPS; in the reproducible mode, gathered on their first
// process and factorized there; singular: SingularSolver on them). Against stage 1 (that level the coarsest on the
// process 0): the same operator, solved exactly, so the same iterations and solution. Symmetric, non-symmetric,
// singular, the first process empty, mixed precision (the coarsest in single precision, its copy in double).
TEST(DistributedUAMG, CoarsestLevelOnTargets)
{
	if (World().Size() < 3)
		GTEST_SKIP() << "2 targets: 3 processes or more";
	int n = 100;
	for (PartitionShape shape : { PartitionShape::Blocks, PartitionShape::StripsWithFirstProcessEmpty })
	{
		for (auto [symmetric, singular] : { pair{ true, false }, { false, false }, { true, true } })
		{
			CartesianHybridSystem global(n, symmetric ? 0 : 0.5, singular);
			PartitionedSystem system(global, n, shape, World());
			int minRowsPerProcess = ThirdOfTheFirstHLevel(system, symmetric, singular);
			struct Variant { bool MixedPrecision; ReproducibilityMode Reproducibility; };
			for (Variant variant : { Variant{ false, ReproducibilityMode::None }, Variant{ true, ReproducibilityMode::None }, Variant{ false, ReproducibilityMode::OnFixedNThreads } })
			{
				PartitionedRun runs[2];
				int processes = 0;
				for (bool onFirstNode : { false, true })
				{
					runs[onFirstNode] = SolvePartitioned(system, symmetric, singular, [&](ProgramArguments& args)
					{
						args.Solver.Reproducibility = variant.Reproducibility;
						args.Solver.MG.UAMGMixedPrecision = variant.MixedPrecision;
						args.Solver.MG.NumberOfMeshes = 2;
						args.Solver.MG.CoarseLevelMinRowsPerProcess = minRowsPerProcess;
						args.Solver.MG.RedistributeCoarseLevels = true;
						args.Solver.MG.RedistributeCoarseLevelsOnFirstNode = onFirstNode;
						args.Solver.MG.RedistributionGroupSize = 2;
					}, [&](UncondensedAMG& amg)
					{
						Level* level = RedistributedLevel(amg);
						EXPECT_TRUE(level->IsCoarsestLevel());
						if (onFirstNode && level->OnThisProcess())
							processes = level->IsDistributed() ? level->DistributedOperator->Comm().Size() : 1; // the coarsest: its operator in double (SetupCoarseSolver())
					});
				}
				string name = string(shape == PartitionShape::Blocks ? "blocks" : "strips, the first process empty") + (symmetric ? ", symmetric" : ", non-symmetric")
					+ (singular ? ", singular" : "") + (variant.MixedPrecision ? ", mixed precision" : "") + (variant.Reproducibility != ReproducibilityMode::None ? ", reproducible" : "");
				if (World().IsRoot())
					EXPECT_EQ(processes, 2) << name;
				Vector difference = runs[1].X - runs[0].X;
				if (singular)
					difference.array() -= difference.mean();
				EXPECT_EQ(runs[1].Iterations, runs[0].Iterations) << name;
				EXPECT_EQ(runs[1].Levels, runs[0].Levels) << name;
				EXPECT_LE(difference.norm(), 1e-10 * runs[0].X.norm()) << name;
				if (World().IsRoot())
					cout << "\t" << World().Size() << " processes, " << name << ": " << runs[1].Iterations << " iterations, " << runs[1].Levels << " levels (" << runs[0].Iterations
						<< " on the process 0), difference " << difference.norm() / runs[0].X.norm() << endl;
			}
		}
	}
}

// RedistributeCoarseLevels with more near null space functions than the constants (as in DistributedLibrary.
// NearNullSpaceBeyondTheConstants: the Cartesian system ⊗ dense blocks, 2D, k = l = 1, 6 DoFs per cell and 4 per face,
// 2 components and a third function): the first h-level under the level of the functions (blocks of 3 DoFs, on which
// the functions are the constants of 3 components) gathered on the process 0 and coarsened on there. Singular (the
// pure Neumann system, whose kernel the 3 functions span, mixed; on the cells, their exact values -A_TT^-1 A_TF): the
// compatibility condition and the 3 pinned DoFs on the process 0. Against the switch off: the same solution, more
// levels, a few more iterations; with an empty first process. Then RedistributeCoarseLevelsOnFirstNode (the k = 1
// case: the redistribution under the p-levels), that level coarsened on 2 targets: against stage 1, the operator of the
// redistributed level, the solution, the iterations within 2 (on 2 processes, one target: stage 1's bit for bit).
TEST(DistributedUAMG, CoarseLevelsOnRootWithNearNullSpace)
{
	if (World().Size() == 1)
		GTEST_SKIP() << "several processes";
	int n = 60;
	// The dense blocks: C_TT symmetric positive definite, G = C_TF^T C_TT^-1 C_TF (the condensed operator is S ⊗ G),
	// H on the DoF 3 of each face (out of the near kernel, which the 3 functions then span)
	std::mt19937 generator(6);
	std::uniform_real_distribution<double> coefficient(0.5, 1);
	Eigen::MatrixXd B = Eigen::MatrixXd::NullaryExpr(6, 6, [&]() { return coefficient(generator); });
	Eigen::MatrixXd C_TT = B * B.transpose() + 6 * Eigen::MatrixXd::Identity(6, 6);
	Eigen::MatrixXd C_TF = Eigen::MatrixXd::NullaryExpr(6, 4, [&]() { return coefficient(generator); });
	Eigen::MatrixXd G = C_TF.transpose() * C_TT.llt().solve(C_TF);
	Eigen::MatrixXd H = Eigen::MatrixXd::Zero(4, 4);
	H(3, 3) = 4 * G.diagonal().maxCoeff();
	for (bool singular : { false, true })
	{
		for (PartitionShape shape : { PartitionShape::Blocks, PartitionShape::StripsWithFirstProcessEmpty })
		{
			CartesianHybridSystem global(n, 0, singular);
			PartitionedSystem system(global, n, shape, World());
			const IndexMap& cells = *system.Cells;
			const IndexMap& faces = *system.Faces;
			SparseMatrix A_TT = Kron(system.Global.A_TT, C_TT), A_TF = Kron(system.Global.A_TF, C_TF);
			SparseMatrix identity(faces.GlobalSize, faces.GlobalSize);
			identity.setIdentity();
			SparseMatrix S = Kron(system.Global.S, G) + Kron(identity, H);
			// The functions: the DoFs 0, 1 (the constants of the 2 components) and 2 of each cell and face
			Eigen::MatrixXd cellFunctions = Eigen::MatrixXd::Zero(6 * cells.GlobalSize, 3), faceFunctions = Eigen::MatrixXd::Zero(4 * faces.GlobalSize, 3);
			for (Eigen::Index t = 0; t < (Eigen::Index)cells.GlobalSize; t++)
				cellFunctions.block(6 * t, 0, 3, 3).setIdentity();
			for (Eigen::Index f = 0; f < (Eigen::Index)faces.GlobalSize; f++)
				faceFunctions.block(4 * f, 0, 3, 3).setIdentity();
			Vector b = Vector::LinSpaced(4 * faces.NOwned, 1, 2);
			if (singular)
			{
				Eigen::Matrix3d mix;
				mix << 1, 0, 0.5, 0.3, 1, -0.2, 0.7, 0.4, 1;
				faceFunctions *= mix;
				cellFunctions = -Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>>(Eigen::SparseMatrix<double>(A_TT)).solve(Eigen::MatrixXd(A_TF * faceFunctions));
				for (int c = 0; c < 3; c++) // onto the image: orthogonal to the DoF c of all the faces
				{
					double mean = World().Sum(b(Eigen::seqN(c, faces.NOwned, 4)).sum()) / faces.GlobalSize;
					b(Eigen::seqN(c, faces.NOwned, 4)).array() -= mean;
				}
			}
			DistributedMatrix ownS = DistributedMatrix::FromGlobalColumns(system.Faces, faces, SparseMatrix(S.middleRows(4 * faces.Begin, 4 * faces.NOwned)), 4, 4);
			DistributedMatrix ownA_TF = DistributedMatrix::FromGlobalColumns(system.Cells, faces, SparseMatrix(A_TF.middleRows(6 * cells.Begin, 6 * cells.NOwned)), 6, 4);
			SparseMatrix ownA_TT = A_TT.block(6 * cells.Begin, 6 * cells.Begin, 6 * cells.NOwned, 6 * cells.NOwned);
			SparseMatrix localA_TF = ownA_TF.LocalColumns();
			Vector cellOnes = Vector::Ones(cells.NOwned), faceOnes = Vector::Ones(faces.NOwned);
			int minRowsPerProcess = (int)(3 * faces.GlobalSize / (2 * World().Size())); // the gather under the level of the functions (3 rows per face)

			// groupSize: RedistributeCoarseLevelsOnFirstNode by groups of groupSize processes (0: off)
			auto solve = [&](int minRows, bool redistribute, int groupSize, const function<void(UncondensedAMG&)>& inspect) -> PartitionedRun
			{
				ostream silent(nullptr);
				ostream* savedLog = Utils::LogStream;
				Utils::LogStream = &silent;
				UAMGWithFCG solver(2, 1, 6, 4, 1e-10, true, [&](ProgramArguments& args)
				{
					args.Solver.MG.CoarseLevelMinRowsPerProcess = minRows;
					args.Solver.MG.MatrixMaxSizeForCoarsestLevel = 200; // several levels on the process 0
					args.Solver.MG.RedistributeCoarseLevels = redistribute;
					args.Solver.MG.RedistributeCoarseLevelsOnFirstNode = groupSize > 0;
					args.Solver.MG.RedistributionGroupSize = groupSize;
				});
				solver.Multigrid->VectorComponents = 2;
				solver.Multigrid->SingularMatrix = singular;
				solver.Multigrid->CellNearNullSpace = cellFunctions.middleRows(6 * cells.Begin, 6 * cells.NOwned);
				solver.Multigrid->FaceNearNullSpace = faceFunctions.middleRows(4 * faces.Begin, 4 * faces.NOwned);
				solver.Krylov->Setup(ownS, ownA_TT, localA_TF, SparseMatrix(), ownA_TF.ColMap, cellOnes, faceOnes);
				Vector x = solver.Krylov->Solve(b);
				if (inspect)
					inspect(*solver.Multigrid);
				Utils::LogStream = savedLog;
				EXPECT_TRUE(solver.Krylov->IterationCount < solver.Krylov->MaxIterations);
				vector<double> all = World().AllGatherV(vector<double>(x.data(), x.data() + x.rows()));
				return { Eigen::Map<Vector>(all.data(), all.size()), solver.Krylov->IterationCount, solver.Multigrid->NumberOfLevels(), false, "" };
			};
			auto relativeDifference = [&](const Vector& x, const Vector& reference)
			{
				Vector difference = x - reference;
				if (singular) // up to the kernel: the DoFs 0..2 of the faces constant
				{
					for (int c = 0; c < 3; c++)
						difference(Eigen::seqN(c, faces.GlobalSize, 4)).array() -= difference(Eigen::seqN(c, faces.GlobalSize, 4)).mean();
				}
				return difference.norm() / reference.norm();
			};
			string name = string(shape == PartitionShape::Blocks ? "blocks" : "strips, the first process empty") + (singular ? ", singular" : "");

			GlobalNumber firstHLevelRows = 0; // the rows of the level gathered on the process 0
			PartitionedRun off = solve(minRowsPerProcess, false, 0, nullptr);
			PartitionedRun on = solve(minRowsPerProcess, true, 0, [&](UncondensedAMG& amg) { firstHLevelRows = RedistributedLevel(amg)->NUnknowns(); });
			double difference = relativeDifference(on.X, off.X);
			EXPECT_LE(difference, 1e-7) << name;
			EXPECT_GT(on.Levels, off.Levels) << name;
			EXPECT_EQ(World().Min(on.Levels), World().Max(on.Levels)) << name;
			EXPECT_LE(on.Iterations, off.Iterations + 3) << name;
			if (World().IsRoot())
				cout << "\t" << World().Size() << " processes, " << name << ": " << on.Iterations << " iterations, " << on.Levels << " levels (" << off.Iterations << " and " << off.Levels
					<< " not gathered), difference " << difference << endl;

			// RedistributeCoarseLevelsOnFirstNode by groups of 2 processes (2 targets from 3 processes on), that level
			// coarsened on them (CoarseLevelMinRowsPerProcess a third of its rows): against stage 1, the operator of the
			// redistributed level (its blocks of 3 rows renumbered), the same solution, the iterations within 2 (as above)
			int processes = 0;
			SparseMatrix stage1Operator, stage2Operator;
			PartitionedRun stage1 = solve((int)((firstHLevelRows + 2) / 3), true, 0, [&](UncondensedAMG& amg) { stage1Operator = RedistributedOperator(amg, processes); });
			PartitionedRun stage2 = solve((int)((firstHLevelRows + 2) / 3), true, 2, [&](UncondensedAMG& amg) { stage2Operator = RedistributedOperator(amg, processes); });
			if (World().IsRoot())
			{
				EXPECT_EQ(processes, ExpectedTargets(2)) << name;
				ASSERT_EQ(stage2Operator.rows(), stage1Operator.rows()) << name;
				EXPECT_LE((stage2Operator - stage1Operator).norm(), 1e-14 * stage1Operator.norm()) << name;
			}
			difference = relativeDifference(stage2.X, stage1.X);
			EXPECT_LE(difference, ExpectedTargets(2) > 1 ? 1e-7 : 0) << name;
			EXPECT_LE(abs(stage2.Iterations - stage1.Iterations), ExpectedTargets(2) > 1 ? 2 : 0) << name;
			EXPECT_EQ(World().Min(stage2.Levels), World().Max(stage2.Levels)) << name;
			if (World().IsRoot())
				cout << "\t" << World().Size() << " processes, " << name << ": " << ExpectedTargets(2) << " targets, " << stage2.Iterations << " iterations, " << stage2.Levels << " levels ("
					<< stage1.Iterations << " and " << stage1.Levels << " on the process 0 alone), difference " << difference << endl;
		}
	}
}
