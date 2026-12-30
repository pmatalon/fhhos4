#include <gtest/gtest.h>
#include <sstream>
#include <Eigen/SparseCholesky>
#include "ProgramArgumentsDefaults.h"
#include "Solver/AlgebraicSolverFactory.h"
#include "support/CartesianHybridSystem.h"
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

	// GatheredOnRoot::SolveWith() in precision T, on rows of nOwned rows on each process: the process 0 sees the rows of
	// each process at their global numbers, in rank order; the result goes back to their owners
	template <typename T>
	void ExpectGathersInRankOrder(BigNumber nOwned)
	{
		IndexMap rows(World(), nOwned);
		VectorOf<T> x(nOwned);
		for (BigNumber i = 0; i < nOwned; i++)
			x[i] = T(rows.Begin + i);
		VectorOf<T> y = GatheredOnRoot::SolveWith<T>(World(), x, [&](const Eigen::Map<const VectorOf<T>>& all)
		{
			EXPECT_EQ(all.rows(), rows.GlobalSize);
			for (Eigen::Index g = 0; g < all.rows(); g++)
				EXPECT_EQ(all[g], T(g));
			return VectorOf<T>(2 * all);
		});
		ASSERT_EQ(y.rows(), nOwned);
		for (BigNumber i = 0; i < nOwned; i++)
			EXPECT_EQ(y[i], 2 * x[i]);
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
// RedistributeCoarseLevels): in rank order there, back on the owners, in both precisions; with the first process empty
TEST(DistributedUAMG, GatherAndScatterOnRoot)
{
	for (bool firstProcessEmpty : { false, true })
	{
		BigNumber nOwned = firstProcessEmpty && World().IsRoot() ? 0 : 3 + World().Rank();
		ExpectGathersInRankOrder<double>(nOwned);
		ExpectGathersInRankOrder<float>(nOwned);
	}
}

// RedistributeCoarseLevels: the coarsest level gathered on the process 0, assembled there from the local matrices of the
// cells of all the processes, solved by Eigen's factorization there; against the coarsest level on the processes, whose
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
	ostream* savedLog = Utils::LogStream;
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

				// The variants: mixed precision, the V-cycle, MUMPS (on the process 0 alone; not gathered, on one of the
				// processes, its group's root: below CoarseSolverMaxRowsPerProcess; outside the reproducible modes)
				struct Variant { bool MixedPrecision; CycleType Cycle; bool MUMPS; };
				for (Variant variant : { Variant{ false, CycleType::K, false }, Variant{ true, CycleType::K, false }, Variant{ false, CycleType::V, false }, Variant{ false, CycleType::K, true } })
				{
					int iterations[2], levels[2];
					Vector solutions[2];
					for (bool redistribute : { false, true })
					{
						ostringstream log;
						Utils::LogStream = &log;
						UAMGWithFCG solver(2, 0, 1, 1, 1e-10, symmetric, [&](ProgramArguments& args)
						{
							args.Solver.Reproducibility = variant.MUMPS ? ReproducibilityMode::None : ReproducibilityMode::OnFixedNThreads;
							args.Solver.MG.UAMGMixedPrecision = variant.MixedPrecision;
							args.Solver.MG.Cycle = variant.Cycle;
							if (variant.MUMPS)
								args.Solver.MG.CoarseSolverCode = symmetric ? "mumpsch" : "mumpslu";
							args.Solver.MG.RedistributeCoarseLevels = redistribute;
						});
						solver.Multigrid->SingularMatrix = singular;
						solver.Krylov->Setup(system.S, system.A_TT, A_TF, A_FT, system.A_TF.ColMap, cellOnes, faceOnes);
						Vector x = solver.Krylov->Solve(b);
						Utils::LogStream = savedLog;
						EXPECT_TRUE(solver.Krylov->IterationCount < solver.Krylov->MaxIterations);
						if (symmetric && variant.MixedPrecision)
							EXPECT_TRUE(solver.Multigrid->LevelsInSinglePrecision());
						if (World().IsRoot()) // the coarsest level gathered or not
							EXPECT_EQ(log.str().find("Gathered operator") != string::npos, redistribute);
						iterations[redistribute] = solver.Krylov->IterationCount;
						levels[redistribute] = solver.Multigrid->NumberOfLevels();
						vector<double> all = World().AllGatherV(vector<double>(x.data(), x.data() + x.rows()));
						solutions[redistribute] = Eigen::Map<Vector>(all.data(), all.size());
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
