// Regression tests for solver configurations that used to crash, and for the argument
// defaulting. Unlike the paper tests, they don't check reference iteration counts: they check
// that the runs complete and converge, on small in-house meshes.
#include <gtest/gtest.h>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#include "support/RunHelper.h"

using namespace fhhos4_tests;

#ifdef ENABLE_2D
namespace
{
	ProgramArguments SquareCartArgs(int k, int n)
	{
		ProgramArguments args;
		args.Problem.GeoCode = "square";
		args.Discretization.Mesher = "inhouse";
		args.Discretization.MeshCode = "cart";
		args.Discretization.N = n;
		args.Discretization.PolyDegree = k + 1;
		return args;
	}
}

// With the K-cycle (and FCG preconditioned by a multigrid), the post-smoother must return Ax.
// The forward Gauss-Seidel (used for 'gs', and for 'bgs' when the block size is 1, i.e. k=0
// on faces in 2D) returned an empty Ax, which made FCG segfault. The default post-smoother
// ('rbgs', backward) was not affected. A small coarse-size gives several levels, so that the
// FCG of the K-cycle is actually used (with 2 levels, the coarse level is solved directly).
class ForwardPostSmootherTest : public ::testing::TestWithParam<std::string>
{
};

//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -k 0 -n 64 -coarse-size 10 -smoothers gs,gs -s {mg -cycle K,1,1|fcgmg|uamg|aggregamg}
TEST_P(ForwardPostSmootherTest, Converges)
{
	std::string solverCode = GetParam();

	ProgramArguments args = SquareCartArgs(0, 64);
	args.Solver.SolverCode = solverCode;
	args.Solver.MG.MatrixMaxSizeForCoarsestLevel = 10;
	args.Solver.MG.PreSmoother = SmootherType::GaussSeidel;
	args.Solver.MG.PostSmoother = SmootherType::GaussSeidel;
	bool defaultCycle = true; // the AMGs default to the K-cycle
	if (solverCode == "mg")
	{
		args.Solver.MG.Cycle = CycleType::K;
		args.Solver.MG.PreSmoothingIterations = 1;
		args.Solver.MG.PostSmoothingIterations = 1;
		defaultCycle = false;
	}

	ProgramResults results = RunDiffusionHHO(args, defaultCycle);
	EXPECT_GT(results.IterationCount, 0);
	EXPECT_LE(results.IterationCount, 50);
}

INSTANTIATE_TEST_SUITE_P(SquareCart, ForwardPostSmootherTest,
	::testing::Values("mg", "fcgmg", "uamg", "aggregamg"));

// A post-smoother without iterations is not set up: the hybrid Gauss-Seidel then read its null matrix when the cycle
// asked whether it computes the residual (segfault).
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -k 0 -n 32 -s fcguamg -smoothers hbgs,hrbgs -cycle K,1,0
TEST(SolverRegression, HybridGaussSeidelWithoutPostSmoothing)
{
	ProgramArguments args = SquareCartArgs(0, 32);
	args.Solver.SolverCode = "fcguamg";
	args.Solver.MG.PreSmoother = SmootherType::HybridBlockGaussSeidel;
	args.Solver.MG.PostSmoother = SmootherType::HybridBackwardBlockGaussSeidel;
	args.Solver.MG.Cycle = CycleType::K;
	args.Solver.MG.PreSmoothingIterations = 1;
	args.Solver.MG.PostSmoothingIterations = 0;

	ProgramResults results = RunDiffusionHHO(args, false);
	EXPECT_GT(results.IterationCount, 0);
	EXPECT_LE(results.IterationCount, 50);
}

// The drawing of the W-cycle in the console used a fixed width of 50 steps, and corrupted the
// heap beyond (7 levels).
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -s mg -cycle W,1,1 -k 0 -n 128 -coarse-size 10
TEST(SolverRegression, WCycleWithManyLevels)
{
	ProgramArguments args = SquareCartArgs(0, 128);
	args.Solver.SolverCode = "mg";
	args.Solver.MG.Cycle = CycleType::W;
	args.Solver.MG.WLoops = 2;
	args.Solver.MG.PreSmoothingIterations = 1;
	args.Solver.MG.PostSmoothingIterations = 1;
	args.Solver.MG.MatrixMaxSizeForCoarsestLevel = 10;

	ProgramResults results = RunDiffusionHHO(args, false);
	EXPECT_GT(results.IterationCount, 0);
	EXPECT_LE(results.IterationCount, 20);
}

// A direct solver as preconditioner was cast into an IterativeSolver, which made FCG segfault.
// Being exact, it makes (F)CG and GCR converge in 1 iteration.
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -k 1 -n 16 -s {cg|fcg|gcr} -preconditioner {ch|lu}
class DirectPreconditionerTest : public ::testing::TestWithParam<std::tuple<std::string, std::string>>
{
};

TEST_P(DirectPreconditionerTest, ConvergesInOneIteration)
{
	auto [solverCode, preconditionerCode] = GetParam();

	ProgramArguments args = SquareCartArgs(1, 16);
	args.Solver.SolverCode = solverCode;
	args.Solver.PreconditionerCode = preconditionerCode;

	ProgramResults results = RunDiffusionHHO(args);
	EXPECT_EQ(results.IterationCount, 1);
}

INSTANTIATE_TEST_SUITE_P(SquareCart, DirectPreconditionerTest, ::testing::Combine(
	::testing::Values("cg", "fcg", "gcr"),
	::testing::Values("ch", "lu")));

// GCR (for non-symmetric matrices) preconditioned by the AMGs with the K-cycle, which then iterates with GCR on the
// coarse levels, on symmetric matrices: it minimizes the residual norm where FCG minimizes the energy norm of the error,
// so it converges in about as many iterations as FCG (0 to 3 more measured, in 2D and 3D).
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -k {0|1} -n 32 -s {fcg|gcr}{uamg|aggregamg} -smoothers bgs
class GCRTest : public ::testing::TestWithParam<std::tuple<int, std::string>>
{
};

TEST_P(GCRTest, AsFastAsFCG)
{
	auto [k, preconditionerCode] = GetParam();
	auto run = [&](const std::string& krylov)
	{
		ProgramArguments args = SquareCartArgs(k, 32);
		args.Solver.SolverCode = krylov + preconditionerCode;
		args.Solver.MG.PreSmoother = SmootherType::BlockGaussSeidel; // -smoothers bgs
		return RunDiffusionHHO(args).IterationCount;
	};
	int fcg = run("fcg");
	int gcr = run("gcr");
	EXPECT_GT(gcr, 0);
	EXPECT_LE(gcr, fcg + 3) << "FCG: " << fcg << " iterations";
}

INSTANTIATE_TEST_SUITE_P(SquareCart, GCRTest, ::testing::Values(
	std::make_tuple(0, "uamg"), std::make_tuple(1, "uamg"), std::make_tuple(2, "uamg"), std::make_tuple(0, "aggregamg")),
	[](const ::testing::TestParamInfo<GCRTest::ParamType>& info)
	{
		return "k" + std::to_string(std::get<0>(info.param)) + "_" + std::get<1>(info.param);
	});

// With the default solver, the prolongations requiring the Galerkin operator (-prolong 4, 5)
// must enable it (with a warning), instead of failing (4) or running without it (5).
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -prolong {4|5}
class GalerkinProlongationDefaultsTest : public ::testing::TestWithParam<int>
{
};

TEST_P(GalerkinProlongationDefaultsTest, DefaultSolverEnablesGalerkinOperator)
{
	ProgramArguments args = SquareCartArgs(0, 16);
	args.Solver.MG.ProlongationCode = GetParam();

	ApplyProgramArgumentDefaults(args);

	EXPECT_EQ(args.Solver.SolverCode, "mg");
	EXPECT_TRUE(args.Solver.MG.UseGalerkinOperator);
	EXPECT_EQ(static_cast<int>(args.Solver.MG.GMG_H_Prolong), GetParam());
}

// With an explicit -s mg, they must be rejected without -g 1.
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -s mg -prolong {4|5}
TEST_P(GalerkinProlongationDefaultsTest, ExplicitMultigridRequiresGalerkinOperator)
{
	ProgramArguments args = SquareCartArgs(0, 16);
	args.Solver.SolverCode = "mg";
	args.Solver.MG.ProlongationCode = GetParam();

	EXPECT_PRED_FORMAT2(::testing::IsSubstring, "you must also use the Galerkin operator", ErrorMessage([&] { ApplyProgramArgumentDefaults(args); }));
}

INSTANTIATE_TEST_SUITE_P(Prolongation, GalerkinProlongationDefaultsTest, ::testing::Values(4, 5));

// U-AMG at k >= 1: the default hp-coarsening strategy is p, then h. h only at k=0, and for the other solvers.
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -k {0|1|2} -s {fcguamg|mg}
class UAMGHPCoarseningDefaultsTest : public ::testing::TestWithParam<int>
{
};

TEST_P(UAMGHPCoarseningDefaultsTest, PThenHAtHighOrder)
{
	int k = GetParam();
	ProgramArguments uamg = SquareCartArgs(k, 16);
	uamg.Solver.SolverCode = "fcguamg";
	ApplyProgramArgumentDefaults(uamg);
	EXPECT_TRUE(uamg.Solver.MG.HP_CS == (k == 0 ? HP_CoarsStgy::H_only : HP_CoarsStgy::P_then_H));

	ProgramArguments mg = SquareCartArgs(k, 16);
	mg.Solver.SolverCode = "mg";
	ApplyProgramArgumentDefaults(mg);
	EXPECT_TRUE(mg.Solver.MG.HP_CS == HP_CoarsStgy::H_only);
}

INSTANTIATE_TEST_SUITE_P(HPCoarsening, UAMGHPCoarseningDefaultsTest, ::testing::Values(0, 1, 2));

// An explicit -hp-cs is kept.
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -k 2 -s fcguamg -hp-cs h
TEST(UAMGHPCoarseningDefaults, ExplicitStrategyKept)
{
	ProgramArguments args = SquareCartArgs(2, 16);
	args.Solver.SolverCode = "fcguamg";
	args.Solver.MG.HP_CS = HP_CoarsStgy::H_only;

	ApplyProgramArgumentDefaults(args, true, true, true, true, true, false);

	EXPECT_TRUE(args.Solver.MG.HP_CS == HP_CoarsStgy::H_only);
}

// The default smoothers: for U-AMG on a symmetric matrix, the library's block Chebyshev of degree 2 (its post-smoother
// the same), whose results don't depend on the numbers of threads and processes; the degree of an explicit -cycle is
// kept; the library's l1 hybrid block Gauss-Seidel for a non-symmetric matrix (the l1 block Gauss-Seidel, sequential
// in each process, with -reproducibility on-any-nthreads, which refuses the hybrid smoothers), block Gauss-Seidel
// for the other multigrids; an explicit -smoothers is kept.
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -k 1 -s {fcguamg [-cycle K,1,1]|gcruamg -uamg-nonsym|mg|fcguamg -smoothers bgs} [-reproducibility on-fixed-nthreads|on-any-nthreads]
TEST(UAMGSmootherDefaults, ChebyshevOnSymmetricMatrices)
{
	auto defaults = [](const std::string& solverCode, auto set, bool defaultCycle = true)
	{
		ProgramArguments args = SquareCartArgs(1, 16);
		args.Solver.SolverCode = solverCode;
		set(args);
		ApplyProgramArgumentDefaults(args, true, true, defaultCycle);
		return args.Solver.MG;
	};
	auto none = [](ProgramArguments&) {};
	MultigridArguments uamg = defaults("fcguamg", none);
	EXPECT_TRUE(uamg.PreSmoother == SmootherType::BlockChebyshevFourthKind);
	EXPECT_TRUE(uamg.PostSmoother == SmootherType::Default); // the adjoint: the same
	EXPECT_EQ(uamg.PreSmoothingIterations, 2);
	EXPECT_EQ(uamg.PostSmoothingIterations, 2);

	MultigridArguments cycle = defaults("fcguamg", [](ProgramArguments& a) { a.Solver.MG.Cycle = CycleType::K; }, false);
	EXPECT_TRUE(cycle.PreSmoother == SmootherType::BlockChebyshevFourthKind);
	EXPECT_EQ(cycle.PreSmoothingIterations, 1);

	MultigridArguments nonsym = defaults("gcruamg", [](ProgramArguments& a) { a.Solver.MG.UAMGNonsymmetric = true; });
	EXPECT_TRUE(nonsym.PreSmoother == SmootherType::L1HybridBlockGaussSeidel);
	EXPECT_TRUE(defaults("mg", none).PreSmoother == SmootherType::BlockGaussSeidel);
	EXPECT_TRUE(defaults("fcguamg", [](ProgramArguments& a) { a.Solver.MG.PreSmoother = SmootherType::BlockGaussSeidel; }).PreSmoother == SmootherType::BlockGaussSeidel);

	for (ReproducibilityMode mode : { ReproducibilityMode::OnFixedNThreads, ReproducibilityMode::OnAnyNThreads })
	{
		bool anyNThreads = mode == ReproducibilityMode::OnAnyNThreads;
		MultigridArguments sym = defaults("fcguamg", [mode](ProgramArguments& a) { a.Solver.Reproducibility = mode; });
		EXPECT_TRUE(sym.PreSmoother == SmootherType::BlockChebyshevFourthKind) << ReproducibilityCodes[(unsigned)mode];
		EXPECT_EQ(sym.PreSmoothingIterations, 2) << ReproducibilityCodes[(unsigned)mode];
		MultigridArguments reproducibleNonsym = defaults("gcruamg", [mode](ProgramArguments& a) { a.Solver.MG.UAMGNonsymmetric = true; a.Solver.Reproducibility = mode; });
		EXPECT_TRUE(reproducibleNonsym.PreSmoother == (anyNThreads ? SmootherType::L1BlockGaussSeidel : SmootherType::L1HybridBlockGaussSeidel)) << ReproducibilityCodes[(unsigned)mode];
	}
	ProgramArguments hybrid = SquareCartArgs(1, 16);
	hybrid.Solver.SolverCode = "gcruamg";
	hybrid.Solver.MG.UAMGNonsymmetric = true;
	hybrid.Solver.MG.PreSmoother = SmootherType::BlockGaussSeidel;
	hybrid.Solver.MG.PostSmoother = SmootherType::L1HybridBackwardBlockGaussSeidel;
	hybrid.Solver.Reproducibility = ReproducibilityMode::OnAnyNThreads;
	EXPECT_PRED_FORMAT2(::testing::IsSubstring, "the results of the hybrid smoother 'l1hrbgs' depend on the number of threads", ErrorMessage([&] { ApplyProgramArgumentDefaults(hybrid); }));
	hybrid.Solver.Reproducibility = ReproducibilityMode::OnFixedNThreads;
	EXPECT_EQ(ErrorMessage([&] { ApplyProgramArgumentDefaults(hybrid); }), "");
}

// U-AMG with bases where the constant function does not have coordinate 1 (orthonormal: sqrt(|T|) on a cell, sqrt(|F|)
// on a face), on a mesh graded towards the center (cells 1e5 times smaller there). The coarsening of the paper assumes
// that the constant has the same coordinate in all the bases: without the rescaling of UncondensedLevel::CoarsenMesh(),
// FCG stopped at its 200 iterations, or the coarse operator overflowed (orthonormal faces only). 14-18 iterations with
// the default bases.
//   ./bin/fhhos4 -geo 2D/square4quadrants_tri_localref.geo -tc kellogg -n 16 -k {0|1} -s fcguamg -smoothers bgs -e-ogb {3|1} -f-ogb {3|1} -no-cache
class UAMGConstantRescalingTest : public ::testing::TestWithParam<std::tuple<int, int, int>>
{
};

namespace
{
	ProgramArguments KelloggLocalRefArgs(int k, int elemOrthogonalization, int faceOrthogonalization)
	{
		ProgramArguments args;
		args.Problem.GeoCode = "2D/square4quadrants_tri_localref.geo";
		args.Problem.TestCaseCode = "kellogg";
		args.Discretization.N = 16;
		args.Discretization.PolyDegree = k + 1;
		args.Discretization.OrthogonalizeElemBasesCode = elemOrthogonalization;
		args.Discretization.OrthogonalizeFaceBasesCode = faceOrthogonalization;
		args.Solver.SolverCode = "fcguamg";
		args.Solver.MG.PreSmoother = SmootherType::BlockGaussSeidel; // -smoothers bgs
		args.Actions.UseCache = false; // -no-cache
		return args;
	}
}

TEST_P(UAMGConstantRescalingTest, Converges)
{
	auto [k, elemOrthogonalization, faceOrthogonalization] = GetParam();
	ProgramResults results = RunDiffusionHHO(KelloggLocalRefArgs(k, elemOrthogonalization, faceOrthogonalization));
	EXPECT_GT(results.IterationCount, 0);
	EXPECT_LE(results.IterationCount, 25);
}

INSTANTIATE_TEST_SUITE_P(Kellogg, UAMGConstantRescalingTest, ::testing::Values(
	std::make_tuple(0, 3, 3), std::make_tuple(0, 3, 1), std::make_tuple(0, 1, 3),
	std::make_tuple(1, 3, 3), std::make_tuple(1, 3, 1), std::make_tuple(1, 1, 3)));

// The coarsening prolongation HarmonicExtensionOrInject (-coarsening-prolong 10): on the faces interior to an aggregate,
// the local solve of their rows of the operator, which converts no cell value into face values (no trace of the coarse
// cells, whose coefficients 1 assume the same coordinate of the constant in the cell and face bases). The problem of
// UAMGConstantRescalingTest, with its bases and the default ones.
//   ./bin/fhhos4 -geo 2D/square4quadrants_tri_localref.geo -tc kellogg -n 16 -k {0|1} -s fcguamg -smoothers bgs -coarsening-prolong 10 -e-ogb {3|1} -f-ogb {3|1} -no-cache
class UAMGHarmonicExtensionTest : public ::testing::TestWithParam<std::tuple<int, int, int>>
{
};

TEST_P(UAMGHarmonicExtensionTest, Converges)
{
	auto [k, elemOrthogonalization, faceOrthogonalization] = GetParam();
	ProgramArguments args = KelloggLocalRefArgs(k, elemOrthogonalization, faceOrthogonalization);
	args.Solver.MG.CoarseningProlongationCode = (int)UAMGProlongation::HarmonicExtensionOrInject;

	ProgramResults results = RunDiffusionHHO(args);
	EXPECT_GT(results.IterationCount, 0);
	EXPECT_LE(results.IterationCount, 25);
}

INSTANTIATE_TEST_SUITE_P(Kellogg, UAMGHarmonicExtensionTest, ::testing::Values(
	std::make_tuple(0, 1, 1), std::make_tuple(0, 3, 3), std::make_tuple(0, 3, 1), std::make_tuple(0, 1, 3),
	std::make_tuple(1, 1, 1), std::make_tuple(1, 3, 3), std::make_tuple(1, 3, 1), std::make_tuple(1, 1, 3)));

// HarmonicExtensionOrInject is a coarsening prolongation, chained over the passes: refused with another multigrid
// prolongation.
//   ./bin/fhhos4 -geo square -mesh cart -mesher inhouse -k 0 -n 16 -s fcguamg -coarsening-prolong 10 -prolong 6
TEST(UAMGHarmonicExtension, OnlyChained)
{
	ProgramArguments args = SquareCartArgs(0, 16);
	args.Solver.SolverCode = "fcguamg";
	args.Solver.MG.CoarseningProlongationCode = (int)UAMGProlongation::HarmonicExtensionOrInject;
	args.Solver.MG.ProlongationCode = (int)UAMGProlongation::ReconstructSmoothedTraceOrInject;
	EXPECT_PRED_FORMAT2(::testing::IsSubstring, "(-coarsening-prolong) runs with", ErrorMessage([&] { RunDiffusionHHO(args); }));
}

#ifdef CGAL_ENABLED
namespace
{
	// Polygonal mesh built by agglomeration of a GMSH Cartesian mesh. The agglomeration depends on the
	// thread scheduling: run it under SequentialExecution for reproducible results.
	ProgramArguments SquarePolyArgs(FaceCoarseningStrategy faceCoarsening, int k, int n)
	{
		ProgramArguments args;
		args.Problem.GeoCode = "square";
		args.Discretization.MeshCode = "poly";
		args.Discretization.PolyMeshFaceCoarseningStgy = faceCoarsening;
		args.Discretization.N = n;
		args.Discretization.PolyDegree = k + 1;
		args.Actions.UseCache = false; // -no-cache
		return args;
	}
}

// With -polymesh-fcs n (the fine faces are kept), neighbouring polygons can share several faces.
// U-AMG listed such a neighbour once per shared face, and the ordering of the cells for the
// pairwise aggregation then wrote past the end of its array (heap corruption, crash).
// At k=1, with the default hp-coarsening (p, then h) and with the h-coarsening of the k=1 blocks (-hp-cs h).
//   ./bin/fhhos4 -geo square -mesh poly -polymesh-fcs n -k {0|1} -n 64 -s fcguamg -smoothers bgs [-hp-cs h] -threads 1 -no-cache
class PolygonalMeshUAMGTest : public ::testing::TestWithParam<std::tuple<int, bool>>
{
};

TEST_P(PolygonalMeshUAMGTest, Converges)
{
	auto [k, hOnly] = GetParam();
	SequentialExecution sequential;
	ProgramArguments args = SquarePolyArgs(FaceCoarseningStrategy::None, k, 64);
	args.Solver.SolverCode = "fcguamg";
	args.Solver.MG.PreSmoother = SmootherType::BlockGaussSeidel; // -smoothers bgs
	if (hOnly)
		args.Solver.MG.HP_CS = HP_CoarsStgy::H_only;

	ProgramResults results = RunDiffusionHHO(args, true, !hOnly);
	EXPECT_GT(results.IterationCount, 0);
	EXPECT_LE(results.IterationCount, 30);
}

INSTANTIATE_TEST_SUITE_P(SquarePoly, PolygonalMeshUAMGTest, ::testing::Values(
	std::make_tuple(0, false), std::make_tuple(1, false), std::make_tuple(1, true)));

// HarmonicExtensionOrInject on the same meshes: an aggregate of two polygons that share several faces has several
// removed faces, coupled to each other, whose rows are solved together (at k=1 with -hp-cs h: blocks of 2 DoFs).
//   ./bin/fhhos4 -geo square -mesh poly -polymesh-fcs n -k {0|1} -n 64 -s fcguamg -smoothers bgs -coarsening-prolong 10 [-hp-cs h] -threads 1 -no-cache
class PolygonalMeshHarmonicExtensionTest : public ::testing::TestWithParam<std::tuple<int, bool>>
{
};

TEST_P(PolygonalMeshHarmonicExtensionTest, Converges)
{
	auto [k, hOnly] = GetParam();
	SequentialExecution sequential;
	ProgramArguments args = SquarePolyArgs(FaceCoarseningStrategy::None, k, 64);
	args.Solver.SolverCode = "fcguamg";
	args.Solver.MG.PreSmoother = SmootherType::BlockGaussSeidel; // -smoothers bgs
	args.Solver.MG.CoarseningProlongationCode = (int)UAMGProlongation::HarmonicExtensionOrInject;
	if (hOnly)
		args.Solver.MG.HP_CS = HP_CoarsStgy::H_only;

	ProgramResults results = RunDiffusionHHO(args, true, !hOnly);
	EXPECT_GT(results.IterationCount, 0);
	EXPECT_LE(results.IterationCount, 30);
}

INSTANTIATE_TEST_SUITE_P(SquarePoly, PolygonalMeshHarmonicExtensionTest, ::testing::Values(
	std::make_tuple(0, false), std::make_tuple(1, true)));

// The default coarsening strategy of the geometric multigrid on polygonal meshes was the independent
// remeshing by GMSH (-cs m), which these meshes, built by agglomeration, don't support: the default
// is now the agglomeration coarsening (-cs n).
//   ./bin/fhhos4 -geo square -mesh poly -k {0|1} -n 64 -s mg -threads 1 -no-cache
class PolygonalMeshMultigridDefaultsTest : public ::testing::TestWithParam<int>
{
};

TEST_P(PolygonalMeshMultigridDefaultsTest, Converges)
{
	SequentialExecution sequential;
	ProgramArguments args = SquarePolyArgs(FaceCoarseningStrategy::InterfaceCollapsing, GetParam(), 64);
	args.Solver.SolverCode = "mg";

	ProgramArguments defaults = args;
	ApplyProgramArgumentDefaults(defaults);
	EXPECT_TRUE(defaults.Solver.MG.H_CS == H_CoarsStgy::AgglomerationCoarseningByFaceNeighbours);

	ProgramResults results = RunDiffusionHHO(args);
	EXPECT_GT(results.IterationCount, 0);
	EXPECT_LE(results.IterationCount, 30);
}

INSTANTIATE_TEST_SUITE_P(SquarePoly, PolygonalMeshMultigridDefaultsTest, ::testing::Values(0, 1));
#endif // CGAL_ENABLED
#endif // ENABLE_2D

// ThreadLocal: with schedule(static), the thread-local results taken in thread order follow the
// iteration order (the GMSH mesh import and the matrix assemblies rely on the static schedule).
// ThreadLocalCoeffs: each coefficient added in the loop is in the matrix.
class ThreadLocalTest : public ::testing::TestWithParam<std::tuple<BigNumber, int>>
{
protected:
	void TearDown() override { Parallelism::SetNThreads(0); }
};

TEST_P(ThreadLocalTest, ResultsFollowIterationOrder)
{
	auto [loopSize, nThreads] = GetParam();
	Parallelism::SetNThreads(nThreads);

	ThreadLocal<std::vector<BigNumber>> lists;
	#pragma omp parallel for schedule(static)
	for (BigNumber i = 0; i < loopSize; i++)
		lists.Local().push_back(i);

	std::vector<BigNumber> all;
	for (std::vector<BigNumber>& list : lists)
		all.insert(all.end(), list.begin(), list.end());
	ASSERT_EQ(all.size(), loopSize);
	for (BigNumber i = 0; i < loopSize; i++)
		EXPECT_EQ(all[i], i);
}

TEST_P(ThreadLocalTest, CoeffsFillMatrix)
{
	auto [n, nThreads] = GetParam();
	Parallelism::SetNThreads(nThreads);

	ThreadLocalCoeffs coeffs(n, 1);
	#pragma omp parallel for
	for (BigNumber i = 0; i < n; i++)
		coeffs.Local().Add(i, i, i + 1);

	SparseMatrix M(n, n);
	coeffs.Fill(M);
	EXPECT_EQ(M.nonZeros(), n);
	for (BigNumber i = 0; i < n; i++)
		EXPECT_DOUBLE_EQ(M.coeff(i, i), i + 1);
}

INSTANTIATE_TEST_SUITE_P(Sizes, ThreadLocalTest, ::testing::Combine(
	::testing::Values<BigNumber>(0, 3, 1000),
	::testing::Values(1, 4, 16)));

// SolverThreads: by default, at most one thread per physical core in the solvers (unless OMP_NUM_THREADS or OpenMP's
// binding is set), and the threads of the program back after them; a number of threads given to SetNThreads()
// (-threads) applies to the solvers too.
TEST(SolverThreadsTest, PhysicalCoresByDefault)
{
#ifdef _OPENMP
	Parallelism::SetNThreads(0);
	int nThreads = omp_get_max_threads();
	int cores = Parallelism::PhysicalCores();
#ifdef __linux__
	EXPECT_GE(cores, 1);
#endif
	EXPECT_LE(cores, omp_get_num_procs());
	{
		Parallelism::SolverThreads solverThreads;
		bool userSettings = getenv("OMP_NUM_THREADS") || omp_get_proc_bind() != omp_proc_bind_false;
		EXPECT_EQ(omp_get_max_threads(), userSettings || cores == 0 ? nThreads : std::min(nThreads, cores));
	}
	EXPECT_EQ(omp_get_max_threads(), nThreads);

	Parallelism::SetNThreads(3);
	{
		Parallelism::SolverThreads solverThreads;
		EXPECT_EQ(omp_get_max_threads(), 3);
	}
	EXPECT_EQ(omp_get_max_threads(), 3);

	Parallelism::RequestedSolverNThreads() = 2; // -solver-threads: the solver on 2, the rest on -threads' 3
	{
		Parallelism::SolverThreads solverThreads;
		EXPECT_EQ(omp_get_max_threads(), 2);
	}
	EXPECT_EQ(omp_get_max_threads(), 3);
	Parallelism::RequestedSolverNThreads() = 0;
	Parallelism::SetNThreads(0);
	EXPECT_EQ(omp_get_max_threads(), nThreads);
#endif
}

// A parallel loop nested in another one runs on the calling thread only: a ThreadLocal created
// inside the outer loop must have a value for it.
TEST(ThreadLocalNestedTest, CoeffsFillMatrix)
{
	const int nOuter = 32;
	const BigNumber n = 100;
	std::vector<double> traces(nOuter, 0);
	#pragma omp parallel for
	for (int k = 0; k < nOuter; k++)
	{
		ThreadLocalCoeffs coeffs(n, 1);
		#pragma omp parallel for
		for (BigNumber i = 0; i < n; i++)
			coeffs.Local().Add(i, i, k + 1);

		SparseMatrix M(n, n);
		coeffs.Fill(M);
		traces[k] = M.sum();
	}
	for (int k = 0; k < nOuter; k++)
		EXPECT_DOUBLE_EQ(traces[k], n * (k + 1)) << "k=" << k;
}
