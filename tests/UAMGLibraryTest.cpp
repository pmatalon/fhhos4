// Tests of the library fhhos4 (library/), U-AMG for the codes that discretize the problem themselves.
// - UAMGLibraryProgram: the program runs U-AMG through the library (-s libuamg, fcglibuamg, gcrlibuamg), as an external
//   code calls it, and must get the iteration counts and solutions of the U-AMG compiled in the program (uamg, fcguamg,
//   gcruamg), including with L2-orthonormal bases, whose constant does not have coordinate 1. The program gives the
//   library the uncondensed system (the library condenses it and computes the cell unknowns), or, when it needs the
//   condensed system (the export of the linear system), solves it by the library on its condensed matrix (Solve(b, x)).
// - UAMGMixedPrecisionProgram: mixed precision (-uamg-mixed: the levels in single precision) against double precision,
//   with the Chebyshev smoothers; UAMGMixedPrecisionGaussSeidelProgram: with the Gauss-Seidel smoothers.
// - UAMGBlockCSRProgram: the operators in block CSR in double (-uamg-bcsr) against CSR.
// The cases vary the setup (bases, prolongations, p-coarsening, space); what acts the same in all of them is checked on
// the representative cases only (RepresentativeCases()): the Krylov methods other than FCG, and the library's path in
// the suites of mixed precision and block CSR.
// - UAMGLibrary: the public API alone (<fhhos4>), on a hybrid system built here.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseLU>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "fhhos4"
#include "Solver/LibraryParameters.h"
#include "support/Kronecker.h"
#include "support/RunHelper.h"

using namespace fhhos4_tests;

//------------------------------------------------------------------------------------------------------------------//
//                                         Through the program (-s libuamg)                                           //
//------------------------------------------------------------------------------------------------------------------//

struct LibraryCase
{
	std::string Name;
	std::string Geo;
	std::string Mesh;
	std::string Mesher; // "" for the default
	int N;
	int K;
	int BasesOrthogonalization; // -e-ogb and -f-ogb; -1 for the defaults
	P_CoarsStgy PCoarsening = P_CoarsStgy::Minus2; // -p-cs
	int CoarseningProlong = 0;                     // -coarsening-prolong (0: the default)
	bool PolynomialSpaceQ = false;                 // -poly-space q
};

inline std::ostream& operator<<(std::ostream& os, const LibraryCase& c)
{
	return os << c.Name;
}

// The program on the case with the solver solverCode. nonsymmetric: -uamg-nonsym; exportSystem: -export lsys (the program
// solves the condensed system), into a temporary directory; chebyshev: the Chebyshev smoothers of the fourth kind,
// degree 2 (the default for a symmetric matrix), otherwise block Gauss-Seidel (-smoothers bgs); mixedPrecision:
// -uamg-mixed; blockCSR: -uamg-bcsr.
ProgramResults RunCase(const LibraryCase& c, const std::string& solverCode, bool nonsymmetric = false, bool exportSystem = false,
                       bool chebyshev = false, bool mixedPrecision = false, bool blockCSR = false)
{
	ProgramArguments args;
	args.Problem.GeoCode = c.Geo;
	args.Discretization.MeshCode = c.Mesh;
	if (!c.Mesher.empty())
		args.Discretization.Mesher = c.Mesher;
	args.Discretization.N = c.N;
	args.Discretization.PolyDegree = c.K + 1;
	args.Discretization.UsePolynomialSpaceQ = c.PolynomialSpaceQ;
	if (c.BasesOrthogonalization != -1)
	{
		args.Discretization.OrthogonalizeElemBasesCode = c.BasesOrthogonalization;
		args.Discretization.OrthogonalizeFaceBasesCode = c.BasesOrthogonalization;
	}
	args.Solver.SolverCode = solverCode;
	args.Solver.MG.P_CS = c.PCoarsening;
	args.Solver.MG.CoarseningProlongationCode = c.CoarseningProlong;
	args.Solver.MG.UAMGNonsymmetric = nonsymmetric;
	if (exportSystem)
	{
		args.Actions.Export.LinearSystem = true;
		args.OutputDirectory = ::testing::TempDir();
	}
	if (chebyshev)
	{
		args.Solver.MG.PreSmoother = SmootherType::BlockChebyshevFourthKind;
		args.Solver.MG.PostSmoother = SmootherType::Default;
		args.Solver.MG.PreSmoothingIterations = 2;
		args.Solver.MG.PostSmoothingIterations = 2;
	}
	else
		args.Solver.MG.PreSmoother = SmootherType::BlockGaussSeidel; // -smoothers bgs
	args.Solver.MG.UAMGMixedPrecision = mixedPrecision;
	args.Solver.MG.UAMGBlockCSRStorage = blockCSR;
	args.Actions.UseCache = false;
	return RunDiffusionHHO(args);
}

class UAMGLibraryProgramTest : public ::testing::TestWithParam<std::tuple<LibraryCase, std::string>>
{
};

// The library code (libuamg, fcglibuamg, gcrlibuamg) against the program's (uamg, fcguamg, gcruamg), on the uncondensed
// system and on the condensed one (exportSystem)
TEST_P(UAMGLibraryProgramTest, SameAsProgram)
{
	auto [c, libraryCode] = GetParam();
	std::string programCode = libraryCode;
	programCode.replace(programCode.find("libuamg"), 7, "uamg");

	ProgramResults program = RunCase(c, programCode);
	EXPECT_GT(program.IterationCount, 0);
	EXPECT_LT(program.IterationCount, 200); // converged (default maximum: 200)
	for (bool exportSystem : { false, true })
	{
		ProgramResults library = RunCase(c, libraryCode, false, exportSystem);
		std::string label = libraryCode + (exportSystem ? " -export lsys" : "") + " vs " + programCode;
		EXPECT_EQ(library.IterationCount, program.IterationCount) << label;
		EXPECT_NEAR(library.L2Error, program.L2Error, 1e-6 * program.L2Error) << label;
	}
}

#ifdef ENABLE_2D
// U-AMG is a non-linear preconditioner: the library gives it with its FCG only, never to another Krylov solver
TEST(UAMGLibraryProgram, NotAPreconditionerOfTheConjugateGradient)
{
	ProgramArguments args;
	args.Problem.GeoCode = "square";
	args.Discretization.MeshCode = "tri";
	args.Discretization.N = 8;
	args.Discretization.PolyDegree = 1;
	args.Solver.SolverCode = "cglibuamg";
	args.Actions.UseCache = false;
	EXPECT_PRED_FORMAT2(::testing::IsSubstring, "libuamg can only be used alone or with -s fcg or gcr", ErrorMessage([&] { RunDiffusionHHO(args); }));
}
#endif

// -uamg-library-defaults: the library's default of each parameter of the method, but of the options given; without
// it, the program's values (the papers'). Refused with another solver than *libuamg.
TEST(UAMGLibraryProgram, LibraryDefaults)
{
	ProgramArguments args;
	args.Solver.SolverCode = "fcglibuamg";
	ApplyProgramArgumentDefaults(args);
	auto parameters = [&args]
	{
		fhhos4::Solver s;
		LibraryParameters::FromProgramArguments(s, args);
		return s;
	};
	const fhhos4::Solver defaults;
	EXPECT_NE(parameters().MixedPrecision, defaults.MixedPrecision); // the program's value

	args.Solver.UAMGLibraryDefaults = true;
	fhhos4::Solver s = parameters();
	EXPECT_EQ(s.Tolerance, defaults.Tolerance);
	EXPECT_EQ(s.MaxIterations, defaults.MaxIterations);
	EXPECT_EQ(s.Restart, defaults.Restart);
	EXPECT_EQ(s.Cycle, defaults.Cycle);
	EXPECT_EQ(s.PreSmoothingIterations, defaults.PreSmoothingIterations);
	EXPECT_EQ(s.PostSmoothingIterations, defaults.PostSmoothingIterations);
	EXPECT_EQ(s.PCoarsening, defaults.PCoarsening);
	EXPECT_EQ(s.Prolongation, defaults.Prolongation);
	EXPECT_EQ(s.PreSmoother, defaults.PreSmoother);
	EXPECT_EQ(s.PostSmoother, defaults.PostSmoother);
	EXPECT_EQ(s.KCycleMinimumOperatorReduction, defaults.KCycleMinimumOperatorReduction);
	EXPECT_EQ(s.CoarseningFactor, defaults.CoarseningFactor);
	EXPECT_EQ(s.CoarseMatrixMaxRows, defaults.CoarseMatrixMaxRows);
#if FHHOS4_MPI
	EXPECT_EQ(s.CoarseLevelMinRowsPerProcess, defaults.CoarseLevelMinRowsPerProcess);
	EXPECT_EQ(s.CoarseSolverMaxRowsPerProcess, defaults.CoarseSolverMaxRowsPerProcess);
	EXPECT_EQ(s.RedistributeCoarseLevels, defaults.RedistributeCoarseLevels);
	EXPECT_EQ(s.RedistributeCoarseLevelsOnFirstNode, defaults.RedistributeCoarseLevelsOnFirstNode);
#endif
	EXPECT_EQ(s.CoarseSolver, defaults.CoarseSolver);
	EXPECT_EQ(s.MixedPrecision, defaults.MixedPrecision);
	EXPECT_EQ(s.BlockCSRStorage, defaults.BlockCSRStorage);
	EXPECT_EQ(s.Reproducibility, defaults.Reproducibility);

	args.GivenOptions = { "coarsening-prolong" }; // -coarsening-prolong 6, the program's default
	s = parameters();
	EXPECT_EQ(s.Prolongation, fhhos4::Prolongation::Reconstruction);
	EXPECT_EQ(s.MixedPrecision, defaults.MixedPrecision);
#if FHHOS4_MPI
	// The same default in both: given, the program's value passed
	args.GivenOptions = { "redistribute-coarse-levels-on-first-node" };
	args.Solver.MG.RedistributeCoarseLevelsOnFirstNode = true;
	EXPECT_TRUE(parameters().RedistributeCoarseLevelsOnFirstNode);
#endif

	args.Solver.SolverCode = "fcguamg";
	EXPECT_PRED_FORMAT2(::testing::IsSubstring, "-uamg-library-defaults requires -s libuamg", ErrorMessage([&] { ApplyProgramArgumentDefaults(args); }));
}

std::vector<LibraryCase> LibraryCases()
{
	std::vector<LibraryCase> cases;
#ifdef ENABLE_2D
	cases.push_back({ "Square_tri_n16_k0", "square", "tri", "", 16, 0, -1 });
	cases.push_back({ "Square_tri_n16_k1", "square", "tri", "", 16, 1, -1 });
	cases.push_back({ "Square_tri_n16_k1_orthonormal", "square", "tri", "", 16, 1, 3 });
	// The p-coarsening straight to degree 0 (PCoarsening::ToZero), which differs from the default from k = 3
	cases.push_back({ "Square_tri_n16_k3_pcs0", "square", "tri", "", 16, 3, -1, P_CoarsStgy::DirectToLow });
	// The coarsening prolongation HarmonicExtensionOrInject (Prolongation::HarmonicExtension in the library)
	cases.push_back({ "Square_tri_n16_k1_orthonormal_harmonic", "square", "tri", "", 16, 1, 3, P_CoarsStgy::Minus2, (int)UAMGProlongation::HarmonicExtensionOrInject });
	// The space Q (-poly-space q, PolynomialSpace::Q in the library): blocks of Q^k, and a p-level Q^1 at k = 3
	cases.push_back({ "Square_cart_n16_k3_Q", "square", "cart", "inhouse", 16, 3, -1, P_CoarsStgy::Minus2, 0, true });
#endif
#ifdef ENABLE_3D
	cases.push_back({ "Cube_tetra_n8_k0", "cube", "tetra", "", 8, 0, -1 });
	cases.push_back({ "Cube_tetra_n8_k0_orthonormal", "cube", "tetra", "", 8, 0, 3 });
	cases.push_back({ "Cube_tetra_n8_k1_orthonormal", "cube", "tetra", "", 8, 1, 3 });
	cases.push_back({ "Cube_tetra_n8_k0_orthonormal_harmonic", "cube", "tetra", "", 8, 0, 3, P_CoarsStgy::Minus2, (int)UAMGProlongation::HarmonicExtensionOrInject });
	cases.push_back({ "Cube_cart_n8_k2", "cube", "cart", "inhouse", 8, 2, -1 });
	// n = 6: the assembly in Q^2 + P^3 is long (2 s at n = 8, the solve 0.1 s)
	cases.push_back({ "Cube_cart_n6_k2_Q", "cube", "cart", "inhouse", 6, 2, -1, P_CoarsStgy::Minus2, 0, true });
#endif
	return cases;
}

// Q^3 in 3D: faces of 16 DoFs (the kernels of block CSR for this size, in double and in single precision), and a p-level
// Q^1 between Q^3 and Q^0. Only in the suites of block CSR and of mixed precision, with FCG, in the program: the
// assembly is long (the reconstruction in Q^3 + P^4: 2.5 s for 125 cells, the solve 0.01 s). n = 5: on the mesh n = 4,
// the traces of the solution vanish on all the faces (the condensed right-hand side is rounding noise, which the
// condensations of the program and of the library don't round alike).
std::vector<LibraryCase> HighDegreeQCases()
{
	return { { "Cube_cart_n5_k3_Q", "cube", "cart", "inhouse", 5, 3, -1, P_CoarsStgy::Minus2, 0, true } };
}

// One 2D and one 3D case with faces of several DoFs (block CSR applies) and a p-level, on which the suites check what
// acts the same in all the cases: the Krylov methods other than FCG (in the solve; the cases vary the setup), and the
// library's path in the suites of its parameters MixedPrecision and BlockCSRStorage (passed on to the solver as the
// program's -uamg-mixed and -uamg-bcsr)
bool IsRepresentativeCase(const LibraryCase& c)
{
	return c.Name == "Square_tri_n16_k1" || c.Name == "Cube_tetra_n8_k1_orthonormal";
}

std::vector<LibraryCase> RepresentativeCases()
{
	std::vector<LibraryCase> cases;
	for (const LibraryCase& c : LibraryCases())
		if (IsRepresentativeCase(c))
			cases.push_back(c);
	return cases;
}

// Block CSR is a storage of the operators: one case per size of the face blocks and per p-level. Not at k = 0 (faces of
// one DoF on all the levels: the operators stay in CSR, UncondensedLevel::UsesBlockCSR()), nor the orthonormal variants
// of Square_tri_n16_k1 (the bases and the prolongation change the values, not the blocks; the level below is of
// degree 0).
std::vector<LibraryCase> BlockCSRCases()
{
	std::vector<LibraryCase> cases;
	for (const LibraryCase& c : LibraryCases())
		if (c.K > 0 && c.Name.rfind("Square_tri_n16_k1_orthonormal", 0) != 0) // the name doesn't start with it
			cases.push_back(c);
	return cases;
}

std::string CaseAndSolverName(const ::testing::TestParamInfo<std::tuple<LibraryCase, std::string>>& info)
{
	return std::get<0>(info.param).Name + "_" + std::get<1>(info.param);
}

INSTANTIATE_TEST_SUITE_P(UAMGLibraryProgram, UAMGLibraryProgramTest,
	::testing::Combine(::testing::ValuesIn(LibraryCases()), ::testing::Values("fcglibuamg")), CaseAndSolverName);
INSTANTIATE_TEST_SUITE_P(UAMGLibraryProgramKrylov, UAMGLibraryProgramTest,
	::testing::Combine(::testing::ValuesIn(RepresentativeCases()), ::testing::Values("gcrlibuamg", "libuamg")), CaseAndSolverName);

// U-AMG for a non-symmetric matrix (-uamg-nonsym: A_FT = A_TF^T given, all the blocks in full) on the symmetric matrix:
// it coarsens its symmetric part (itself) and computes the Galerkin products of the matrix, equal to the symmetric
// ones up to rounding: the iteration count and solution of the symmetric U-AMG, with GCR. In the program (gcruamg) and
// through the library (gcrlibuamg: SetupNonSym(), on the uncondensed and the condensed system).
class UAMGNonsymmetricProgramTest : public ::testing::TestWithParam<LibraryCase>
{
};

TEST_P(UAMGNonsymmetricProgramTest, SameAsSymmetric)
{
	LibraryCase c = GetParam();
	ProgramResults symmetric = RunCase(c, "gcruamg");
	EXPECT_GT(symmetric.IterationCount, 0);
	EXPECT_LT(symmetric.IterationCount, 200);
	for (auto [code, exportSystem] : { std::pair{ "gcruamg", false }, { "gcrlibuamg", false }, { "gcrlibuamg", true } })
	{
		ProgramResults nonsymmetric = RunCase(c, code, true, exportSystem);
		std::string label = std::string(code) + " -uamg-nonsym" + (exportSystem ? " -export lsys" : "");
		EXPECT_EQ(nonsymmetric.IterationCount, symmetric.IterationCount) << label;
		EXPECT_NEAR(nonsymmetric.L2Error, symmetric.L2Error, 1e-6 * symmetric.L2Error) << label;
	}
}

INSTANTIATE_TEST_SUITE_P(UAMGNonsymmetricProgram, UAMGNonsymmetricProgramTest, ::testing::ValuesIn(LibraryCases()),
	[](const ::testing::TestParamInfo<LibraryCase>& info) { return info.param.Name; });

// Mixed precision (-uamg-mixed: the levels in single precision; with the Chebyshev smoothers, which have a single
// precision version) against double precision in the program (fcguamg; gcruamg and uamg on the representative cases):
// the same levels (the setup in double), the iterations within 1 (equal here), the same L2 error up to the tolerance; on
// the representative cases, through the library (fcglibuamg..., on the uncondensed and the condensed system), the
// iterations and solution of the program
class UAMGMixedPrecisionProgramTest : public ::testing::TestWithParam<std::tuple<LibraryCase, std::string>>
{
};

// The mixed precision against the double precision in the program, and on the representative cases through the library
// against the program (chebyshev: the Chebyshev smoothers, otherwise -smoothers bgs; nonsymmetric: -uamg-nonsym)
void ExpectMixedPrecisionAsDouble(const LibraryCase& c, const std::string& programCode, bool chebyshev, bool nonsymmetric = false)
{
	std::string libraryCode = programCode;
	libraryCode.replace(libraryCode.find("uamg"), 4, "libuamg");
	std::string smoothers = std::string(chebyshev ? "" : " -smoothers bgs") + (nonsymmetric ? " -uamg-nonsym" : "");

	ProgramResults doublePrecision = RunCase(c, programCode, nonsymmetric, false, chebyshev, false);
	ProgramResults program = RunCase(c, programCode, nonsymmetric, false, chebyshev, true);
	EXPECT_LT(program.IterationCount, 200); // converged (default maximum: 200)
	EXPECT_NEAR(program.IterationCount, doublePrecision.IterationCount, 1) << programCode << smoothers;
	EXPECT_NEAR(program.L2Error, doublePrecision.L2Error, 1e-6 * doublePrecision.L2Error) << programCode << smoothers;
	if (!IsRepresentativeCase(c))
		return;
	for (bool exportSystem : { false, true })
	{
		ProgramResults library = RunCase(c, libraryCode, nonsymmetric, exportSystem, chebyshev, true);
		std::string label = libraryCode + (exportSystem ? " -export lsys" : "") + " vs " + programCode + smoothers + ", -uamg-mixed";
		EXPECT_EQ(library.IterationCount, program.IterationCount) << label;
		EXPECT_NEAR(library.L2Error, program.L2Error, 1e-6 * program.L2Error) << label;
	}
}

TEST_P(UAMGMixedPrecisionProgramTest, SameAsDoublePrecision)
{
	auto [c, programCode] = GetParam();
	ExpectMixedPrecisionAsDouble(c, programCode, true);
}

#ifdef ENABLE_3D
INSTANTIATE_TEST_SUITE_P(UAMGMixedPrecisionProgramQ, UAMGMixedPrecisionProgramTest,
	::testing::Combine(::testing::ValuesIn(HighDegreeQCases()), ::testing::Values("fcguamg")), CaseAndSolverName);
#endif

INSTANTIATE_TEST_SUITE_P(UAMGMixedPrecisionProgram, UAMGMixedPrecisionProgramTest,
	::testing::Combine(::testing::ValuesIn(LibraryCases()), ::testing::Values("fcguamg")), CaseAndSolverName);
INSTANTIATE_TEST_SUITE_P(UAMGMixedPrecisionProgramKrylov, UAMGMixedPrecisionProgramTest,
	::testing::Combine(::testing::ValuesIn(RepresentativeCases()), ::testing::Values("gcruamg", "uamg")), CaseAndSolverName);

// Mixed precision with the Gauss-Seidel smoothers (-smoothers bgs: the block Gauss-Seidel, scalar at degree 0, in block
// CSR in single precision on the levels whose faces have several DoFs), as with the Chebyshev ones; also on the
// non-symmetric path (-uamg-nonsym, gcruamg)
class UAMGMixedPrecisionGaussSeidelProgramTest : public ::testing::TestWithParam<LibraryCase>
{
};

TEST_P(UAMGMixedPrecisionGaussSeidelProgramTest, SameAsDoublePrecision)
{
	ExpectMixedPrecisionAsDouble(GetParam(), "fcguamg", false);
}

TEST_P(UAMGMixedPrecisionGaussSeidelProgramTest, Nonsymmetric)
{
	ExpectMixedPrecisionAsDouble(GetParam(), "gcruamg", false, true);
}

INSTANTIATE_TEST_SUITE_P(UAMGMixedPrecisionGaussSeidelProgram, UAMGMixedPrecisionGaussSeidelProgramTest, ::testing::ValuesIn(LibraryCases()),
	[](const ::testing::TestParamInfo<LibraryCase>& info) { return info.param.Name; });

// The operators in block CSR in double (-uamg-bcsr; with the Chebyshev smoothers and the block Gauss-Seidel, which
// support it): the same iterations and solutions as in CSR (to rounding: the products of the residuals, Lanczos'
// estimates of lambdaMax), in the program (fcguamg) and, on the representative cases, through the library (fcglibuamg,
// on the uncondensed and the condensed system)
class UAMGBlockCSRProgramTest : public ::testing::TestWithParam<LibraryCase>
{
};

void ExpectBlockCSRAsCSR(const LibraryCase& c, bool chebyshev)
{
	ProgramResults csr = RunCase(c, "fcguamg", false, false, chebyshev);
	EXPECT_LT(csr.IterationCount, 200);
	std::vector<std::pair<std::string, bool>> runs = { { "fcguamg", false } }; // the solver code, -export lsys
	if (IsRepresentativeCase(c))
		runs.insert(runs.end(), { { "fcglibuamg", false }, { "fcglibuamg", true } });
	for (const auto& [code, exportSystem] : runs)
	{
		ProgramResults blockCSR = RunCase(c, code, false, exportSystem, chebyshev, false, true);
		std::string label = code + " -uamg-bcsr" + (exportSystem ? " -export lsys" : "") + (chebyshev ? "" : " -smoothers bgs");
		EXPECT_EQ(blockCSR.IterationCount, csr.IterationCount) << label;
		EXPECT_NEAR(blockCSR.L2Error, csr.L2Error, 1e-10 * csr.L2Error) << label;
	}
}

TEST_P(UAMGBlockCSRProgramTest, SameAsCSR)
{
	ExpectBlockCSRAsCSR(GetParam(), true);
}

TEST_P(UAMGBlockCSRProgramTest, GaussSeidelSameAsCSR)
{
	ExpectBlockCSRAsCSR(GetParam(), false);
}

INSTANTIATE_TEST_SUITE_P(UAMGBlockCSRProgram, UAMGBlockCSRProgramTest, ::testing::ValuesIn(BlockCSRCases()),
	[](const ::testing::TestParamInfo<LibraryCase>& info) { return info.param.Name; });
#ifdef ENABLE_3D
INSTANTIATE_TEST_SUITE_P(UAMGBlockCSRProgramQ, UAMGBlockCSRProgramTest, ::testing::ValuesIn(HighDegreeQCases()),
	[](const ::testing::TestParamInfo<LibraryCase>& info) { return info.param.Name; });
#endif

// -uamg-nonsym refuses FCG (symmetric matrices only)
#ifdef ENABLE_2D
TEST(UAMGNonsymmetricProgram, NotWithFCG)
{
	ProgramArguments args;
	args.Problem.GeoCode = "square";
	args.Discretization.MeshCode = "tri";
	args.Discretization.N = 8;
	args.Discretization.PolyDegree = 1;
	args.Solver.SolverCode = "fcguamg";
	args.Solver.MG.UAMGNonsymmetric = true;
	EXPECT_PRED_FORMAT2(::testing::IsSubstring, "the flexible conjugate gradient requires a symmetric matrix", ErrorMessage([&] { ApplyProgramArgumentDefaults(args); }));
}

#endif

// The default smoothers of -uamg-nonsym, the l1 hybrid block Gauss-Seidel (l1hbgs, l1hrbgs), on 2 threads (Jacobi
// between their chunks, the rows coupled to the other chunk in l1 Gauss-Seidel): 61 iterations; the hybrid one
// (-smoothers hbgs,hrbgs) diverges at k = 2 (GCR stopped at its 200; 34 on one thread, sequential)
//   ./bin/fhhos4 -geo cube -mesh tetra -n 4 -k 2 -s gcruamg -uamg-nonsym -threads 2 -no-cache
#ifdef ENABLE_3D
TEST(UAMGNonsymmetricProgram, L1HybridGaussSeidel)
{
	ProgramArguments args;
	args.Problem.GeoCode = "cube";
	args.Discretization.MeshCode = "tetra";
	args.Discretization.N = 4;
	args.Discretization.PolyDegree = 3;
	args.Solver.SolverCode = "gcruamg";
	args.Solver.MG.UAMGNonsymmetric = true;
	args.Actions.UseCache = false;
	ProgramArguments defaults = args;
	ApplyProgramArgumentDefaults(defaults);
	EXPECT_TRUE(defaults.Solver.MG.PreSmoother == SmootherType::L1HybridBlockGaussSeidel);
	struct TwoThreads // while in scope
	{
		TwoThreads() { Parallelism::SetNThreads(2); }
		~TwoThreads() { Parallelism::SetNThreads(0); }
	} scope;
	EXPECT_EQ(RunDiffusionHHO(args).IterationCount, 61);
}
#endif

//------------------------------------------------------------------------------------------------------------------//
//                                     Through the public API only (<fhhos4>)                                    //
//------------------------------------------------------------------------------------------------------------------//

// Hybrid system of degree 0 on the n x n Cartesian mesh of the unit square: in each cell T, of coefficient a_T, the
// local matrix couples the cell DoF to each of its 4 faces with the weight a_T (the constants are in its kernel).
// The DoFs of the boundary faces (Dirichlet) are eliminated. Matrices in the format of the library
// (fhhos4::SparseMatrix: row-major, its index type), read in place.
// Non-symmetric with asymmetry > 0, like an advection in the direction (1, 1): the cell-face coupling is
// -a_T (1 + asymmetry s) in A_TF and -a_T (1 - asymmetry s) in A_FT, s = 1 on the right and top faces of the cell (the
// outflow), -1 on the others. The symmetric part is the symmetric system: positive definite.
// With boundaryFaces, the 4n boundary faces are in the system (pure Neumann), numbered after the interior ones: the
// matrix is singular, its kernel spanned by the interpolation of 1.
struct HybridSystem
{
	using Matrix = fhhos4::SparseMatrix;
	Matrix A_TT, A_TF, A_FT, A_FF, A; // A: the condensed matrix
	Eigen::VectorXd CellInterpOfOne, FaceInterpOfOne, b;
	bool Symmetric;

	// cellScaling, faceScaling: the cell (resp. face) basis function is multiplied by these factors
	HybridSystem(int n, const Eigen::VectorXd& cellScaling = Eigen::VectorXd(), const Eigen::VectorXd& faceScaling = Eigen::VectorXd(), double asymmetry = 0, bool boundaryFaces = false)
	{
		Symmetric = asymmetry == 0;
		int nCells = n * n;
		// Interior faces: vertical ones (between the cells (i, j) and (i+1, j)), then horizontal ones
		int nVertical = (n - 1) * n;
		int nFaces = 2 * nVertical + (boundaryFaces ? 4 * n : 0);
		auto vertical = [n](int i, int j) { return j * (n - 1) + i; };              // between (i, j) and (i+1, j)
		auto horizontal = [n, nVertical](int i, int j) { return nVertical + j * n + i; }; // between (i, j) and (i, j+1)
		auto boundary = [n, nVertical](int side, int i) { return 2 * nVertical + side * n + i; }; // left, right, bottom, top

		std::mt19937 generator(42);
		std::uniform_real_distribution<double> coefficient(1, 10);

		Eigen::VectorXd sT = cellScaling.size() > 0 ? cellScaling : Eigen::VectorXd::Ones(nCells);
		Eigen::VectorXd sF = faceScaling.size() > 0 ? faceScaling : Eigen::VectorXd::Ones(nFaces);

		std::vector<Eigen::Triplet<double>> TT, TF, FT, FF;
		for (int j = 0; j < n; j++)
		{
			for (int i = 0; i < n; i++)
			{
				int T = j * n + i;
				double a = coefficient(generator);
				TT.emplace_back(T, T, 4 * a * sT[T] * sT[T]);
				std::vector<std::pair<int, int>> faces; // face, s (1: outflow)
				if (i > 0)     faces.push_back({ vertical(i - 1, j), -1 });
				if (i < n - 1) faces.push_back({ vertical(i, j), 1 });
				if (j > 0)     faces.push_back({ horizontal(i, j - 1), -1 });
				if (j < n - 1) faces.push_back({ horizontal(i, j), 1 });
				if (boundaryFaces)
				{
					if (i == 0)     faces.push_back({ boundary(0, j), -1 });
					if (i == n - 1) faces.push_back({ boundary(1, j), 1 });
					if (j == 0)     faces.push_back({ boundary(2, i), -1 });
					if (j == n - 1) faces.push_back({ boundary(3, i), 1 });
				}
				for (auto [F, s] : faces)
				{
					TF.emplace_back(T, F, -a * (1 + asymmetry * s) * sT[T] * sF[F]);
					FT.emplace_back(F, T, -a * (1 - asymmetry * s) * sF[F] * sT[T]);
					FF.emplace_back(F, F, a * sF[F] * sF[F]);
				}
			}
		}
		A_TT.resize(nCells, nCells);
		A_TT.setFromTriplets(TT.begin(), TT.end());
		A_TF.resize(nCells, nFaces);
		A_TF.setFromTriplets(TF.begin(), TF.end());
		A_FT.resize(nFaces, nCells);
		A_FT.setFromTriplets(FT.begin(), FT.end());
		A_FF.resize(nFaces, nFaces);
		A_FF.setFromTriplets(FF.begin(), FF.end());

		Eigen::VectorXd invDiag = A_TT.diagonal().cwiseInverse();
		A = A_FF - Matrix(A_FT * invDiag.asDiagonal() * A_TF);
		A.makeCompressed();

		CellInterpOfOne = sT.cwiseInverse();
		FaceInterpOfOne = sF.cwiseInverse();
		// Right-hand side of the condensed system for a unit source in the cells: b = -A_FT A_TT^{-1} f
		Eigen::VectorXd f = sT;
		b = -A_FT * invDiag.cwiseProduct(f);
	}
};

// The solver for HybridSystem: degree 0 in 2D. With the sequential smoothers: the defaults depend on the number of
// threads (tested apart).
fhhos4::Solver ToySolver()
{
	fhhos4::Solver solver;
	solver.Dimension = 2;
	solver.FaceDegree = 0;
	solver.CellDegree = 0;
	solver.Tolerance = 1e-10;
	solver.PreSmoother = fhhos4::Smoother::BlockGaussSeidel;
	solver.PostSmoother = fhhos4::Smoother::BackwardBlockGaussSeidel;
	return solver;
}

// Column-major matrices, for Eigen's direct solvers
using ColMajorMatrix = Eigen::SparseMatrix<double>;

// Relative error of x against the direct solution
double RelativeError(const HybridSystem& system, const Eigen::VectorXd& x)
{
	Eigen::VectorXd exact;
	ColMajorMatrix A = system.A;
	if (system.Symmetric)
		exact = Eigen::SimplicialLDLT<ColMajorMatrix>(A).solve(system.b);
	else
	{
		Eigen::SparseLU<ColMajorMatrix> direct(A);
		exact = direct.solve(system.b);
	}
	return (x - exact).norm() / exact.norm();
}

HybridSystem NonsymmetricSystem(int n, double asymmetry)
{
	return HybridSystem(n, Eigen::VectorXd(), Eigen::VectorXd(), asymmetry);
}

TEST(UAMGLibrary, SolvesTheSystem)
{
	HybridSystem system(64);
	fhhos4::Solver uamg = ToySolver();
	uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	EXPECT_TRUE(uamg.IsSetUp());
	EXPECT_GT(uamg.NumberOfLevels(), 2);

	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
	fhhos4::Result result = uamg.Solve(system.b, x);
	EXPECT_TRUE(result.Converged);
	EXPECT_LT(result.RelativeResidual, 1e-10);
	EXPECT_GT(result.Iterations, 0);
	EXPECT_LT(result.Iterations, 30);
	EXPECT_LT(RelativeError(system, x), 1e-8);

	// Non-zero initial guess: x is the solution already
	fhhos4::Result again = uamg.Solve(system.b, x);
	EXPECT_LE(again.Iterations, 1);
}

// The symmetric blocks given by their lower triangular parts only: the same solver
TEST(UAMGLibrary, LowerTriangularParts)
{
	HybridSystem system(64);
	fhhos4::Solver full = ToySolver();
	full.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd x1 = Eigen::VectorXd::Zero(system.b.size());
	fhhos4::Result r1 = full.Solve(system.b, x1);

	HybridSystem::Matrix A_TT = system.A_TT.triangularView<Eigen::Lower>(), A_FF = system.A_FF.triangularView<Eigen::Lower>();
	A_TT.makeCompressed();
	A_FF.makeCompressed();
	fhhos4::Solver lower = ToySolver();
	lower.SetupSym(A_TT, system.A_TF, A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd x3 = Eigen::VectorXd::Zero(system.b.size());
	EXPECT_EQ(lower.Solve(system.b, x3).Iterations, r1.Iterations);
	EXPECT_LT((x3 - x1).norm() / x1.norm(), 1e-9);
}

// The matrix of the uncondensed system [A_TT A_TF; A_FT A_FF] (column-major, for Eigen's direct solvers)
ColMajorMatrix UncondensedMatrix(const HybridSystem& system)
{
	std::vector<Eigen::Triplet<double>> triplets;
	auto add = [&](const HybridSystem::Matrix& M, int firstRow, int firstCol)
	{
		for (int k = 0; k < M.outerSize(); k++)
			for (HybridSystem::Matrix::InnerIterator it(M, k); it; ++it)
				triplets.emplace_back(firstRow + it.row(), firstCol + it.col(), it.value());
	};
	int nT = system.A_TT.rows();
	add(system.A_TT, 0, 0);
	add(system.A_TF, 0, nT);
	add(system.A_FT, nT, 0);
	add(system.A_FF, nT, nT);
	ColMajorMatrix M(nT + system.A_FF.rows(), nT + system.A_FF.cols());
	M.setFromTriplets(triplets.begin(), triplets.end());
	return M;
}

// Solve(b_T, b_F, x_T, x_F) after a setup from the blocks: the solution of the uncondensed system, symmetric or not
TEST(UAMGLibrary, SolvesTheUncondensedSystem)
{
	for (double asymmetry : { 0.0, 0.3 })
	{
		HybridSystem system = NonsymmetricSystem(64, asymmetry);
		Eigen::Index nT = system.A_TT.rows(), nF = system.A_FF.rows();
		Eigen::VectorXd b_T = Eigen::VectorXd::Random(nT), b_F = Eigen::VectorXd::Random(nF);
		Eigen::VectorXd b(nT + nF);
		b << b_T, b_F;
		Eigen::VectorXd exact = Eigen::SparseLU<ColMajorMatrix>(UncondensedMatrix(system)).solve(b);

		fhhos4::Solver uamg = ToySolver();
		if (system.Symmetric)
			uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		else
			uamg.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		Eigen::VectorXd x_T(nT), x_F = Eigen::VectorXd::Zero(nF);
		fhhos4::Result result = uamg.Solve(b_T, b_F, x_T, x_F);
		EXPECT_TRUE(result.Converged) << asymmetry;
		EXPECT_GT(result.Iterations, 0);
		EXPECT_LT(result.Iterations, 30);
		EXPECT_LT((x_T - exact.head(nT)).norm() / exact.head(nT).norm(), 1e-8) << asymmetry;
		EXPECT_LT((x_F - exact.tail(nF)).norm() / exact.tail(nF).norm(), 1e-8) << asymmetry;

		// The condensed system of the same right-hand side, b_F - A_FT A_TT^{-1} b_T: the same faces solution
		Eigen::VectorXd condensedRHS = b_F - system.A_FT * system.A_TT.diagonal().cwiseInverse().cwiseProduct(b_T);
		Eigen::VectorXd x = Eigen::VectorXd::Zero(nF);
		uamg.Solve(condensedRHS, x);
		EXPECT_LT((x - x_F).norm() / x_F.norm(), 1e-9) << asymmetry;

		// Non-zero initial guess: x_F is the solution already
		Eigen::VectorXd y_T(nT);
		EXPECT_LE(uamg.Solve(b_T, b_F, y_T, x_F).Iterations, 1);
		EXPECT_LT((y_T - x_T).norm() / x_T.norm(), 1e-9);
	}
}

// The pure Neumann problem (SingularMatrix): the kernel is spanned by the interpolation of 1, the bases scaled at
// random. With a compatible right-hand side (the image of a vector x*), the solution is x* up to a multiple of the
// kernel; with an incompatible one, that of its projection onto the image of the matrix.
TEST(UAMGLibrary, SingularMatrix)
{
	int n = 64, nCells = n * n, nFaces = 2 * (n - 1) * n + 4 * n;
	std::mt19937 generator(7);
	std::uniform_real_distribution<double> scaling(0.5, 2);
	Eigen::VectorXd cellScaling = Eigen::VectorXd::NullaryExpr(nCells, [&]() { return scaling(generator); });
	Eigen::VectorXd faceScaling = Eigen::VectorXd::NullaryExpr(nFaces, [&]() { return scaling(generator); });
	HybridSystem system(n, cellScaling, faceScaling, 0, true);
	Eigen::VectorXd z(nCells + nFaces);
	z << system.CellInterpOfOne, system.FaceInterpOfOne;
	auto withoutKernel = [&z](const Eigen::VectorXd& v) { return Eigen::VectorXd(v - v.dot(z) / z.dot(z) * z); };

	Eigen::VectorXd exact = withoutKernel(Eigen::VectorXd::Random(nCells + nFaces));
	Eigen::VectorXd b_T = system.A_TT * exact.head(nCells) + system.A_TF * exact.tail(nFaces);
	Eigen::VectorXd b_F = system.A_FT * exact.head(nCells) + system.A_FF * exact.tail(nFaces);

	fhhos4::Solver uamg = ToySolver();
	uamg.SingularMatrix = true;
	uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	for (double incompatibility : { 0.0, 1e-3 })
	{
		Eigen::VectorXd rhs_F = b_F + incompatibility * b_F.norm() / system.FaceInterpOfOne.norm() * system.FaceInterpOfOne;
		Eigen::VectorXd x_T(nCells), x_F = Eigen::VectorXd::Zero(nFaces);
		fhhos4::Result result = uamg.Solve(b_T, rhs_F, x_T, x_F);
		EXPECT_TRUE(result.Converged) << incompatibility;
		EXPECT_LT(result.Iterations, 30) << incompatibility;
		Eigen::VectorXd x(nCells + nFaces);
		x << x_T, x_F;
		EXPECT_LT(withoutKernel(x - exact).norm() / exact.norm(), 1e-8) << incompatibility;
	}

	// A matrix that is not singular on the interpolation of 1 (Dirichlet faces out of the system), or not symmetric:
	// an error
	HybridSystem dirichlet(16);
	fhhos4::Solver notSingular = ToySolver();
	notSingular.SingularMatrix = true;
	EXPECT_THROW(notSingular.SetupSym(dirichlet.A_TT, dirichlet.A_TF, dirichlet.A_FF, dirichlet.CellInterpOfOne, dirichlet.FaceInterpOfOne), fhhos4::Error);
	EXPECT_THROW(uamg.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
}

// CondensedMatrix(): the condensed matrix computed from the blocks; ApplyCondensedMatrix(): its products (x and y may be
// the same vector)
TEST(UAMGLibrary, CondensedMatrix)
{
	for (double asymmetry : { 0.0, 0.3 })
	{
		HybridSystem system = NonsymmetricSystem(16, asymmetry);
		fhhos4::Solver uamg = ToySolver();
		Eigen::VectorXd x = Eigen::VectorXd::LinSpaced(system.A.rows(), -1, 2), y(x.size());
		EXPECT_THROW(uamg.CondensedMatrix(), fhhos4::Error); // before the setup
		EXPECT_THROW(uamg.ApplyCondensedMatrix(x, y), fhhos4::Error);
		if (system.Symmetric)
			uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		else
			uamg.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		EXPECT_LT((uamg.CondensedMatrix() - system.A).norm(), 1e-14 * system.A.norm()) << asymmetry;
		uamg.ApplyCondensedMatrix(x, y);
		EXPECT_LT((y - system.A * x).norm(), 1e-12 * y.norm()) << asymmetry;
		uamg.ApplyCondensedMatrix(x, x);
		EXPECT_EQ(x, y) << asymmetry;
	}
}

// A flexible conjugate gradient (Polak-Ribiere) of the calling code on the condensed system A y = b, preconditioned by
// one cycle of the solver per iteration (Krylov::None, MaxIterations 1, zero initial guess), its products by
// ApplyCondensedMatrix(). Returns y; iterations: their number, at most maxIterations.
static Eigen::VectorXd ExternalFlexibleConjugateGradient(fhhos4::Solver& preconditioner, const Eigen::VectorXd& b, int maxIterations, int& iterations)
{
	Eigen::Index nF = b.size();
	auto precondition = [&](const Eigen::VectorXd& r)
	{
		Eigen::VectorXd z = Eigen::VectorXd::Zero(nF);
		EXPECT_EQ(preconditioner.Solve(r, z).Iterations, 1);
		return z;
	};
	Eigen::VectorXd y_F = Eigen::VectorXd::Zero(nF), r = b, z = precondition(r), p = z;
	double rz = r.dot(z);
	iterations = 0;
	for (; r.norm() > 1e-10 * b.norm() && iterations < maxIterations; iterations++)
	{
		Eigen::VectorXd Ap(nF), previousR = r;
		preconditioner.ApplyCondensedMatrix(p, Ap);
		double alpha = rz / p.dot(Ap);
		y_F += alpha * p;
		r -= alpha * Ap;
		z = precondition(r);
		double beta = z.dot(r - previousR) / rz;
		rz = r.dot(z);
		p = z + beta * p;
	}
	return y_F;
}

// The AMG as the preconditioner of a Krylov method of the calling code on the condensed system: CondenseRHS(), one
// K-cycle per iteration (Krylov::None, MaxIterations 1, zero initial guess) in a flexible conjugate gradient
// (Polak-Ribiere) whose products are ApplyCondensedMatrix(), then SolveCellUnknowns(): the solution of Solve(b_T, b_F,
// x_T, x_F)
TEST(UAMGLibrary, PreconditionerOfAnExternalKrylovMethod)
{
	HybridSystem system(64);
	Eigen::Index nT = system.A_TT.rows(), nF = system.A_FF.rows();
	Eigen::VectorXd b_T = Eigen::VectorXd::Random(nT), b_F = Eigen::VectorXd::Random(nF);
	fhhos4::Solver uamg = ToySolver(), preconditioner = ToySolver();
	preconditioner.Krylov = fhhos4::Krylov::None;
	preconditioner.MaxIterations = 1;
	for (fhhos4::Solver* solver : { &uamg, &preconditioner })
		solver->SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd x_T(nT), x_F = Eigen::VectorXd::Zero(nF);
	ASSERT_TRUE(uamg.Solve(b_T, b_F, x_T, x_F).Converged);

	Eigen::VectorXd b(nF);
	preconditioner.CondenseRHS(b_T, b_F, b);
	EXPECT_LT((b - (b_F - system.A_FT * system.A_TT.diagonal().cwiseInverse().cwiseProduct(b_T))).norm(), 1e-14 * b.norm());

	int iterations;
	Eigen::VectorXd y_F = ExternalFlexibleConjugateGradient(preconditioner, b, 30, iterations);
	EXPECT_LT(iterations, 30);
	EXPECT_LT((y_F - x_F).norm() / x_F.norm(), 1e-8);

	// The cell unknowns of the faces solution: those of Solve(b_T, b_F, x_T, x_F)
	Eigen::VectorXd y_T(nT);
	preconditioner.SolveCellUnknowns(b_T, x_F, y_T);
	EXPECT_LT((y_T - x_T).norm() / x_T.norm(), 1e-14);
}

// The bases scaled by arbitrary factors (the constant no longer has coordinate 1): with the interpolation of 1, U-AMG
// builds the same coarse levels, and the iterates are those of the unscaled system in the scaled bases (up to the
// rounding errors). Fixed number of iterations: the stopping criterion, on the residual of each system, differs.
// The scaling of the bases given by the interpolations of 1: the same aggregates (the couplings of the rescaled
// matrices), and the same iterates (the scaled ones)
void ExpectInvariantToTheScalingOfTheBases(fhhos4::Prolongation prolongation)
{
	int n = 64;
	HybridSystem reference(n);
	std::mt19937 generator(1);
	std::uniform_real_distribution<double> exponent(-2, 2);
	Eigen::VectorXd sT(n * n), sF(reference.A_TF.cols());
	for (Eigen::Index i = 0; i < sT.size(); i++)
		sT[i] = std::pow(10, exponent(generator));
	for (Eigen::Index i = 0; i < sF.size(); i++)
		sF[i] = std::pow(10, exponent(generator));
	HybridSystem scaled(n, sT, sF);

	fhhos4::Solver uamgReference = ToySolver(), uamgScaled = ToySolver();
	for (fhhos4::Solver* solver : { &uamgReference, &uamgScaled })
	{
		solver->Tolerance = 1e-30; // never reached
		solver->MaxIterations = 8;
		solver->Prolongation = prolongation;
	}
	uamgReference.SetupSym(reference.A_TT, reference.A_TF, reference.A_FF, reference.CellInterpOfOne, reference.FaceInterpOfOne);
	uamgScaled.SetupSym(scaled.A_TT, scaled.A_TF, scaled.A_FF, scaled.CellInterpOfOne, scaled.FaceInterpOfOne);
	EXPECT_EQ(uamgScaled.NumberOfLevels(), uamgReference.NumberOfLevels());

	Eigen::VectorXd x = Eigen::VectorXd::Zero(reference.b.size()), y = x;
	fhhos4::Result r = uamgReference.Solve(reference.b, x);
	fhhos4::Result s = uamgScaled.Solve(scaled.b, y);
	EXPECT_EQ(r.Iterations, 8);
	EXPECT_EQ(s.Iterations, 8);
	EXPECT_LT(RelativeError(reference, x), 1e-3); // beyond the first iterations: the comparison is meaningful
	// y = S_F^{-1} x
	EXPECT_LT((sF.cwiseProduct(y) - x).norm() / x.norm(), 1e-8);
}

TEST(UAMGLibrary, InvariantToTheScalingOfTheBases)
{
	ExpectInvariantToTheScalingOfTheBases(fhhos4::Prolongation::Reconstruction);
}

// Prolongation::HarmonicExtension (the default) converts no cell value into face values: invariant too, and it solves
// the system
TEST(UAMGLibrary, HarmonicExtension)
{
	EXPECT_TRUE(fhhos4::Solver().Prolongation == fhhos4::Prolongation::HarmonicExtension);
	ExpectInvariantToTheScalingOfTheBases(fhhos4::Prolongation::HarmonicExtension);

	HybridSystem system(64);
	fhhos4::Solver reconstruction = ToySolver(), harmonic = ToySolver();
	harmonic.Prolongation = fhhos4::Prolongation::HarmonicExtension;
	for (fhhos4::Solver* solver : { &reconstruction, &harmonic })
		solver->SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	EXPECT_EQ(harmonic.NumberOfLevels(), reconstruction.NumberOfLevels()); // the same aggregates
	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
	fhhos4::Result result = harmonic.Solve(system.b, x);
	EXPECT_TRUE(result.Converged);
	EXPECT_LT(result.Iterations, 30);
	EXPECT_LT(RelativeError(system, x), 1e-8);
}

// The blocks of a hybrid system
struct Blocks
{
	HybridSystem::Matrix A_TT, A_TF, A_FT, A_FF;
};

// The blocks A_TT ⊗ C_TT, A_TF ⊗ C_TF, A_FT ⊗ C_TF^T, A_FF ⊗ C_FF
Blocks Kron(const Blocks& blocks, const Eigen::MatrixXd& C_TT, const Eigen::MatrixXd& C_TF, const Eigen::MatrixXd& C_FF)
{
	return { Kron(blocks.A_TT, C_TT), Kron(blocks.A_TF, C_TF), Kron(blocks.A_FT, C_TF.transpose()), Kron(blocks.A_FF, C_FF) };
}

// A vector-valued system of n identical components, the scalar blocks ⊗ I_n (VectorComponents = n), with the same
// right-hand side on each: the iterations and the solution of the scalar system, on each component (the same levels,
// given CoarseMatrixMaxRows times n, the same transfers and smoothers on each component). The bases scaled at random:
// the n constants of each block are rescaled. At degree 0 and with faces of degree 1 (a second face function, coupled
// to no cell: a p-level), symmetric or not, with both prolongations (Reconstruction: the n constants of the coarse cell
// on the removed faces).
// The near null space of the library on nDoFs DoFs, from the interpolation of 1 on the scalar basis of each block (one
// coefficient per block): one column per component, the constant of the component c on the DoF c of each block
static Eigen::MatrixXd Constants(const Eigen::VectorXd& interpOfOne, Eigen::Index nDoFs, int components = 1)
{
	Eigen::Index blockSize = nDoFs / interpOfOne.size();
	Eigen::MatrixXd constants = Eigen::MatrixXd::Zero(nDoFs, components);
	for (Eigen::Index b = 0; b < interpOfOne.size(); b++)
		for (int c = 0; c < components; c++)
			constants(b * blockSize + c, c) = interpOfOne[b];
	return constants;
}

TEST(UAMGLibrary, VectorComponents)
{
	int n = 32;
	std::mt19937 generator(3);
	std::uniform_real_distribution<double> scaling(0.5, 2);
	Eigen::VectorXd cellScaling = Eigen::VectorXd::NullaryExpr(n * n, [&]() { return scaling(generator); });
	Eigen::VectorXd faceScaling = Eigen::VectorXd::NullaryExpr(2 * (n - 1) * n, [&]() { return scaling(generator); });
	for (double asymmetry : { 0.0, 0.3 })
	{
		HybridSystem system(n, cellScaling, faceScaling, asymmetry);
		Blocks degree0{ system.A_TT, system.A_TF, system.A_FT, system.A_FF };
		Eigen::MatrixXd one = Eigen::MatrixXd::Identity(1, 1), firstFaceFunction(1, 2), faceFunctions(2, 2);
		firstFaceFunction << 1, 0;
		faceFunctions << 1, 0, 0, 2;
		for (int faceDegree : { 0, 1 })
		for (fhhos4::Prolongation prolongation : { fhhos4::Prolongation::HarmonicExtension, fhhos4::Prolongation::Reconstruction })
		{
			Blocks scalar = faceDegree == 0 ? degree0 : Kron(degree0, one, firstFaceFunction, faceFunctions);
			Eigen::VectorXd b_T = Eigen::VectorXd::Random(scalar.A_TT.rows()), b_F = Eigen::VectorXd::Random(scalar.A_FF.rows());
			auto solve = [&](const Blocks& blocks, int components, Eigen::VectorXd& x_T, Eigen::VectorXd& x_F)
			{
				fhhos4::Solver uamg = ToySolver();
				uamg.FaceDegree = faceDegree;
				uamg.Prolongation = prolongation;
				uamg.VectorComponents = components;
				uamg.CoarseMatrixMaxRows *= components; // the coarsening stops on the rows: the same levels
				// The same K-cycle: the non-zeros stored by blocks (the vector systems) include the zeros of the face
				// functions not coupled here, so the reductions of the operators differ from the scalar system's
				uamg.KCycleMinimumOperatorReduction = 0;
				if (system.Symmetric)
					uamg.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, Constants(system.CellInterpOfOne, blocks.A_TT.rows(), components), Constants(system.FaceInterpOfOne, blocks.A_TF.cols(), components));
				else
					uamg.SetupNonSym(blocks.A_TT, blocks.A_TF, blocks.A_FT, blocks.A_FF, Constants(system.CellInterpOfOne, blocks.A_TT.rows(), components), Constants(system.FaceInterpOfOne, blocks.A_TF.cols(), components));
				x_T.resize(blocks.A_TT.rows());
				x_F = Eigen::VectorXd::Zero(blocks.A_FF.rows());
				return uamg.Solve(OnEachComponent(b_T, components), OnEachComponent(b_F, components), x_T, x_F);
			};
			Eigen::VectorXd x_T, x_F;
			fhhos4::Result reference = solve(scalar, 1, x_T, x_F);
			EXPECT_TRUE(reference.Converged);
			for (int components : { 2, 3 })
			{
				std::string label = "asymmetry " + std::to_string(asymmetry) + ", faces of degree " + std::to_string(faceDegree) + ", " + (prolongation == fhhos4::Prolongation::Reconstruction ? "Reconstruction" : "HarmonicExtension") + ", " + std::to_string(components) + " components";
				Eigen::MatrixXd I = Eigen::MatrixXd::Identity(components, components);
				Eigen::VectorXd y_T, y_F;
				fhhos4::Result result = solve(Kron(scalar, I, I, I), components, y_T, y_F);
				EXPECT_EQ(result.Iterations, reference.Iterations) << label;
				EXPECT_LT((y_T - OnEachComponent(x_T, components)).norm() / y_T.norm(), 1e-9) << label;
				EXPECT_LT((y_F - OnEachComponent(x_F, components)).norm() / y_F.norm(), 1e-9) << label;
			}
		}
	}
}

// The first component fixed on some faces, as Code_Aster's AFFE_CHAR_CINE (DX = 0 on a symmetry plane): the rows and
// columns of its DoFs zeroed, 1 on the diagonal, the faces kept whole. Their first column is zero (the components
// interleaved): their cells come from the other columns. The second component is the scalar system: its solution.
TEST(UAMGLibrary, FirstComponentFixedOnSomeFaces)
{
	HybridSystem system(32);
	Eigen::MatrixXd I = Eigen::MatrixXd::Identity(2, 2);
	Blocks blocks = Kron(Blocks{ system.A_TT, system.A_TF, system.A_FT, system.A_FF }, I, I, I);
	auto fixed = [](Eigen::Index faceDoF) { return faceDoF % 2 == 0 && faceDoF / 2 % 7 == 0; }; // a face in 7
	blocks.A_TF.prune([&](auto, auto j, auto) { return !fixed(j); });
	blocks.A_FF.prune([&](auto i, auto j, auto) { return !fixed(i) && !fixed(j); });
	for (Eigen::Index i = 0; i < blocks.A_FF.rows(); i += 14)
		blocks.A_FF.coeffRef(i, i) = 1;
	blocks.A_FF.makeCompressed();

	Eigen::VectorXd b_T = Eigen::VectorXd::Random(system.A_TT.rows()), b_F = Eigen::VectorXd::Random(system.A_FF.rows());
	fhhos4::Solver scalar = ToySolver(), vector = ToySolver();
	scalar.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd x_T(b_T.size()), x_F = Eigen::VectorXd::Zero(b_F.size());
	EXPECT_TRUE(scalar.Solve(b_T, b_F, x_T, x_F).Converged);
	vector.VectorComponents = 2;
	vector.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, Constants(system.CellInterpOfOne, blocks.A_TT.rows(), 2), Constants(system.FaceInterpOfOne, blocks.A_FF.rows(), 2));
	Eigen::VectorXd y_T(2 * b_T.size()), y_F = Eigen::VectorXd::Zero(2 * b_F.size());
	EXPECT_TRUE(vector.Solve(OnEachComponent(b_T, 2), OnEachComponent(b_F, 2), y_T, y_F).Converged);
	EXPECT_LT((y_T(Eigen::seqN(1, x_T.size(), 2)) - x_T).norm() / x_T.norm(), 1e-8);
	EXPECT_LT((y_F(Eigen::seqN(1, x_F.size(), 2)) - x_F).norm() / x_F.norm(), 1e-8);
	for (Eigen::Index i = 0; i < y_F.size(); i += 14)
		EXPECT_NEAR(y_F[i], b_F[i / 2], 1e-8);
}

// Faces whose DoFs are all fixed, kept in the blocks (as PETSc's MatZeroRowsColumns(), Code_Aster's AFFE_CHAR_CINE):
// their rows and columns zeroed, 1 on the diagonal. They belong to no cell: left out of the coarse levels. The
// solution of the system where they are eliminated, and b_F on them; with both prolongations, with Gauss-Seidel and
// the default smoothers. With the zeros stored (degree 0: no p-level drops them), faces as the others, some between two
// cells (their coupling 0).
TEST(UAMGLibrary, FacesOfNoCell)
{
	HybridSystem system(32);
	auto fixed = [](Eigen::Index face) { return face % 7 == 0; };
	std::vector<Eigen::Triplet<double>> kept; // the selection of the faces not fixed
	for (Eigen::Index f = 0; f < system.A_FF.rows(); ++f)
		if (!fixed(f))
			kept.emplace_back((int)f, (int)kept.size(), 1.0);
	ColMajorMatrix select(system.A_FF.rows(), (Eigen::Index)kept.size());
	select.setFromTriplets(kept.begin(), kept.end());
	HybridSystem::Matrix eliminatedA_TF = system.A_TF * select;
	HybridSystem::Matrix eliminatedA_FF = select.transpose() * system.A_FF * select;
	Eigen::VectorXd eliminatedFaceInterpOfOne = select.transpose() * system.FaceInterpOfOne;

	Eigen::VectorXd b_T = Eigen::VectorXd::Random(system.A_TT.rows());
	Eigen::VectorXd b_F = Eigen::VectorXd::Random(system.A_FF.rows());
	Eigen::VectorXd eliminatedB_F = select.transpose() * b_F;
	for (bool storedZeros : { false, true })
	for (fhhos4::Prolongation prolongation : { fhhos4::Prolongation::HarmonicExtension, fhhos4::Prolongation::Reconstruction })
	for (bool defaultSmoothers : { false, true })
	{
		HybridSystem::Matrix A_TF = system.A_TF;
		HybridSystem::Matrix A_FF = system.A_FF;
		if (storedZeros) // as MatZeroRowsColumns() leaves them
		{
			for (Eigen::Index i = 0; i < A_TF.outerSize(); ++i)
				for (HybridSystem::Matrix::InnerIterator it(A_TF, i); it; ++it)
					if (fixed(it.col()))
						it.valueRef() = 0;
			for (Eigen::Index i = 0; i < A_FF.outerSize(); ++i)
				for (HybridSystem::Matrix::InnerIterator it(A_FF, i); it; ++it)
					if (fixed(it.row()) || fixed(it.col()))
						it.valueRef() = 0;
		}
		else
		{
			A_TF.prune([&](auto, auto j, auto) { return !fixed(j); });
			A_FF.prune([&](auto i, auto j, auto) { return !fixed(i) && !fixed(j); });
		}
		for (Eigen::Index f = 0; f < A_FF.rows(); f += 7)
			A_FF.coeffRef(f, f) = 1;
		A_FF.makeCompressed();
		auto configured = [prolongation, defaultSmoothers]()
		{
			fhhos4::Solver solver = ToySolver();
			solver.Prolongation = prolongation;
			if (defaultSmoothers)
			{
				solver.PreSmoother = fhhos4::Solver().PreSmoother;
				solver.PostSmoother = fhhos4::Solver().PostSmoother;
			}
			return solver;
		};
		fhhos4::Solver eliminated = configured();
		fhhos4::Solver solver = configured();
		eliminated.SetupSym(system.A_TT, eliminatedA_TF, eliminatedA_FF, system.CellInterpOfOne, eliminatedFaceInterpOfOne);
		Eigen::VectorXd x_T(b_T.size());
		Eigen::VectorXd x_F = Eigen::VectorXd::Zero(eliminatedB_F.size());
		fhhos4::Result reference = eliminated.Solve(b_T, eliminatedB_F, x_T, x_F);
		EXPECT_TRUE(reference.Converged);
		solver.SetupSym(system.A_TT, A_TF, A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		Eigen::VectorXd y_T(b_T.size());
		Eigen::VectorXd y_F = Eigen::VectorXd::Zero(b_F.size());
		fhhos4::Result result = solver.Solve(b_T, b_F, y_T, y_F);
		EXPECT_TRUE(result.Converged);
		EXPECT_LE(result.Iterations, reference.Iterations + 1);
		EXPECT_LT((y_T - x_T).norm() / x_T.norm(), 1e-8);
		EXPECT_LT((select.transpose() * y_F - x_F).norm() / x_F.norm(), 1e-8);
		for (Eigen::Index f = 0; f < y_F.size(); f += 7)
			EXPECT_NEAR(y_F[f], b_F[f], 1e-8);
		std::cout << (storedZeros ? "stored zeros, " : "") << (prolongation == fhhos4::Prolongation::Reconstruction ? "Reconstruction" : "HarmonicExtension") << (defaultSmoothers ? ", default smoothers" : ", Gauss-Seidel")
		          << ": iterations " << result.Iterations << " (eliminated " << reference.Iterations << ")" << std::endl;
	}
}

// SingularMatrix with n components: the kernel of the n constants (the pure Neumann system ⊗ I_n), n pinned DoFs on the
// coarsest level, the right-hand side projected on each component: the iterations and the solution of the scalar
// system, on each component, with a compatible and an incompatible right-hand side, with both prolongations
TEST(UAMGLibrary, SingularVectorComponents)
{
	int n = 32, nCells = n * n, nFaces = 2 * (n - 1) * n + 4 * n;
	std::mt19937 generator(5);
	std::uniform_real_distribution<double> scaling(0.5, 2);
	Eigen::VectorXd cellScaling = Eigen::VectorXd::NullaryExpr(nCells, [&]() { return scaling(generator); });
	Eigen::VectorXd faceScaling = Eigen::VectorXd::NullaryExpr(nFaces, [&]() { return scaling(generator); });
	HybridSystem system(n, cellScaling, faceScaling, 0, true);
	Blocks scalar{ system.A_TT, system.A_TF, system.A_FT, system.A_FF };
	Eigen::VectorXd b_T = Eigen::VectorXd::Random(nCells), b_F = Eigen::VectorXd::Random(nFaces);
	b_T -= b_T.dot(system.CellInterpOfOne) / system.CellInterpOfOne.squaredNorm() * system.CellInterpOfOne; // compatible:
	b_F -= b_F.dot(system.FaceInterpOfOne) / system.FaceInterpOfOne.squaredNorm() * system.FaceInterpOfOne; // z^T b = 0
	for (fhhos4::Prolongation prolongation : { fhhos4::Prolongation::HarmonicExtension, fhhos4::Prolongation::Reconstruction })
	for (double incompatibility : { 0.0, 1e-3 })
	{
		Eigen::VectorXd rhs_F = b_F + incompatibility * b_F.norm() / system.FaceInterpOfOne.norm() * system.FaceInterpOfOne;
		auto solve = [&](const Blocks& blocks, int components, Eigen::VectorXd& x_T, Eigen::VectorXd& x_F)
		{
			fhhos4::Solver uamg = ToySolver();
			uamg.SingularMatrix = true;
			uamg.Prolongation = prolongation;
			uamg.VectorComponents = components;
			uamg.CoarseMatrixMaxRows *= components;
			uamg.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, Constants(system.CellInterpOfOne, blocks.A_TT.rows(), components), Constants(system.FaceInterpOfOne, blocks.A_TF.cols(), components));
			x_T.resize(blocks.A_TT.rows());
			x_F = Eigen::VectorXd::Zero(blocks.A_FF.rows());
			return uamg.Solve(OnEachComponent(b_T, components), OnEachComponent(rhs_F, components), x_T, x_F);
		};
		Eigen::VectorXd x_T, x_F;
		fhhos4::Result reference = solve(scalar, 1, x_T, x_F);
		EXPECT_TRUE(reference.Converged);
		for (int components : { 2, 3 })
		{
			std::string label = std::string(prolongation == fhhos4::Prolongation::Reconstruction ? "Reconstruction" : "HarmonicExtension") + ", incompatibility " + std::to_string(incompatibility) + ", " + std::to_string(components) + " components";
			Eigen::MatrixXd I = Eigen::MatrixXd::Identity(components, components);
			Eigen::VectorXd y_T, y_F;
			fhhos4::Result result = solve(Kron(scalar, I, I, I), components, y_T, y_F);
			EXPECT_TRUE(result.Converged) << label;
			EXPECT_EQ(result.Iterations, reference.Iterations) << label;
			EXPECT_LT((y_T - OnEachComponent(x_T, components)).norm() / y_T.norm(), 1e-9) << label;
			EXPECT_LT((y_F - OnEachComponent(x_F, components)).norm() / y_F.norm(), 1e-9) << label;
		}
	}
}

// The components coupled (the blocks ⊗ C, C symmetric positive definite, not diagonal), with the default parameters
// (the Chebyshev smoothers, the levels in single precision, in block CSR on the h-levels too: blocks of 2 DoFs), and with
// Prolongation::Reconstruction (the rows of the n constants of the reconstruction, coupled): the solution of the direct
// solver. And the errors.
TEST(UAMGLibrary, CoupledComponents)
{
	HybridSystem system(64);
	Eigen::MatrixXd C(2, 2);
	C << 2, 1, 1, 2;
	Blocks coupled = Kron(Blocks{ system.A_TT, system.A_TF, system.A_FT, system.A_FF }, C, C, C);
	fhhos4::Solver uamg;
	uamg.Dimension = 2;
	uamg.FaceDegree = 0;
	uamg.CellDegree = 0;
	uamg.VectorComponents = 2;
	uamg.Tolerance = 1e-10;
	auto setup = [&](fhhos4::Solver& solver) { solver.SetupSym(coupled.A_TT, coupled.A_TF, coupled.A_FF, Constants(system.CellInterpOfOne, coupled.A_TT.rows(), 2), Constants(system.FaceInterpOfOne, coupled.A_TF.cols(), 2)); };
	Eigen::VectorXd b = Eigen::VectorXd::Random(coupled.A_FF.rows());
	ColMajorMatrix A = Kron(system.A, C); // the condensed matrix: A ⊗ C
	Eigen::VectorXd exact = Eigen::SimplicialLDLT<ColMajorMatrix>(A).solve(b);
	for (fhhos4::Prolongation prolongation : { fhhos4::Prolongation::HarmonicExtension, fhhos4::Prolongation::Reconstruction })
	{
		uamg.Prolongation = prolongation;
		setup(uamg);
		Eigen::VectorXd x = Eigen::VectorXd::Zero(b.size());
		fhhos4::Result result = uamg.Solve(b, x);
		EXPECT_TRUE(result.Converged);
		EXPECT_LT(result.Iterations, 30);
		EXPECT_LT((x - exact).norm() / exact.norm(), 1e-8);
	}

	// Errors: VectorComponents < 1; VectorComponents forgotten (the interpolations of 1 have one coefficient per cell and
	// face, not per component)
	fhhos4::Solver noComponent = ToySolver(), forgotten = ToySolver();
	noComponent.VectorComponents = 0;
	for (fhhos4::Solver* solver : { &noComponent, &forgotten })
		EXPECT_THROW(setup(*solver), fhhos4::Error);
}

// The matrices in other formats: column-major ones converted by Eigen (a copy), or viewed by TransposedView() (no copy:
// symmetric matrices), 64-bit indices converted by Eigen, Eigen::Map of the arrays: the same solver as with the matrices
// in the format of the library. Uncompressed matrices refused.
TEST(UAMGLibrary, OtherFormats)
{
	HybridSystem system(64);
	using ColMajorLibraryMatrix = Eigen::SparseMatrix<double, Eigen::ColMajor, fhhos4::SparseIndex>; // TransposedView(): the index type of the library
	ColMajorLibraryMatrix colMajorA_TT = system.A_TT, colMajorA_TF = system.A_TF, colMajorA_FF = system.A_FF;
	fhhos4::SparseMatrix A_TT = colMajorA_TT, A_TF = colMajorA_TF;
	using LongMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor, std::int64_t>;
	LongMatrix longA_FF = system.A_FF;
	fhhos4::SparseMatrix A_FF = longA_FF;
	EXPECT_EQ((A_TF - system.A_TF).norm(), 0);
	EXPECT_EQ((A_FF - system.A_FF).norm(), 0);
	const HybridSystem::Matrix& M = system.A_FF;
	fhhos4::SparseMatrixMap mapA_FF(M.rows(), M.cols(), M.nonZeros(), M.outerIndexPtr(), M.innerIndexPtr(), M.valuePtr());

	fhhos4::Solver native = ToySolver(), converted = ToySolver(), transposedViews = ToySolver(), maps = ToySolver();
	native.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	converted.SetupSym(A_TT, A_TF, A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	maps.SetupSym(system.A_TT, system.A_TF, mapA_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	// The symmetric ones viewed in place (A_TF is not square: converted)
	transposedViews.SetupSym(fhhos4::TransposedView(colMajorA_TT), A_TF, fhhos4::TransposedView(colMajorA_FF), system.CellInterpOfOne, system.FaceInterpOfOne);

	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
	fhhos4::Result reference = native.Solve(system.b, x);
	for (fhhos4::Solver* solver : { &converted, &transposedViews, &maps })
	{
		Eigen::VectorXd y = Eigen::VectorXd::Zero(system.b.size());
		EXPECT_EQ(solver->NumberOfLevels(), native.NumberOfLevels());
		EXPECT_EQ(solver->Solve(system.b, y).Iterations, reference.Iterations);
		EXPECT_LT((y - x).norm() / x.norm(), 1e-9);
	}

	HybridSystem::Matrix uncompressed = system.A_FF;
	uncompressed.uncompress();
	ColMajorLibraryMatrix uncompressedColMajor = colMajorA_FF;
	uncompressedColMajor.uncompress();
	fhhos4::Solver solver = ToySolver();
	EXPECT_THROW(solver.SetupSym(system.A_TT, system.A_TF, uncompressed, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	EXPECT_THROW(fhhos4::TransposedView(uncompressedColMajor), fhhos4::Error);
}

// The monolithic matrix, in its own numbering (here: the hybrid system with the DoFs of the boundary faces,
// scrambled), with 64-bit indices: ExtractBlocksSym() and ExtractBlocksNonSym() give the blocks of the lists
// (also the compiled ones that the Python module calls, with 64-bit row pointers and 32-bit columns), SplitVector() and
// JoinVector() the vectors: the same solver and solution as from the blocks.
TEST(UAMGLibrary, BlocksOfTheGlobalMatrix)
{
	for (double asymmetry : { 0.0, 0.3 })
	{
		HybridSystem system = NonsymmetricSystem(32, asymmetry);
		std::int64_t nT = system.A_TT.rows(), nF = system.A_FF.rows(), nD = 50; // nD Dirichlet DoFs, coupled to everything
		std::int64_t n = nT + nF + nD;
		// The global numbering: a random permutation of (cells, faces, Dirichlet DoFs)
		std::vector<std::int64_t> global(n);
		for (std::int64_t i = 0; i < n; i++)
			global[i] = i;
		std::shuffle(global.begin(), global.end(), std::mt19937(7));
		std::vector<Eigen::Triplet<double>> triplets;
		auto add = [&](const HybridSystem::Matrix& M, std::int64_t firstRow, std::int64_t firstCol)
		{
			for (int k = 0; k < M.outerSize(); k++)
				for (HybridSystem::Matrix::InnerIterator it(M, k); it; ++it)
					triplets.emplace_back(global[firstRow + it.row()], global[firstCol + it.col()], it.value());
		};
		add(system.A_TT, 0, 0);
		add(system.A_TF, 0, nT);
		add(system.A_FT, nT, 0);
		add(system.A_FF, nT, nT);
		for (std::int64_t d = nT + nF; d < n; d++) // the Dirichlet DoFs: coupled to themselves and to a cell and a face
		{
			triplets.emplace_back(global[d], global[d], 1.0);
			triplets.emplace_back(global[d], global[d % nT], 0.5);
			triplets.emplace_back(global[d % nT], global[d], 0.5);
			triplets.emplace_back(global[d], global[nT + d % nF], 0.5);
			triplets.emplace_back(global[nT + d % nF], global[d], 0.5);
		}
		Eigen::SparseMatrix<double, Eigen::RowMajor, std::int64_t> M64(n, n);
		M64.setFromTriplets(triplets.begin(), triplets.end());
		std::vector<std::int32_t> columns(M64.innerIndexPtr(), M64.innerIndexPtr() + M64.nonZeros()); // 32-bit columns
		fhhos4::detail::BasicCSRView<std::int64_t, std::int32_t> M(n, n, M64.outerIndexPtr(), columns.data(), M64.valuePtr());

		// One DoF per cell and per face (degree 0), in the order of the blocks
		std::vector<std::int64_t> cellOffsets(nT + 1), cellDoFs(nT), faceOffsets(nF + 1), faceDoFs(nF);
		for (std::int64_t i = 0; i <= nT; i++)
			cellOffsets[i] = i;
		for (std::int64_t i = 0; i <= nF; i++)
			faceOffsets[i] = i;
		for (std::int64_t i = 0; i < nT; i++)
			cellDoFs[i] = global[i];
		for (std::int64_t i = 0; i < nF; i++)
			faceDoFs[i] = global[nT + i];
		fhhos4::DoFLists<std::int64_t> cells{ nT, cellOffsets.data(), cellDoFs.data() }, faces{ nF, faceOffsets.data(), faceDoFs.data() };

		fhhos4::HybridBlocks blocks = system.Symmetric ? fhhos4::ExtractBlocksSym(M64, cells, faces) : fhhos4::ExtractBlocksNonSym(M64, cells, faces);
		fhhos4::HybridBlocks mixed = fhhos4::detail::ToEigen(system.Symmetric ? fhhos4::detail::ExtractBlocksSym(M, cells, faces) : fhhos4::detail::ExtractBlocksNonSym(M, cells, faces));
		for (const fhhos4::HybridBlocks* b : { &blocks, &mixed })
		{
			if (system.Symmetric)
			{
				HybridSystem::Matrix lowerA_TT = system.A_TT.triangularView<Eigen::Lower>(), lowerA_FF = system.A_FF.triangularView<Eigen::Lower>();
				EXPECT_EQ((b->A_TT - lowerA_TT).norm(), 0);
				EXPECT_EQ((b->A_FF - lowerA_FF).norm(), 0);
				EXPECT_EQ(b->A_FT.rows(), 0);
			}
			else
			{
				EXPECT_EQ((b->A_TT - system.A_TT).norm(), 0);
				EXPECT_EQ((b->A_FT - system.A_FT).norm(), 0);
				EXPECT_EQ((b->A_FF - system.A_FF).norm(), 0);
			}
			EXPECT_EQ((b->A_TF - system.A_TF).norm(), 0);
		}

		// The vectors: b in the global numbering (zero on the Dirichlet DoFs: homogeneous conditions)
		Eigen::VectorXd b_T = Eigen::VectorXd::Random(nT), b_F = Eigen::VectorXd::Random(nF), b = Eigen::VectorXd::Zero(n);
		fhhos4::JoinVector(b_T, b_F, cells, faces, b);
		Eigen::VectorXd split_T(nT), split_F(nF);
		fhhos4::SplitVector(b, cells, faces, split_T, split_F);
		EXPECT_TRUE(split_T == b_T && split_F == b_F);

		fhhos4::Solver fromGlobal = ToySolver(), fromBlocks = ToySolver();
		if (system.Symmetric)
		{
			fromGlobal.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
			fromBlocks.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		}
		else
		{
			fromGlobal.SetupNonSym(blocks.A_TT, blocks.A_TF, blocks.A_FT, blocks.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
			fromBlocks.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		}
		Eigen::VectorXd x_T(nT), x_F = Eigen::VectorXd::Zero(nF), y_T(nT), y_F = Eigen::VectorXd::Zero(nF);
		fhhos4::Result r = fromBlocks.Solve(b_T, b_F, x_T, x_F);
		fhhos4::Result s = fromGlobal.Solve(b_T, b_F, y_T, y_F);
		EXPECT_TRUE(r.Converged) << asymmetry;
		EXPECT_EQ(s.Iterations, r.Iterations) << asymmetry;
		EXPECT_TRUE(y_T == x_T && y_F == x_F) << asymmetry;

		// The solution in the global numbering: the Dirichlet DoFs unchanged
		Eigen::VectorXd x = Eigen::VectorXd::Constant(n, 2.0);
		fhhos4::JoinVector(y_T, y_F, cells, faces, x);
		for (std::int64_t d = nT + nF; d < n; d++)
			EXPECT_EQ(x[global[d]], 2.0);
		EXPECT_EQ(x[global[0]], y_T[0]);
		EXPECT_EQ(x[global[nT]], y_F[0]);
	}
}

// The inputs not in the CSR format are refused, before the previous setup is replaced
TEST(UAMGLibrary, CSRFormat)
{
	HybridSystem system(16);
	fhhos4::Solver uamg = ToySolver();
	uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
	uamg.Solve(system.b, x);

	const HybridSystem::Matrix& A_TF = system.A_TF;
	std::vector<fhhos4::SparseIndex> rowPointers(A_TF.outerIndexPtr(), A_TF.outerIndexPtr() + A_TF.rows() + 1);
	std::vector<fhhos4::SparseIndex> columns(A_TF.innerIndexPtr(), A_TF.innerIndexPtr() + A_TF.nonZeros());
	auto setupWith = [&](const std::vector<fhhos4::SparseIndex>& p, const std::vector<fhhos4::SparseIndex>& c)
	{
		fhhos4::SparseMatrixMap view(A_TF.rows(), A_TF.cols(), A_TF.nonZeros(), p.data(), c.data(), A_TF.valuePtr());
		uamg.SetupSym(system.A_TT, view, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	};
	EXPECT_NO_THROW(setupWith(rowPointers, columns));
	std::vector<fhhos4::SparseIndex> unsorted = columns, duplicate = columns, outside = columns, shifted = rowPointers;
	std::swap(unsorted[0], unsorted[1]);
	duplicate[1] = duplicate[0];
	outside[5] = A_TF.cols();
	shifted[0] = 1;
	for (auto [p, c] : { std::pair{ &rowPointers, &unsorted }, { &rowPointers, &duplicate }, { &rowPointers, &outside }, { &shifted, &columns } })
	{
		EXPECT_THROW(setupWith(*p, *c), fhhos4::Error);
		EXPECT_TRUE(uamg.IsSetUp());
		Eigen::VectorXd y = Eigen::VectorXd::Zero(system.b.size());
		uamg.Solve(system.b, y);
		EXPECT_LT((y - x).norm(), 1e-12 * x.norm());
	}
}

// Whether SetupNonSym() accepts an argument A_FT of type AType: const Matrix& (a variable), Matrix (a temporary)
template <typename AType, typename = void>
struct SetupAccepts : std::false_type {};
template <typename AType>
struct SetupAccepts<AType, std::void_t<decltype(std::declval<fhhos4::Solver&>().SetupNonSym(std::declval<const HybridSystem::Matrix&>(), std::declval<const HybridSystem::Matrix&>(), std::declval<AType>(), std::declval<const HybridSystem::Matrix&>(), Eigen::VectorXd(), Eigen::VectorXd()))>> : std::true_type {};
static_assert(SetupAccepts<const HybridSystem::Matrix&>::value);
static_assert(!SetupAccepts<HybridSystem::Matrix>::value, "the solver keeps a reference to A_FT: a temporary A_FT must not compile");
static_assert(SetupAccepts<fhhos4::SparseMatrixMap>::value, "a temporary map owns no array: it may be given");

// GCR preconditioned by the K-cycle, which then iterates with GCR on the coarse levels: for any matrix, here symmetric
TEST(UAMGLibrary, GCR)
{
	HybridSystem system(64);
	fhhos4::Solver uamg = ToySolver();
	uamg.Krylov = fhhos4::Krylov::GCR;
	uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
	fhhos4::Result result = uamg.Solve(system.b, x);
	EXPECT_TRUE(result.Converged);
	EXPECT_LT(result.Iterations, 30);
	EXPECT_LT(RelativeError(system, x), 1e-8);
}

// Restart: the number of directions stored by FCG (truncated, 1 by default) and GCR (restarted, 10 by default). 3
// converges, not as the default. Not GCR(1) nor GCR(2): the minimal residual method stagnates on this system.
TEST(UAMGLibrary, Restart)
{
	HybridSystem system(64);
	for (fhhos4::Krylov krylov : { fhhos4::Krylov::FCG, fhhos4::Krylov::GCR })
	{
		SCOPED_TRACE(krylov == fhhos4::Krylov::FCG ? "FCG" : "GCR");
		fhhos4::Result results[2];
		for (int restart : { -1, 3 })
		{
			fhhos4::Solver uamg = ToySolver();
			uamg.Krylov = krylov;
			uamg.Restart = restart;
			uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
			Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
			fhhos4::Result result = uamg.Solve(system.b, x);
			EXPECT_TRUE(result.Converged);
			EXPECT_LT(result.Iterations, 40);
			EXPECT_LT(RelativeError(system, x), 1e-8);
			results[restart > 0] = result;
		}
		EXPECT_TRUE(results[0].Iterations != results[1].Iterations || results[0].RelativeResidual != results[1].RelativeResidual);
	}
}

// CoarseSolver::MUMPS: the iterations of Eigen's factorizations, symmetric (LDL^T) and non-symmetric (LU); refused if
// compiled without MUMPS
TEST(UAMGLibrary, MUMPSCoarseSolver)
{
	for (bool symmetric : { true, false })
	{
		HybridSystem system = symmetric ? HybridSystem(64) : NonsymmetricSystem(64, 0.3);
		auto setup = [&system](fhhos4::Solver& solver)
		{
			if (system.Symmetric)
				solver.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
			else
				solver.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		};
		fhhos4::Solver eigen = ToySolver(), mumps = ToySolver();
		mumps.CoarseSolver = fhhos4::CoarseSolver::MUMPS;
#ifdef MUMPS_ENABLED
		setup(eigen);
		setup(mumps);
		Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size()), y = x;
		fhhos4::Result r = eigen.Solve(system.b, x);
		fhhos4::Result s = mumps.Solve(system.b, y);
		EXPECT_TRUE(s.Converged);
		EXPECT_EQ(s.Iterations, r.Iterations) << "symmetric " << symmetric;
		EXPECT_LT(RelativeError(system, y), 1e-8);
#else
		EXPECT_THROW(setup(mumps), fhhos4::Error);
#endif
	}
}

// The default smoothers: the Chebyshev of the fourth kind of degree 2 for a symmetric matrix, the same results on 4 and
// 1 threads; for a non-symmetric one, the l1 hybrid Gauss-Seidel on any number of threads (here at k = 0: the scalar
// one; on 1 thread, the sequential sweep)
TEST(UAMGLibrary, DefaultSmoothers)
{
	for (bool symmetric : { true, false })
	{
		HybridSystem system = symmetric ? HybridSystem(64) : NonsymmetricSystem(64, 0.3);
		Eigen::VectorXd onFourThreads;
		for (int threads : { 4, 1 })
		{
			fhhos4::Solver uamg = ToySolver();
			uamg.PreSmoother = fhhos4::Smoother::Default;
			uamg.PostSmoother = fhhos4::Smoother::Default;
			uamg.Threads = threads;
			uamg.Verbosity = 3; // prints the smoothers
			::testing::internal::CaptureStdout();
			if (symmetric)
				uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
			else
				uamg.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
			Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
			fhhos4::Result result = uamg.Solve(system.b, x);
			std::string output = ::testing::internal::GetCapturedStdout();
			std::string description = std::string(symmetric ? "symmetric" : "non-symmetric") + ", " + std::to_string(threads) + " threads";
			bool chebyshev = symmetric, hybrid = !symmetric;
			EXPECT_EQ(output.find("PreSmoothing        : 2 iterations of Chebyshev (4th kind") != std::string::npos, chebyshev) << description;
			EXPECT_EQ(output.find("PostSmoothing       : 2 iterations of Chebyshev (4th kind") != std::string::npos, chebyshev) << description;
			EXPECT_EQ(output.find("1 iteration of l1 Hybrid Gauss-Seidel (forward)") != std::string::npos, hybrid) << description;
			EXPECT_EQ(output.find("1 iteration of l1 Hybrid Gauss-Seidel (backward)") != std::string::npos, hybrid) << description;
			EXPECT_TRUE(result.Converged) << description;
			EXPECT_LT(result.Iterations, 30) << description;
			EXPECT_LT(RelativeError(system, x), 1e-8) << description;
			if (threads == 4)
				onFourThreads = x;
			else if (symmetric) // Chebyshev: the same results whatever the number of threads
				EXPECT_TRUE((x.array() == onFourThreads.array()).all()) << description;
		}
	}
}

// The Chebyshev smoothers (first and fourth kind), of degree 2 by default, the post-smoother being the pre-smoother by
// default
TEST(UAMGLibrary, ChebyshevSmoothers)
{
	HybridSystem system(64);
	for (auto [smoother, kind] : { std::pair{ fhhos4::Smoother::BlockChebyshevFirstKind, "1st kind" }, { fhhos4::Smoother::BlockChebyshevFourthKind, "4th kind" } })
	{
		fhhos4::Solver uamg = ToySolver();
		uamg.PreSmoother = smoother;
		uamg.PostSmoother = fhhos4::Smoother::Default;
		uamg.Verbosity = 3; // prints the smoothers
		::testing::internal::CaptureStdout();
		uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
		fhhos4::Result result = uamg.Solve(system.b, x);
		std::string output = ::testing::internal::GetCapturedStdout();
		EXPECT_NE(output.find("PreSmoothing        : 2 iterations of Chebyshev (" + std::string(kind)), std::string::npos) << kind;
		EXPECT_NE(output.find("PostSmoothing       : 2 iterations of Chebyshev (" + std::string(kind)), std::string::npos) << kind;
		EXPECT_TRUE(result.Converged) << kind;
		EXPECT_LT(result.Iterations, 30) << kind;
		EXPECT_LT(RelativeError(system, x), 1e-8) << kind;
	}
}

// The default post-smoother: the adjoint of the pre-smoother, which makes the cycle symmetric (here at k = 0: the
// scalar kernels)
TEST(UAMGLibrary, DefaultPostSmoother)
{
	HybridSystem system(32);
	std::vector<std::pair<fhhos4::Smoother, std::string>> cases = {
		{ fhhos4::Smoother::BlockGaussSeidel,               "Gauss-Seidel (backward)" },
		{ fhhos4::Smoother::BackwardBlockGaussSeidel,       "Gauss-Seidel (forward)" },
		{ fhhos4::Smoother::SymmetricBlockGaussSeidel,      "Symmetric Gauss-Seidel" },
		{ fhhos4::Smoother::HybridBlockGaussSeidel,         "Hybrid Gauss-Seidel (backward)" },
		{ fhhos4::Smoother::HybridBackwardBlockGaussSeidel, "Hybrid Gauss-Seidel (forward)" },
		{ fhhos4::Smoother::L1HybridBlockGaussSeidel,         "l1 Hybrid Gauss-Seidel (backward)" },
		{ fhhos4::Smoother::L1HybridBackwardBlockGaussSeidel, "l1 Hybrid Gauss-Seidel (forward)" },
		{ fhhos4::Smoother::DampedBlockJacobi,              "Jacobi (omega=2/3)" }
	};
	for (const auto& [preSmoother, postSmoother] : cases)
	{
		fhhos4::Solver uamg = ToySolver();
		uamg.PreSmoother = preSmoother;
		uamg.PostSmoother = fhhos4::Smoother::Default;
		uamg.Verbosity = 3; // prints the smoothers
		::testing::internal::CaptureStdout();
		uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
		fhhos4::Result result = uamg.Solve(system.b, x);
		std::string output = ::testing::internal::GetCapturedStdout();
		EXPECT_NE(output.find("PostSmoothing       : 1 iteration of " + postSmoother), std::string::npos) << postSmoother;
		EXPECT_TRUE(result.Converged) << postSmoother;
		EXPECT_LT(RelativeError(system, x), 1e-8) << postSmoother;
	}
}

// The reproducible modes on one process (ADR-0024). ReproducibilityMode::OnAnyNThreads: the same solution bit for bit on
// 1 and 4 threads, symmetric (the default Chebyshev) and not (the default l1 block Gauss-Seidel, sequential: not the
// hybrid one of the other modes); a hybrid smoother set, as pre- or post-smoother, refused there, allowed in
// OnFixedNThreads
TEST(UAMGLibrary, ReproducibleOnAnyNumberOfThreads)
{
	for (bool symmetric : { true, false })
	{
		HybridSystem system = symmetric ? HybridSystem(64) : NonsymmetricSystem(64, 0.3);
		auto setup = [&](fhhos4::Solver& uamg)
		{
			if (symmetric)
				uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
			else
				uamg.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		};
		std::string description = symmetric ? "symmetric" : "non-symmetric";
		Eigen::VectorXd onOneThread;
		for (int threads : { 1, 4 })
		{
			fhhos4::Solver uamg = ToySolver();
			uamg.PreSmoother = fhhos4::Smoother::Default;
			uamg.PostSmoother = fhhos4::Smoother::Default;
			uamg.Reproducibility = fhhos4::ReproducibilityMode::OnAnyNThreads;
			uamg.Threads = threads;
			uamg.Verbosity = 3; // prints the smoothers
			::testing::internal::CaptureStdout();
			setup(uamg);
			Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
			fhhos4::Result result = uamg.Solve(system.b, x);
			std::string output = ::testing::internal::GetCapturedStdout();
			EXPECT_TRUE(result.Converged) << description;
			EXPECT_EQ(output.find("Hybrid Gauss-Seidel"), std::string::npos) << description;
			if (!symmetric)
				EXPECT_NE(output.find("1 iteration of l1 Gauss-Seidel (forward)"), std::string::npos) << description;
			if (threads == 1)
				onOneThread = x;
			else
				EXPECT_TRUE((x.array() == onOneThread.array()).all()) << description;
		}
	}

	HybridSystem system = NonsymmetricSystem(16, 0.3);
	for (auto [preSmoother, postSmoother] : { std::pair{ fhhos4::Smoother::HybridBlockGaussSeidel, fhhos4::Smoother::Default },
	                                          { fhhos4::Smoother::BlockGaussSeidel, fhhos4::Smoother::L1HybridBackwardBlockGaussSeidel } })
	{
		fhhos4::Solver hybrid = ToySolver();
		hybrid.PreSmoother = preSmoother;
		hybrid.PostSmoother = postSmoother;
		hybrid.Reproducibility = fhhos4::ReproducibilityMode::OnAnyNThreads;
		try
		{
			hybrid.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
			ADD_FAILURE() << "a hybrid smoother accepted in OnAnyNThreads";
		}
		catch (const fhhos4::Error& e)
		{
			EXPECT_NE(std::string(e.what()).find("fhhos4::Solver: ReproducibilityMode::OnAnyNThreads"), std::string::npos) << e.what();
			EXPECT_NE(std::string(e.what()).find("L1BlockGaussSeidel"), std::string::npos) << e.what();
		}
		hybrid.Reproducibility = fhhos4::ReproducibilityMode::OnFixedNThreads;
		EXPECT_NO_THROW(hybrid.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne));
	}
}

// The l1 block Gauss-Seidel (L1BlockGaussSeidel) on one process, where no row is coupled to another process: the block
// Gauss-Seidel bit for bit, their default post-smoothers the backward sweeps; non-symmetric, faces of degree 0 (the
// scalar kernels) and 1 (blocks of 2: a second face function, coupled to no cell)
TEST(UAMGLibrary, L1BlockGaussSeidelOnOneProcess)
{
	HybridSystem system = NonsymmetricSystem(32, 0.3);
	Blocks degree0{ system.A_TT, system.A_TF, system.A_FT, system.A_FF };
	Eigen::MatrixXd one = Eigen::MatrixXd::Identity(1, 1), firstFaceFunction(1, 2), faceFunctions(2, 2);
	firstFaceFunction << 1, 0;
	faceFunctions << 1, 0, 0, 2;
	for (int faceDegree : { 0, 1 })
	{
		Blocks blocks = faceDegree == 0 ? degree0 : Kron(degree0, one, firstFaceFunction, faceFunctions);
		Eigen::VectorXd b_T = Eigen::VectorXd::Random(blocks.A_TT.rows()), b_F = Eigen::VectorXd::Random(blocks.A_FF.rows());
		auto solve = [&](fhhos4::Smoother smoother)
		{
			fhhos4::Solver uamg = ToySolver();
			uamg.FaceDegree = faceDegree;
			uamg.PreSmoother = smoother;
			uamg.PostSmoother = fhhos4::Smoother::Default;
			uamg.Verbosity = 3; // prints the smoothers
			::testing::internal::CaptureStdout();
			uamg.SetupNonSym(blocks.A_TT, blocks.A_TF, blocks.A_FT, blocks.A_FF, Constants(system.CellInterpOfOne, blocks.A_TT.rows()), Constants(system.FaceInterpOfOne, blocks.A_FF.rows()));
			Eigen::VectorXd x_T(blocks.A_TT.rows()), x_F = Eigen::VectorXd::Zero(blocks.A_FF.rows());
			EXPECT_TRUE(uamg.Solve(b_T, b_F, x_T, x_F).Converged);
			std::string output = ::testing::internal::GetCapturedStdout();
			bool l1 = smoother == fhhos4::Smoother::L1BlockGaussSeidel;
			EXPECT_EQ(output.find("PostSmoothing       : 1 iteration of l1 Gauss-Seidel (backward)") != std::string::npos || output.find("PostSmoothing       : 1 iteration of l1 Block Gauss-Seidel (backward") != std::string::npos, l1) << output;
			Eigen::VectorXd x(x_T.rows() + x_F.rows());
			x << x_T, x_F;
			return x;
		};
		Eigen::VectorXd l1 = solve(fhhos4::Smoother::L1BlockGaussSeidel), plain = solve(fhhos4::Smoother::BlockGaussSeidel);
		EXPECT_TRUE((l1.array() == plain.array()).all()) << "faces of degree " << faceDegree;
	}
}

// GhostGlobalNumbers from a container, read in place; int32 numbers refused
TEST(UAMGLibrary, GhostGlobalNumbers)
{
	std::vector<std::int64_t> numbers = { 0, 5, 7 };
	fhhos4::GhostGlobalNumbers fromVector = numbers;
	EXPECT_EQ(fromVector.Count, 3);
	EXPECT_EQ(fromVector.Numbers, numbers.data());
	Eigen::Matrix<std::int64_t, Eigen::Dynamic, 1> eigenNumbers(2);
	EXPECT_EQ(fhhos4::GhostGlobalNumbers(eigenNumbers).Count, 2);
	static_assert(!std::is_convertible_v<std::vector<int>, fhhos4::GhostGlobalNumbers>);
}

// MergeOffDiag() on the rows of a process in two parts, as PETSc and hypre store them (no MPI
// needed): the faces of 2 DoFs numbered 0-7 (the process owns 3 and 4: the DoFs 6-9), the cells of 1 DoF numbered 0-3
// (it owns 1 and 2). The ghost faces 0, 5, 7 (the face 0 through the DoF 1 in A_TF and the DoF 0 in A_FF), the ghost
// cells 0, 3, numbered locally after the own ones by increasing global number.
TEST(UAMGLibrary, MergeOffDiag)
{
	auto matrix = [](int rows, int cols, std::vector<Eigen::Triplet<double>> entries)
	{
		fhhos4::SparseMatrix M(rows, cols);
		M.setFromTriplets(entries.begin(), entries.end());
		M.makeCompressed();
		return M;
	};
	// The diagonal parts (local columns), the off-diagonal ones (the global numbers of their columns: the DoF k of the
	// face f is 2 f + k)
	fhhos4::SparseMatrix A_FF_diag = matrix(4, 4, { { 0, 0, 1 }, { 0, 1, 2 }, { 1, 0, 4 }, { 1, 1, 5 }, { 2, 2, 7 }, { 3, 3, 8 } });
	fhhos4::SparseMatrix A_FF_offd = matrix(4, 2, { { 0, 1, 3 }, { 2, 0, 6 } });
	std::vector<std::int32_t> A_FF_offdColumns = { 0, 14 };
	fhhos4::SparseMatrix A_TF_diag = matrix(2, 4, { { 0, 0, 10 }, { 1, 3, 12 } });
	fhhos4::SparseMatrix A_TF_offd = matrix(2, 3, { { 0, 0, 9 }, { 0, 2, 11 }, { 1, 1, 13 } });
	std::vector<std::int32_t> A_TF_offdColumns = { 1, 10, 15 };
	fhhos4::SparseMatrix A_FT_diag = matrix(4, 2, { { 0, 0, 15 } });
	fhhos4::SparseMatrix A_FT_offd = matrix(4, 2, { { 0, 0, 14 }, { 2, 1, 16 } });
	std::vector<std::int32_t> A_FT_offdColumns = { 0, 3 };
	// Local columns: the faces 3, 4, then 0, 5, 7; the cells 1, 2, then 0, 3
	fhhos4::SparseMatrix localA_FF = matrix(4, 10, { { 0, 0, 1 }, { 0, 1, 2 }, { 0, 8, 3 }, { 1, 0, 4 }, { 1, 1, 5 }, { 2, 4, 6 }, { 2, 2, 7 }, { 3, 3, 8 } });
	fhhos4::SparseMatrix localA_TF = matrix(2, 10, { { 0, 5, 9 }, { 0, 0, 10 }, { 0, 9, 11 }, { 1, 3, 12 }, { 1, 6, 13 } });
	fhhos4::SparseMatrix localA_FT = matrix(4, 4, { { 0, 2, 14 }, { 0, 0, 15 }, { 2, 3, 16 } });

	fhhos4::DistributedBlocks sym = fhhos4::MergeOffDiag(A_TF_diag, A_TF_offd, A_TF_offdColumns.data(), A_FF_diag, A_FF_offd, A_FF_offdColumns.data(), 2);
	EXPECT_EQ(sym.FaceGhostGlobalNumbers, (std::vector<std::int64_t>{ 0, 5, 7 }));
	EXPECT_TRUE(sym.CellGhostGlobalNumbers.empty());
	EXPECT_EQ(sym.A_FF.cols(), 10);
	EXPECT_EQ(sym.A_FF.nonZeros(), localA_FF.nonZeros());
	EXPECT_EQ(fhhos4::SparseMatrix(sym.A_FF - localA_FF).norm(), 0);
	EXPECT_EQ(sym.A_TF.nonZeros(), localA_TF.nonZeros());
	EXPECT_EQ(fhhos4::SparseMatrix(sym.A_TF - localA_TF).norm(), 0);
	EXPECT_EQ(sym.A_FT.rows(), 0);

	// 64-bit indices and global numbers (e.g. PETSc compiled with them)
	using Matrix64 = Eigen::SparseMatrix<double, Eigen::RowMajor, std::int64_t>;
	Matrix64 tfDiag = A_TF_diag, tfOffd = A_TF_offd, ftDiag = A_FT_diag, ftOffd = A_FT_offd, ffDiag = A_FF_diag, ffOffd = A_FF_offd;
	std::vector<std::int64_t> tfColumns(A_TF_offdColumns.begin(), A_TF_offdColumns.end()), ftColumns(A_FT_offdColumns.begin(), A_FT_offdColumns.end()),
		ffColumns(A_FF_offdColumns.begin(), A_FF_offdColumns.end());
	fhhos4::DistributedBlocks nonsym = fhhos4::MergeOffDiag(tfDiag, tfOffd, tfColumns.data(), ftDiag, ftOffd, ftColumns.data(), ffDiag, ffOffd, ffColumns.data(), 2, 1);
	EXPECT_EQ(nonsym.FaceGhostGlobalNumbers, sym.FaceGhostGlobalNumbers);
	EXPECT_EQ(nonsym.CellGhostGlobalNumbers, (std::vector<std::int64_t>{ 0, 3 }));
	EXPECT_EQ(fhhos4::SparseMatrix(nonsym.A_FF - localA_FF).norm(), 0);
	EXPECT_EQ(fhhos4::SparseMatrix(nonsym.A_FT - localA_FT).norm(), 0);

	// Refused: a block size < 1, or not dividing the faces of the process; parts of different rows; A_TF_diag without
	// the columns of A_FF_diag; off-diagonal columns not increasing; A_FT_diag without the columns of the cells of the
	// process
	auto mergeSym = [&](const fhhos4::SparseMatrix& tfDiag, const std::vector<std::int32_t>& ffColumns, int blockSize)
	{
		return fhhos4::MergeOffDiag(tfDiag, A_TF_offd, A_TF_offdColumns.data(), A_FF_diag, A_FF_offd, ffColumns.data(), blockSize);
	};
	EXPECT_THROW(mergeSym(A_TF_diag, A_FF_offdColumns, 0), fhhos4::Error);
	EXPECT_THROW(mergeSym(A_TF_diag, A_FF_offdColumns, 3), fhhos4::Error);
	EXPECT_THROW(mergeSym(matrix(3, 4, {}), A_FF_offdColumns, 2), fhhos4::Error);
	EXPECT_THROW(mergeSym(matrix(2, 6, {}), A_FF_offdColumns, 2), fhhos4::Error);
	EXPECT_THROW(mergeSym(A_TF_diag, { 14, 0 }, 2), fhhos4::Error);
	EXPECT_THROW(fhhos4::MergeOffDiag(A_TF_diag, A_TF_offd, A_TF_offdColumns.data(), matrix(4, 3, {}), A_FT_offd, A_FT_offdColumns.data(), A_FF_diag, A_FF_offd, A_FF_offdColumns.data(), 2, 1), fhhos4::Error);
}

// CellBlockSize(), FaceBlockSize(): the DoFs of a cell and a face from the parameters (VectorComponents not set: 1);
// refused before they are set (the space too: P and Q differ here), or inferred by a setup
TEST(UAMGLibrary, BlockSizes)
{
	fhhos4::Solver solver;
	EXPECT_THROW(solver.FaceBlockSize(), fhhos4::Error);
	solver.Dimension = 3;
	solver.FaceDegree = 2;
	solver.CellDegree = 1;
	EXPECT_THROW(solver.FaceBlockSize(), fhhos4::Error);
	solver.PolynomialSpace = fhhos4::PolynomialSpace::P;
	EXPECT_EQ(solver.FaceBlockSize(), 6); // P^2 in 2D
	EXPECT_EQ(solver.CellBlockSize(), 4); // P^1 in 3D
	solver.PolynomialSpace = fhhos4::PolynomialSpace::Q;
	EXPECT_EQ(solver.FaceBlockSize(), 9);
	EXPECT_EQ(solver.CellBlockSize(), 8);
	solver.VectorComponents = 2;
	EXPECT_EQ(solver.FaceBlockSize(), 18);
	EXPECT_EQ(solver.CellBlockSize(), 16);
}

// The toy system ⊗ (C_TT, C_TF, G) with random C_TT (symmetric positive definite) and C_TF, cellDoFs x cellDoFs and
// cellDoFs x faceDoFs, G = C_TF^T C_TT^{-1} C_TF: the condensed matrix A ⊗ G, symmetric positive definite; the blocks
// dense (no coefficient 0)
Blocks DenseBlocks(const HybridSystem& system, int cellDoFs, int faceDoFs)
{
	std::mt19937 generator(cellDoFs);
	std::uniform_real_distribution<double> coefficient(0.5, 1);
	Eigen::MatrixXd B = Eigen::MatrixXd::NullaryExpr(cellDoFs, cellDoFs, [&]() { return coefficient(generator); });
	Eigen::MatrixXd C_TT = B * B.transpose() + cellDoFs * Eigen::MatrixXd::Identity(cellDoFs, cellDoFs);
	Eigen::MatrixXd C_TF = Eigen::MatrixXd::NullaryExpr(cellDoFs, faceDoFs, [&]() { return coefficient(generator); });
	Eigen::MatrixXd G = C_TF.transpose() * C_TT.llt().solve(C_TF);
	return Kron(Blocks{ system.A_TT, system.A_TF, system.A_FT, system.A_FF }, C_TT, C_TF, G);
}

// The discretization inferred from the blocks (ADR-0023), only VectorComponents set: the parameters of the system,
// written into the solver, and the iterations of the solver with all of them set. At degree 0 (Dimension and
// PolynomialSpace not needed: printed so at Verbosity 1, set to 2 and P); 3 DoFs per cell and per face (the toy system ⊗
// dense blocks: 2D, P, k = 2, l = 1, the only discretization of these DoFs). Dimension and the degrees set (ToySolver()):
// the space alone, from the sizes (4 DoFs per cell and 2 per face in 2D at k = l = 1: Q), VectorComponents 1. Refused:
// VectorComponents not set; an ambiguity (64 DoFs per cell and 9 per face: 3D Q k=2 l=3, or 2D Q k=8 l=7), nothing
// written, Dimension proposed, which then resolves it.
TEST(UAMGLibrary, InferredDiscretization)
{
	auto solve = [](fhhos4::Solver& solver, const Blocks& blocks, const HybridSystem& system)
	{
		solver.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, Constants(system.CellInterpOfOne, blocks.A_TT.rows()), Constants(system.FaceInterpOfOne, blocks.A_TF.cols()));
		Eigen::VectorXd b_T = Eigen::VectorXd::Ones(blocks.A_TT.rows()), b_F = Eigen::VectorXd::Zero(blocks.A_FF.rows());
		Eigen::VectorXd x_T(blocks.A_TT.rows()), x_F = Eigen::VectorXd::Zero(blocks.A_FF.rows());
		fhhos4::Result result = solver.Solve(b_T, b_F, x_T, x_F);
		EXPECT_TRUE(result.Converged);
		return result.Iterations;
	};
	auto inferred = []()
	{
		fhhos4::Solver solver = ToySolver();
		solver.Dimension = -1;
		solver.FaceDegree = -1;
		solver.CellDegree = -1;
		solver.VectorComponents = 1;
		return solver;
	};
	auto expect = [](const fhhos4::Solver& solver, int dimension, fhhos4::PolynomialSpace space, int faceDegree, int cellDegree)
	{
		EXPECT_EQ(solver.Dimension, dimension);
		EXPECT_TRUE(solver.PolynomialSpace == space);
		EXPECT_EQ(solver.FaceDegree, faceDegree);
		EXPECT_EQ(solver.CellDegree, cellDegree);
		EXPECT_EQ(solver.VectorComponents, 1);
	};
	fhhos4::PolynomialSpace P = fhhos4::PolynomialSpace::P, Q = fhhos4::PolynomialSpace::Q;
	EXPECT_TRUE(fhhos4::Solver().PolynomialSpace == fhhos4::PolynomialSpace::Inferred);
	EXPECT_EQ(fhhos4::Solver().VectorComponents, -1);

	HybridSystem system(32);
	Blocks degree0{ system.A_TT, system.A_TF, system.A_FT, system.A_FF };
	fhhos4::Solver set = ToySolver(), fromTheBlocks = inferred();
	int iterations = solve(set, degree0, system);
	expect(set, 2, P, 0, 0);
	fromTheBlocks.Verbosity = 1;
	testing::internal::CaptureStdout();
	EXPECT_EQ(solve(fromTheBlocks, degree0, system), iterations);
	std::string output = testing::internal::GetCapturedStdout();
	EXPECT_NE(output.find("fhhos4: inferred from the blocks, 1 DoF per cell and 1 per face (1 component): Dimension 2 (not needed), PolynomialSpace P (not needed), FaceDegree 0, CellDegree 0\n"), std::string::npos) << output;
	expect(fromTheBlocks, 2, P, 0, 0);

	Blocks three = DenseBlocks(system, 3, 3);
	set.FaceDegree = 2;
	set.CellDegree = 1;
	fromTheBlocks = inferred();
	EXPECT_EQ(solve(fromTheBlocks, three, system), solve(set, three, system));
	expect(fromTheBlocks, 2, P, 2, 1);
	EXPECT_EQ(fromTheBlocks.CellBlockSize(), 3);
	EXPECT_EQ(fromTheBlocks.FaceBlockSize(), 3);

	fhhos4::Solver degrees = ToySolver();
	degrees.FaceDegree = 1;
	degrees.CellDegree = 1;
	solve(degrees, DenseBlocks(system, 4, 2), system);
	expect(degrees, 2, Q, 1, 1);

	fhhos4::Solver noComponents = inferred();
	noComponents.VectorComponents = -1;
	try
	{
		noComponents.SetupSym(three.A_TT, three.A_TF, three.A_FF, Constants(system.CellInterpOfOne, three.A_TT.rows()), Constants(system.FaceInterpOfOne, three.A_TF.cols()));
		ADD_FAILURE() << "VectorComponents not set accepted";
	}
	catch (const fhhos4::Error& e)
	{
		EXPECT_NE(std::string(e.what()).find("set VectorComponents"), std::string::npos) << e.what();
	}

	HybridSystem small(4);
	Blocks ambiguous = DenseBlocks(small, 64, 9);
	fhhos4::Solver ambiguity = inferred();
	try
	{
		ambiguity.SetupSym(ambiguous.A_TT, ambiguous.A_TF, ambiguous.A_FF, Constants(small.CellInterpOfOne, ambiguous.A_TT.rows()), Constants(small.FaceInterpOfOne, ambiguous.A_TF.cols()));
		ADD_FAILURE() << "an ambiguity accepted";
	}
	catch (const fhhos4::Error& e)
	{
		EXPECT_EQ(std::string(e.what()), "fhhos4: 64 DoFs per cell and 9 per face (1 component) fit discretizations that need different solvers:\n"
		                                 "  Dimension 3, Q, face degree 2, cell degree 3\n"
		                                 "  Dimension 2, Q, face degree 8, cell degree 7\n"
		                                 "Set Dimension (2 or 3).");
	}
	EXPECT_EQ(ambiguity.Dimension, -1);
	EXPECT_FALSE(ambiguity.IsSetUp());
	ambiguity.Dimension = 3;
	solve(ambiguity, ambiguous, small);
	expect(ambiguity, 3, Q, 2, 3);
}

// L1Theta: the theta of the l1 Gauss-Seidel smoothers, here on 4 threads (the rows coupled to other chunks have l1
// terms): other values, other iterates; 0, the hybrid block Gauss-Seidel's
TEST(UAMGLibrary, L1Theta)
{
	HybridSystem system = NonsymmetricSystem(64, 0.3);
	auto solve = [&](fhhos4::Smoother smoother, double theta, std::string* output = nullptr)
	{
		fhhos4::Solver uamg = ToySolver();
		uamg.PreSmoother = smoother;
		uamg.PostSmoother = fhhos4::Smoother::Default;
		uamg.L1Theta = theta;
		uamg.Threads = 4;
		uamg.Tolerance = 1e-30; // never reached
		uamg.MaxIterations = 3;
		uamg.Verbosity = output ? 3 : 0; // prints the smoothers
		if (output)
			::testing::internal::CaptureStdout();
		uamg.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
		uamg.Solve(system.b, x);
		if (output)
			*output = ::testing::internal::GetCapturedStdout();
		return x;
	};
	std::string withL1, withoutL1;
	Eigen::VectorXd half = solve(fhhos4::Smoother::L1HybridBlockGaussSeidel, 0.5, &withL1);
	Eigen::VectorXd one = solve(fhhos4::Smoother::L1HybridBlockGaussSeidel, 1);
	Eigen::VectorXd zero = solve(fhhos4::Smoother::L1HybridBlockGaussSeidel, 0, &withoutL1);
	Eigen::VectorXd hybrid = solve(fhhos4::Smoother::HybridBlockGaussSeidel, 0.5);
	EXPECT_NE(withL1.find("l1 Hybrid Gauss-Seidel (forward)"), std::string::npos) << withL1;
	EXPECT_EQ(withoutL1.find("l1 Hybrid"), std::string::npos) << withoutL1;
	EXPECT_NE(withoutL1.find("Hybrid Gauss-Seidel (forward)"), std::string::npos) << withoutL1;
	EXPECT_GT((one - half).norm(), 1e-6 * half.norm());
	EXPECT_TRUE((zero.array() == hybrid.array()).all());

	fhhos4::Solver negative = ToySolver();
	negative.L1Theta = -0.5;
	EXPECT_THROW(negative.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
}

// U-AMG alone (no FCG)
TEST(UAMGLibrary, MultigridAlone)
{
	HybridSystem system(64);
	fhhos4::Solver uamg = ToySolver();
	uamg.Krylov = fhhos4::Krylov::None;
	uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
	EXPECT_TRUE(uamg.Solve(system.b, x).Converged);
	EXPECT_LT(RelativeError(system, x), 1e-8);
}

// KCycleMinimumOperatorReduction: 0 (the second Krylov iteration of the K-cycle decided by the residual alone), a
// value under the reduction of all the levels (the same iterations), and a value above the reduction of all the levels (one iteration on each): the same solution. One iteration
// on all the levels takes more iterations than the residual's rule; a negative value is refused.
TEST(UAMGLibrary, KCycleMinimumOperatorReduction)
{
	// Faces of degree 1 (the system of VectorComponents, whose two face functions are not coupled): the level of degree
	// 0 has 1.14 times fewer non-zeros than the finest
	HybridSystem system(64);
	Eigen::MatrixXd one = Eigen::MatrixXd::Identity(1, 1), firstFaceFunction(1, 2), faceFunctions(2, 2);
	firstFaceFunction << 1, 0;
	faceFunctions << 1, 0, 0, 2;
	Blocks blocks = Kron(Blocks{ system.A_TT, system.A_TF, system.A_FT, system.A_FF }, one, firstFaceFunction, faceFunctions);
	Eigen::VectorXd b_T = Eigen::VectorXd::Random(blocks.A_TT.rows()), b_F = Eigen::VectorXd::Random(blocks.A_FF.rows());
	std::map<double, int> iterations;
	std::map<double, Eigen::VectorXd> solutions;
	for (double minimumReduction : { 0.0, 1.1, 1e9 })
	{
		fhhos4::Solver uamg = ToySolver();
		uamg.FaceDegree = 1;
		uamg.KCycleMinimumOperatorReduction = minimumReduction;
		uamg.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, Constants(system.CellInterpOfOne, blocks.A_TT.rows(), 1), Constants(system.FaceInterpOfOne, blocks.A_TF.cols(), 1));
		Eigen::VectorXd x_T(blocks.A_TT.rows());
		solutions[minimumReduction] = Eigen::VectorXd::Zero(blocks.A_FF.rows());
		fhhos4::Result result = uamg.Solve(b_T, b_F, x_T, solutions[minimumReduction]);
		EXPECT_TRUE(result.Converged) << minimumReduction;
		EXPECT_LT((solutions[minimumReduction] - solutions[0.0]).norm() / solutions[0.0].norm(), 1e-8) << minimumReduction;
		iterations[minimumReduction] = result.Iterations;
	}
	EXPECT_EQ(iterations[1.1], iterations[0.0]); // no level less than 1.1 times smaller
	EXPECT_GT(iterations[1e9], iterations[0.0]);

	fhhos4::Solver negative = ToySolver();
	negative.KCycleMinimumOperatorReduction = -1;
	EXPECT_THROW(negative.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
}

// Mixed precision (MixedPrecision, the default: the levels in single precision), with the Chebyshev smoothers (the
// default for a symmetric matrix) and the block Gauss-Seidel (scalar at degree 0): the Krylov methods and the cycles
// alone (each one on the residual of the current x, in double) reach the tolerance of the double precision, in the
// iterations of the double precision (within 1); also a non-symmetric system, with its defaults (GCR, the l1 hybrid
// block Gauss-Seidel). With the options that the mixed precision doesn't support (here the damped block Jacobi
// smoothers), the levels are in double: the same solution.
TEST(UAMGLibrary, MixedPrecision)
{
	HybridSystem system(64);
	for (bool chebyshev : { true, false })
	{
		for (fhhos4::Krylov krylov : { fhhos4::Krylov::FCG, fhhos4::Krylov::GCR, fhhos4::Krylov::None })
		{
			int iterations[2];
			for (bool mixed : { false, true })
			{
				std::string label = "Krylov " + std::to_string((int)krylov) + (chebyshev ? ", Chebyshev" : ", block Gauss-Seidel") + (mixed ? ", mixed precision" : ", double precision");
				fhhos4::Solver uamg = ToySolver();
				if (chebyshev)
				{
					uamg.PreSmoother = fhhos4::Smoother::Default;
					uamg.PostSmoother = fhhos4::Smoother::Default;
				}
				uamg.Krylov = krylov;
				uamg.MixedPrecision = mixed;
				uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
				Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
				fhhos4::Result result = uamg.Solve(system.b, x);
				EXPECT_TRUE(result.Converged) << label;
				EXPECT_LT(result.RelativeResidual, 1e-10) << label;
				EXPECT_LT(RelativeError(system, x), 1e-8) << label;
				iterations[mixed] = result.Iterations;
				// Non-zero initial guess: x is the solution already
				EXPECT_LE(uamg.Solve(system.b, x).Iterations, 1) << label;
			}
			EXPECT_NEAR(iterations[1], iterations[0], 1) << "Krylov " << (int)krylov << (chebyshev ? ", Chebyshev" : ", block Gauss-Seidel");
		}
	}

	HybridSystem nonsymmetric = NonsymmetricSystem(64, 0.3);
	int iterations[2];
	for (bool mixed : { false, true })
	{
		std::string label = std::string("non-symmetric") + (mixed ? ", mixed precision" : ", double precision");
		fhhos4::Solver uamg = ToySolver();
		uamg.PreSmoother = fhhos4::Smoother::Default;
		uamg.PostSmoother = fhhos4::Smoother::Default;
		uamg.MixedPrecision = mixed;
		uamg.SetupNonSym(nonsymmetric.A_TT, nonsymmetric.A_TF, nonsymmetric.A_FT, nonsymmetric.A_FF, nonsymmetric.CellInterpOfOne, nonsymmetric.FaceInterpOfOne);
		Eigen::VectorXd x = Eigen::VectorXd::Zero(nonsymmetric.b.size());
		fhhos4::Result result = uamg.Solve(nonsymmetric.b, x);
		EXPECT_TRUE(result.Converged) << label;
		EXPECT_LT(result.RelativeResidual, 1e-10) << label;
		EXPECT_LT(RelativeError(nonsymmetric, x), 1e-8) << label;
		iterations[mixed] = result.Iterations;
	}
	EXPECT_NEAR(iterations[1], iterations[0], 1) << "non-symmetric";

	Eigen::VectorXd solutions[2];
	for (bool mixed : { false, true })
	{
		fhhos4::Solver uamg = ToySolver();
		uamg.PreSmoother = fhhos4::Smoother::DampedBlockJacobi;
		uamg.PostSmoother = fhhos4::Smoother::DampedBlockJacobi;
		uamg.MixedPrecision = mixed;
		uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		solutions[mixed] = Eigen::VectorXd::Zero(system.b.size());
		uamg.Solve(system.b, solutions[mixed]);
	}
	EXPECT_EQ(solutions[1], solutions[0]);
}

// Non-symmetric system (SetupNonSym()): by default GCR, the K-cycle with GCR, LU on the coarsest level
TEST(UAMGLibrary, NonsymmetricSystem)
{
	for (double asymmetry : { 0.3, 0.9 })
	{
		HybridSystem system = NonsymmetricSystem(64, asymmetry);
		ASSERT_GT((system.A - HybridSystem::Matrix(system.A.transpose())).norm(), 0.1 * system.A.norm());

		fhhos4::Solver gcr = ToySolver();
		gcr.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
		EXPECT_GT(gcr.NumberOfLevels(), 2);

		Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
		fhhos4::Result result = gcr.Solve(system.b, x);
		EXPECT_TRUE(result.Converged);
		EXPECT_LT(result.Iterations, 30);
		EXPECT_LT(RelativeError(system, x), 1e-8);
	}
}

// SetupNonSym() on a symmetric system (A_FT = A_TF^T): the coarsening of its symmetric part, the same as
// SetupSym()'s, and Galerkin coarse operators equal to the symmetric ones up to rounding: the same
// iterations with GCR
TEST(UAMGLibrary, NonsymmetricSetupOfASymmetricSystem)
{
	HybridSystem system(64);
	fhhos4::Solver symmetric = ToySolver(), nonsymmetric = ToySolver();
	symmetric.Krylov = fhhos4::Krylov::GCR;
	symmetric.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	nonsymmetric.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	EXPECT_EQ(nonsymmetric.NumberOfLevels(), symmetric.NumberOfLevels());

	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size()), y = x;
	fhhos4::Result r = symmetric.Solve(system.b, x);
	fhhos4::Result s = nonsymmetric.Solve(system.b, y);
	EXPECT_EQ(s.Iterations, r.Iterations);
	EXPECT_LT((y - x).norm() / x.norm(), 1e-9);
}

// fhhos4::Version(), compiled in the library, starts with the version of the header: both come from project() in
// CMakeLists.txt.
TEST(UAMGLibrary, Version)
{
	std::string version = fhhos4::Version();
	EXPECT_EQ(version.rfind(FHHOS4_VERSION, 0), 0u) << version;
	EXPECT_EQ(std::string(FHHOS4_VERSION), std::to_string(FHHOS4_VERSION_MAJOR) + "." +
		std::to_string(FHHOS4_VERSION_MINOR) + "." + std::to_string(FHHOS4_VERSION_PATCH));
}

TEST(UAMGLibrary, Errors)
{
	HybridSystem system(16);
	fhhos4::Solver uamg = ToySolver();
	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
	EXPECT_THROW(uamg.Solve(system.b, x), fhhos4::Error); // before the setup

	// Vectors of the sizes of the cells and faces DoFs
	Eigen::VectorXd b_T = Eigen::VectorXd::Ones(system.A_TT.rows()), x_T(system.A_TT.rows()), b_F = Eigen::VectorXd::Zero(system.b.size());
	Eigen::VectorXd tooShortT = b_T.head(3), tooShortF = b_F.head(3);
	fhhos4::Solver uncondensed = ToySolver();
	uncondensed.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	EXPECT_THROW(uncondensed.Solve(tooShortT, b_F, x_T, x), fhhos4::Error);
	EXPECT_THROW(uncondensed.Solve(b_T, b_F, tooShortT, x), fhhos4::Error);
	EXPECT_THROW(uncondensed.Solve(b_T, tooShortF, x_T, x), fhhos4::Error);
	EXPECT_THROW(uncondensed.Solve(b_T, b_F, x_T, tooShortF), fhhos4::Error);

	// Interpolations of 1 of the wrong size, or with a zero coefficient
	Eigen::VectorXd tooShort = system.FaceInterpOfOne.head(10);
	EXPECT_THROW(uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, tooShort), fhhos4::Error);
	Eigen::VectorXd zero = system.CellInterpOfOne;
	zero[3] = 0;
	EXPECT_THROW(uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, zero, system.FaceInterpOfOne), fhhos4::Error);
	EXPECT_FALSE(uamg.IsSetUp());

	// Blocks of inconsistent sizes
	HybridSystem other(8);
	EXPECT_THROW(uamg.SetupSym(other.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);

	// Wrong degrees: 3 DoFs per cell, or 2 per face, in 2D
	fhhos4::Solver cellDegree1 = ToySolver();
	cellDegree1.CellDegree = 1;
	EXPECT_THROW(cellDegree1.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver faceDegree1 = ToySolver();
	faceDegree1.FaceDegree = 1;
	EXPECT_THROW(faceDegree1.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	// Degree 0 in Q: 1 DoF per cell and per face, as in P
	fhhos4::Solver q = ToySolver();
	q.PolynomialSpace = fhhos4::PolynomialSpace::Q;
	EXPECT_NO_THROW(q.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne));

	// Parameters not set: inferred from the blocks, VectorComponents then required; invalid: Dimension other than 2 or
	// 3, negative degrees, CellDegree outside FaceDegree - 1 to FaceDegree + 1 (also when all are set)
	for (int fhhos4::Solver::* parameter : { &fhhos4::Solver::Dimension, &fhhos4::Solver::FaceDegree, &fhhos4::Solver::CellDegree })
	{
		fhhos4::Solver notSet = ToySolver();
		notSet.*parameter = -1;
		EXPECT_THROW(notSet.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
		notSet.VectorComponents = 1;
		EXPECT_NO_THROW(notSet.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne));
		fhhos4::Solver invalid = ToySolver();
		invalid.*parameter = parameter == &fhhos4::Solver::Dimension ? 4 : -2;
		EXPECT_THROW(invalid.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	}
	fhhos4::Solver cellDegree2 = ToySolver();
	cellDegree2.CellDegree = 2;
	EXPECT_THROW(cellDegree2.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	EXPECT_THROW(cellDegree2.CellBlockSize(), fhhos4::Error);
	fhhos4::Solver wrongCycle = ToySolver();
	wrongCycle.Cycle = static_cast<fhhos4::Cycle>(42); // out of the enum
	EXPECT_THROW(wrongCycle.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver wrongPCoarsening = ToySolver();
	wrongPCoarsening.PCoarsening = static_cast<fhhos4::PCoarsening>(42);
	EXPECT_THROW(wrongPCoarsening.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver wrongProlongation = ToySolver();
	wrongProlongation.Prolongation = static_cast<fhhos4::Prolongation>(42);
	EXPECT_THROW(wrongProlongation.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver wrongPolynomialSpace = ToySolver();
	wrongPolynomialSpace.PolynomialSpace = static_cast<fhhos4::PolynomialSpace>(42);
	EXPECT_THROW(wrongPolynomialSpace.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver negativeSmoothing = ToySolver();
	negativeSmoothing.PostSmoothingIterations = -2;
	EXPECT_THROW(negativeSmoothing.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver wrongKrylov = ToySolver();
	wrongKrylov.Krylov = static_cast<fhhos4::Krylov>(42);
	EXPECT_THROW(wrongKrylov.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver noRestart = ToySolver();
	noRestart.Restart = 0;
	EXPECT_THROW(noRestart.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver wrongReproducibility = ToySolver();
	wrongReproducibility.Reproducibility = static_cast<fhhos4::ReproducibilityMode>(42);
	EXPECT_THROW(wrongReproducibility.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);

	// Non-symmetric matrix: FCG or Cholesky refused, A_FT of the wrong size
	fhhos4::Solver fcg = ToySolver();
	fcg.Krylov = fhhos4::Krylov::FCG;
	EXPECT_THROW(fcg.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver cholesky = ToySolver();
	cholesky.CoarseSolver = fhhos4::CoarseSolver::Cholesky;
	EXPECT_THROW(cholesky.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	fhhos4::Solver chebyshev = ToySolver();
	chebyshev.PreSmoother = fhhos4::Smoother::BlockChebyshevFourthKind;
	chebyshev.PostSmoother = fhhos4::Smoother::Default;
	EXPECT_THROW(chebyshev.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);
	EXPECT_THROW(uamg.SetupNonSym(system.A_TT, system.A_TF, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);

	// A_TT not block diagonal
	HybridSystem::Matrix A_TT = system.A_TT;
	A_TT.coeffRef(1, 0) = -1;
	A_TT.makeCompressed();
	EXPECT_THROW(uamg.SetupSym(A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne), fhhos4::Error);

	// Triangular blocks where the setup reads the other triangle too: A_FF upper triangular for SetupSym() (its lower
	// part read), lower triangular for SetupNonSym() (read in full). The toy A_FF is diagonal: one coupling added.
	for (bool upper : { true, false })
	{
		HybridSystem::Matrix triangular = system.A_FF;
		triangular.coeffRef(upper ? 0 : 1, upper ? 1 : 0) = -0.1;
		triangular.makeCompressed();
		try
		{
			if (upper)
				uamg.SetupSym(system.A_TT, system.A_TF, triangular, system.CellInterpOfOne, system.FaceInterpOfOne);
			else
				uamg.SetupNonSym(system.A_TT, system.A_TF, system.A_FT, triangular, system.CellInterpOfOne, system.FaceInterpOfOne);
			ADD_FAILURE() << "a triangular A_FF accepted (upper: " << upper << ")";
		}
		catch (const fhhos4::Error& e)
		{
			EXPECT_NE(std::string(e.what()).find(upper ? "upper triangular" : "lower triangular"), std::string::npos) << e.what();
		}
	}

	// Vector of the wrong size
	uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd wrongSize = Eigen::VectorXd::Zero(3);
	EXPECT_THROW(uamg.Solve(system.b, wrongSize), fhhos4::Error);
	EXPECT_THROW(uamg.ApplyCondensedMatrix(system.b, wrongSize), fhhos4::Error);
}

// Verbosity 0: nothing printed. The number of threads and the format of cout are restored after each call.
TEST(UAMGLibrary, LeavesTheCallerUnchanged)
{
	HybridSystem system(32);
	fhhos4::Solver uamg = ToySolver();
	uamg.Threads = 1;
#ifdef _OPENMP
	int threadsBefore = omp_get_max_threads();
#endif

	::testing::internal::CaptureStdout();
	uamg.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	Eigen::VectorXd x = Eigen::VectorXd::Zero(system.b.size());
	uamg.Solve(system.b, x);
	std::string output = ::testing::internal::GetCapturedStdout();
	EXPECT_EQ(output, "");

#ifdef _OPENMP
	EXPECT_EQ(omp_get_max_threads(), threadsBefore);
#endif

	// Verbosity 2: the iterations, which change the precision of cout
	fhhos4::Solver verbose = ToySolver();
	verbose.Verbosity = 2;
	std::streamsize precision = std::cout.precision(7);
	std::ios_base::fmtflags flags = std::cout.flags();
	::testing::internal::CaptureStdout();
	verbose.SetupSym(system.A_TT, system.A_TF, system.A_FF, system.CellInterpOfOne, system.FaceInterpOfOne);
	x.setZero();
	verbose.Solve(system.b, x);
	output = ::testing::internal::GetCapturedStdout();
	EXPECT_NE(output.find("Iteration"), std::string::npos);
	EXPECT_EQ(std::cout.precision(), 7);
	EXPECT_EQ(std::cout.flags(), flags);
#ifdef _OPENMP
	EXPECT_EQ(omp_get_max_threads(), threadsBefore); // Threads = 0: at most one per physical core during the calls only
#endif
	std::cout.precision(precision);
}

// More near null space functions than the constants of the components (the rigid body modes of elasticity): the
// last p-level and the h-levels of the multigrid hold these functions. On the toy system ⊗ dense blocks, 2 components
// at degree 1 (6 DoFs per cell, 4 per face), with a third function of degree <= 1: the solution of the system, as with
// the constants alone, by the library's Krylov method and as the preconditioner of an external one (Krylov::None).
// Refused: a function with a coefficient of degree 2, two columns that are not the constants.
TEST(UAMGLibrary, NearNullSpaceBeyondTheConstants)
{
	HybridSystem system(32);
	Blocks blocks = DenseBlocks(system, 6, 4);
	Eigen::Index nCellDoFs = blocks.A_TT.rows();
	Eigen::Index nFaceDoFs = blocks.A_FF.rows();
	auto solver = []()
	{
		fhhos4::Solver uamg = ToySolver();
		uamg.FaceDegree = 1;
		uamg.CellDegree = 1;
		uamg.VectorComponents = 2;
		return uamg;
	};
	auto withThirdFunction = [](const Eigen::MatrixXd& constants)
	{
		std::srand(7);
		Eigen::MatrixXd functions(constants.rows(), 3);
		functions << constants, Eigen::VectorXd::Random(constants.rows());
		return functions;
	};
	Eigen::MatrixXd cellConstants = Constants(system.CellInterpOfOne, nCellDoFs, 2);
	Eigen::MatrixXd faceConstants = Constants(system.FaceInterpOfOne, nFaceDoFs, 2);
	Eigen::MatrixXd cellFunctions = withThirdFunction(cellConstants);
	Eigen::MatrixXd faceFunctions = withThirdFunction(faceConstants);
	Eigen::VectorXd b_T = Eigen::VectorXd::Random(nCellDoFs);
	Eigen::VectorXd b_F = Eigen::VectorXd::Random(nFaceDoFs);

	fhhos4::Solver reference = solver();
	reference.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, cellConstants, faceConstants);
	Eigen::VectorXd referenceX_T(nCellDoFs);
	Eigen::VectorXd referenceX_F = Eigen::VectorXd::Zero(nFaceDoFs);
	EXPECT_TRUE(reference.Solve(b_T, b_F, referenceX_T, referenceX_F).Converged);

	fhhos4::Solver uamg = solver();
	uamg.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, cellFunctions, faceFunctions);
	Eigen::VectorXd x_T(nCellDoFs);
	Eigen::VectorXd x_F = Eigen::VectorXd::Zero(nFaceDoFs);
	fhhos4::Result result = uamg.Solve(b_T, b_F, x_T, x_F);
	EXPECT_TRUE(result.Converged);
	EXPECT_LT((x_F - referenceX_F).norm(), 1e-7 * referenceX_F.norm());
	EXPECT_LT((x_T - referenceX_T).norm(), 1e-7 * referenceX_T.norm());
	// The condensed matrix is that of the system as given
	Eigen::VectorXd Ax(nFaceDoFs), referenceAx(nFaceDoFs);
	uamg.ApplyCondensedMatrix(x_F, Ax);
	reference.ApplyCondensedMatrix(x_F, referenceAx);
	EXPECT_EQ(Ax, referenceAx);

	fhhos4::Solver cellDegree2 = solver();
	cellDegree2.CellDegree = 2;
	Blocks blocks2 = DenseBlocks(system, 12, 4);
	Eigen::MatrixXd cellFunctions2 = Eigen::MatrixXd::Zero(blocks2.A_TT.rows(), 3);
	for (Eigen::Index T = 0; T < blocks2.A_TT.rows() / 12; T++)
		cellFunctions2.block(T * 12, 0, 6, 3) = cellFunctions.block(T * 6, 0, 6, 3);
	EXPECT_NO_THROW(cellDegree2.SetupSym(blocks2.A_TT, blocks2.A_TF, blocks2.A_FF, cellFunctions2, faceFunctions));
	cellFunctions2(6, 2) = 1;
	EXPECT_THROW(cellDegree2.SetupSym(blocks2.A_TT, blocks2.A_TF, blocks2.A_FF, cellFunctions2, faceFunctions), fhhos4::Error);

	// The preconditioner of a Krylov method of the calling code (Krylov::None, one cycle): the same solution
	fhhos4::Solver preconditioner = solver();
	preconditioner.Krylov = fhhos4::Krylov::None;
	preconditioner.MaxIterations = 1;
	preconditioner.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, cellFunctions, faceFunctions);
	Eigen::VectorXd b(nFaceDoFs);
	preconditioner.CondenseRHS(b_T, b_F, b);
	int iterations;
	Eigen::VectorXd y_F = ExternalFlexibleConjugateGradient(preconditioner, b, 200, iterations);
	EXPECT_LE(iterations, result.Iterations + 2); // those of the library's own Krylov method (another tolerance)
	EXPECT_LT((y_F - referenceX_F).norm(), 1e-7 * referenceX_F.norm());
	// Two columns that are not the constants of the components
	EXPECT_THROW(solver().SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, cellFunctions.rightCols(2), faceFunctions.rightCols(2)), fhhos4::Error);
}

// The interpolation of 1 computed by the calling code: its coefficients that are zero in exact arithmetic are rounding
// errors, of order eps |x| / h relative to the first on an element of size h at coordinates of size |x| (a few 1e-9 on a
// sliver face of a Voronoi mesh of the unit cube). On the toy system ⊗ dense blocks (3 DoFs per cell and face), the
// other coefficients of every block at 1e-9 and 5e-7 times its first: the iterations and the solution of the exact
// interpolation, bit for bit (the multigrid takes the first coefficients); at 2e-6, refused (the tolerance is 1e-6).
TEST(UAMGLibrary, NearNullSpaceRoundingErrors)
{
	HybridSystem system(32);
	Blocks blocks = DenseBlocks(system, 3, 3);
	Eigen::MatrixXd cells = Constants(system.CellInterpOfOne, blocks.A_TT.rows());
	Eigen::MatrixXd faces = Constants(system.FaceInterpOfOne, blocks.A_TF.cols());
	auto rounded = [](Eigen::MatrixXd N, double relative) // the other coefficients of each block at +-relative times the first
	{
		for (Eigen::Index b = 0; b < N.rows(); b += 3)
		{
			N(b + 1, 0) = relative * N(b, 0);
			N(b + 2, 0) = -relative * N(b, 0);
		}
		return N;
	};
	auto solve = [&](const Eigen::MatrixXd& cellNearNullSpace, const Eigen::MatrixXd& faceNearNullSpace, Eigen::VectorXd& x_F)
	{
		fhhos4::Solver uamg = ToySolver();
		uamg.FaceDegree = 2;
		uamg.CellDegree = 1;
		uamg.SetupSym(blocks.A_TT, blocks.A_TF, blocks.A_FF, cellNearNullSpace, faceNearNullSpace);
		Eigen::VectorXd b_T = Eigen::VectorXd::Ones(blocks.A_TT.rows());
		Eigen::VectorXd b_F = Eigen::VectorXd::Zero(blocks.A_FF.rows());
		Eigen::VectorXd x_T(blocks.A_TT.rows());
		x_F = Eigen::VectorXd::Zero(blocks.A_FF.rows());
		fhhos4::Result result = uamg.Solve(b_T, b_F, x_T, x_F);
		EXPECT_TRUE(result.Converged);
		return result.Iterations;
	};
	Eigen::VectorXd exact, x_F;
	int iterations = solve(cells, faces, exact);
	for (double relative : { 1e-9, 5e-7 })
	{
		EXPECT_EQ(solve(rounded(cells, relative), rounded(faces, relative), x_F), iterations) << relative;
		EXPECT_TRUE(x_F == exact) << relative;
	}
	EXPECT_EQ(ErrorMessage([&] { solve(rounded(cells, 2e-6), faces, x_F); }), "fhhos4::Solver: the given cellNearNullSpace seems not to be the interpolation of 1 on bases whose first function is constant: the first coefficient of each cell must be non-zero, the others at most 1e-06 times that coefficient.");
}

// SingularMatrix with more near null space functions than the components (pure traction elasticity: the kernel is the
// rigid body modes). The pure Neumann toy system ⊗ dense blocks (DenseBlocks(): 2 components at degree 1, 6 DoFs per
// cell and 4 per face) has the kernel of the vectors v on every face (C_TT^{-1} C_TF v on every cell), v in R^4; a term
// w w^T on each face block of A_FF (w orthogonal to 3 of them) cuts it to 3 functions, not orthogonal: the 2
// constants and a random one. Converged, the solution of the system up to the kernel (also with a right-hand side
// incompatible along a function), in about the iterations of the same system with Dirichlet faces, with both
// prolongations; the coarsest level in the given bases (the finest: one direct solve, pinned on these vectors).
// Refused: functions not in the kernel (the system with Dirichlet faces).
TEST(UAMGLibrary, SingularNearNullSpace)
{
	HybridSystem neumann(32, Eigen::VectorXd(), Eigen::VectorXd(), 0, true), dirichlet(32);
	std::srand(11);
	Eigen::MatrixXd V(4, 3);
	V << Eigen::MatrixXd::Identity(4, 2), Eigen::VectorXd::Random(4);
	Eigen::VectorXd w = Eigen::HouseholderQR<Eigen::MatrixXd>(V).householderQ() * Eigen::VectorXd::Unit(4, 3); // orthogonal to V
	auto withFaceTerm = [&w](const HybridSystem& scalar)
	{
		Blocks blocks = DenseBlocks(scalar, 6, 4);
		blocks.A_FF = HybridSystem::Matrix(blocks.A_FF + Kron(scalar.A_FF, w * w.transpose()));
		return blocks;
	};
	Blocks singular = withFaceTerm(neumann), regular = withFaceTerm(dirichlet);
	Eigen::Index nCellDoFs = singular.A_TT.rows(), nFaceDoFs = singular.A_FF.rows();
	// The cells of the kernel: -A_TT^{-1} A_TF on the faces, the same on all the cells (bases not scaled)
	Eigen::MatrixXd faceFunctions = V.replicate(nFaceDoFs / 4, 1);
	Eigen::MatrixXd cellFunctions = (-Eigen::SimplicialLDLT<ColMajorMatrix>(ColMajorMatrix(singular.A_TT)).solve(Eigen::MatrixXd(singular.A_TF * faceFunctions))).topRows(6).replicate(nCellDoFs / 6, 1);
	Eigen::MatrixXd Z(nCellDoFs + nFaceDoFs, 3);
	Z << cellFunctions, faceFunctions;
	ASSERT_LT((singular.A_TT * cellFunctions + singular.A_TF * faceFunctions).norm() + (singular.A_FT * cellFunctions + singular.A_FF * faceFunctions).norm(), 1e-10 * Z.norm());
	Eigen::MatrixXd Q = Eigen::HouseholderQR<Eigen::MatrixXd>(Z).householderQ() * Eigen::MatrixXd::Identity(Z.rows(), 3);
	auto withoutKernel = [&Q](const Eigen::VectorXd& v) { return Eigen::VectorXd(v - Q * (Q.transpose() * v)); };

	Eigen::VectorXd exact = withoutKernel(Eigen::VectorXd::Random(nCellDoFs + nFaceDoFs));
	Eigen::VectorXd b_T = singular.A_TT * exact.head(nCellDoFs) + singular.A_TF * exact.tail(nFaceDoFs);
	Eigen::VectorXd b_F = singular.A_FT * exact.head(nCellDoFs) + singular.A_FF * exact.tail(nFaceDoFs);
	auto solver = [](fhhos4::Prolongation prolongation)
	{
		fhhos4::Solver uamg = ToySolver();
		uamg.FaceDegree = 1;
		uamg.CellDegree = 1;
		uamg.VectorComponents = 2;
		uamg.Prolongation = prolongation;
		return uamg;
	};
	auto solveSingular = [&](fhhos4::Solver& uamg, double incompatibility, const std::string& label)
	{
		uamg.SingularMatrix = true;
		uamg.SetupSym(singular.A_TT, singular.A_TF, singular.A_FF, cellFunctions, faceFunctions);
		Eigen::VectorXd rhs_F = b_F + incompatibility * b_F.norm() / faceFunctions.col(2).norm() * faceFunctions.col(2);
		Eigen::VectorXd x_T(nCellDoFs), x_F = Eigen::VectorXd::Zero(nFaceDoFs);
		fhhos4::Result result = uamg.Solve(b_T, rhs_F, x_T, x_F);
		EXPECT_TRUE(result.Converged) << label;
		Eigen::VectorXd x(nCellDoFs + nFaceDoFs);
		x << x_T, x_F;
		EXPECT_LT(withoutKernel(x - exact).norm() / exact.norm(), 1e-8) << label;
		return result.Iterations;
	};
	for (fhhos4::Prolongation prolongation : { fhhos4::Prolongation::HarmonicExtension, fhhos4::Prolongation::Reconstruction })
	{
		std::string label = prolongation == fhhos4::Prolongation::Reconstruction ? "Reconstruction" : "HarmonicExtension";
		fhhos4::Solver reference = solver(prolongation);
		reference.SetupSym(regular.A_TT, regular.A_TF, regular.A_FF, cellFunctions, V.replicate(regular.A_FF.rows() / 4, 1));
		Eigen::VectorXd y_T(nCellDoFs), y_F = Eigen::VectorXd::Zero(regular.A_FF.rows());
		fhhos4::Result regularResult = reference.Solve(Eigen::VectorXd::Random(nCellDoFs), Eigen::VectorXd::Random(regular.A_FF.rows()), y_T, y_F);
		EXPECT_TRUE(regularResult.Converged) << label;
		for (double incompatibility : { 0.0, 1e-3 })
		{
			fhhos4::Solver uamg = solver(prolongation);
			int iterations = solveSingular(uamg, incompatibility, label + ", incompatibility " + std::to_string(incompatibility));
			EXPECT_LE(iterations, regularResult.Iterations + 3) << label;
		}
	}

	// The coarsest level in the given bases, here the finest: one direct solve, the pinned DoFs chosen on the functions
	fhhos4::Solver direct = solver(fhhos4::Prolongation::HarmonicExtension);
	direct.CoarseMatrixMaxRows = (int)nFaceDoFs;
	EXPECT_LE(solveSingular(direct, 1e-3, "one level"), 2);
	EXPECT_EQ(direct.NumberOfLevels(), 1);

	// Functions not in the kernel: the system with Dirichlet faces
	fhhos4::Solver notSingular = solver(fhhos4::Prolongation::HarmonicExtension);
	notSingular.SingularMatrix = true;
	try
	{
		notSingular.SetupSym(regular.A_TT, regular.A_TF, regular.A_FF, cellFunctions, V.replicate(regular.A_FF.rows() / 4, 1));
		ADD_FAILURE() << "SingularMatrix accepted on a regular matrix";
	}
	catch (const fhhos4::Error& e)
	{
		EXPECT_NE(std::string(e.what()).find("near null space functions are not in the kernel"), std::string::npos) << e.what();
	}
}

// PermuteInDownwindOrder: the levels permuted in their downwind order (convection-dominated: asymmetry 0.9) instead of
// sweeping in it, the finest and the h-levels in CSR (FaceDegree 0: their prolongations permuted on both sides), and
// the finest in block CSR over a p-level in CSR over h-levels (FaceDegree 1: the transfers to the p-level by positions),
// with the sequential and the hybrid smoothers: the same iterations and solution, to rounding
TEST(UAMGLibrary, PermuteInDownwindOrder)
{
	HybridSystem system = NonsymmetricSystem(64, 0.9);
	Blocks degree0{ system.A_TT, system.A_TF, system.A_FT, system.A_FF };
	Eigen::MatrixXd one = Eigen::MatrixXd::Identity(1, 1), firstFaceFunction(1, 2), faceFunctions(2, 2);
	firstFaceFunction << 1, 0;
	faceFunctions << 1, 0, 0, 2;
	for (int faceDegree : { 0, 1 })
	for (bool hybrid : { false, true })
	{
		Blocks blocks = faceDegree == 0 ? degree0 : Kron(degree0, one, firstFaceFunction, faceFunctions);
		Eigen::VectorXd b_T = Eigen::VectorXd::Random(blocks.A_TT.rows()), b_F = Eigen::VectorXd::Random(blocks.A_FF.rows());
		std::string label = "faces of degree " + std::to_string(faceDegree) + (hybrid ? ", hybrid" : ", sequential");
		int iterations[2];
		Eigen::VectorXd solutions[2];
		for (bool permute : { false, true })
		{
			fhhos4::Solver uamg = ToySolver();
			uamg.FaceDegree = faceDegree;
			if (hybrid)
			{
				uamg.PreSmoother = fhhos4::Smoother::HybridBlockGaussSeidel;
				uamg.PostSmoother = fhhos4::Smoother::HybridBackwardBlockGaussSeidel;
				uamg.Threads = 4;
			}
			uamg.PermuteInDownwindOrder = permute;
			uamg.Verbosity = 3; // prints the downwind order
			::testing::internal::CaptureStdout();
			uamg.SetupNonSym(blocks.A_TT, blocks.A_TF, blocks.A_FT, blocks.A_FF, Constants(system.CellInterpOfOne, blocks.A_TT.rows()), Constants(system.FaceInterpOfOne, blocks.A_FF.rows()));
			Eigen::VectorXd x_T(blocks.A_TT.rows()), x_F = Eigen::VectorXd::Zero(blocks.A_FF.rows());
			fhhos4::Result result = uamg.Solve(b_T, b_F, x_T, x_F);
			std::string output = ::testing::internal::GetCapturedStdout();
			int nPermuted = 0;
			for (size_t p = output.find("permuted in this order"); p != std::string::npos; p = output.find("permuted in this order", p + 1))
				nPermuted++;
			if (permute)
				EXPECT_GE(nPermuted, 2) << label; // the finest and a coarse level at least
			else
				EXPECT_EQ(nPermuted, 0) << label;
			EXPECT_TRUE(result.Converged) << label;
			iterations[permute] = result.Iterations;
			solutions[permute] = x_F;
		}
		EXPECT_EQ(iterations[true], iterations[false]) << label;
		EXPECT_LT((solutions[true] - solutions[false]).norm() / solutions[false].norm(), 1e-8) << label;
	}
}
