#pragma once
#include <set>
#include "Utils/Types.h"
using namespace std;

struct ProblemArguments
{
	EquationType Equation = EquationType::Diffusion;
	int Dimension = -1;
	string GeoCode = "square";
	string TestCaseCode = "";
	string SourceCode = "";
	double HeterogeneityRatio = 1;
	double AnisotropyRatio = 1;
	double AnisotropyAngle = 0; // in radians
	bool ComputeNormalDerivative = false;
	string BCCode = "";
	string Scheme = "g";
};

struct DiscretizationArguments
{
	BigNumber N = 16;
	BigNumber Ny = 0;
	BigNumber Nz = 0;
	string Mesher = "default";
	string MeshCode = "default";
	double Stretch = 0.5;
	string PolyMeshInitialMesh = "cart";
	FaceCoarseningStrategy PolyMeshFaceCoarseningStgy = FaceCoarseningStrategy::InterfaceCollapsing;
	FaceCollapsing PolyMeshBoundaryFaceCollapsing = FaceCollapsing::OnlyCollinear;
	int PolyMeshNAggregPasses = 1;

	string Method = "hho";
	string Stabilization = "hho";
	string BiharStabilization = "hdg";
	string ElemBasisCode = "";
	string FaceBasisCode = "";
	int OrthogonalizeElemBasesCode = -1;
	int OrthogonalizeFaceBasesCode = -1;
	int PolyDegree = 2;
	int RelativeCellPolyDegree = 0;
	bool UsePolynomialSpaceQ = false;
	int PenalizationCoefficient = -1;
	bool StaticCondensation = true;
};

struct MultigridArguments
{
	int Levels = 0;
	int ProlongationCode = 0;
	GMG_H_Prolongation GMG_H_Prolong = GMG_H_Prolongation::Default;
	GMG_P_Prolongation GMG_P_Prolong = GMG_P_Prolongation::Injection;
	GMG_P_Restriction GMG_P_Restrict = GMG_P_Restriction::RemoveHigherOrders;
	int FaceProlongationCode = 0;
	int CoarseningProlongationCode = 0;
	PolygonalTriangulation SubtriangulationMethodForApproxL2Proj = PolygonalTriangulation::OneVertex;
	int NSubtriangulationsForApproxL2Proj = 1;
	UAMGFaceProlongation UAMGFaceProlong = UAMGFaceProlongation::BoundaryAggregatesInteriorAverage;
	UAMGProlongation UAMGCoarseningProlong = UAMGProlongation::FaceProlongation;
	UAMGProlongation UAMGMultigridProlong = UAMGProlongation::ReconstructTraceOrInject;
	int NumberOfMeshes = 0;
	int MatrixMaxSizeForCoarsestLevel = 1000;
	int CoarseLevelMinRowsPerProcess = 50; // -coarse-level-min-rows-per-proc: on several processes (Multigrid::CoarseLevelMinRowsPerProcess)
	bool RedistributeCoarseLevels = false; // -redistribute-coarse-levels: on several processes, the coarse levels on the process 0 (Multigrid::RedistributeCoarseLevels)
	bool RedistributeCoarseLevelsOnFirstNode = false; // -redistribute-coarse-levels-on-first-node: with it, first onto the processes of the node of the process 0 (Multigrid::RedistributeCoarseLevelsOnFirstNode)
	int RedistributionGroupSize = 0; // internal, the tests' (Multigrid::RedistributionGroupSize)
	CycleType Cycle = CycleType::V;
	int WLoops = 1;
	KrylovMethod KCycleKrylov = KrylovMethod::FCG; // GCR under -s gcr (ApplyProgramArgumentDefaults)
	double KCycleMinimumOperatorReduction = 0; // -kcycle-min-reduction (Multigrid::KCycleMinimumOperatorReduction); 0: the papers
	bool UAMGNonsymmetric = false; // -uamg-nonsym: U-AMG for a non-symmetric matrix (A_FT given), on the symmetric matrix
	bool UAMGMixedPrecision = false; // -uamg-mixed: the levels of U-AMG in single precision (Multigrid::MixedPrecision)
	bool UAMGBlockCSRStorage = false; // -uamg-bcsr: U-AMG's operators in block CSR in double (UncondensedAMG::BlockCSRStorage)
	bool UAMGPermuteInDownwindOrder = false; // the library only (UncondensedAMG::PermuteInDownwindOrder: the program has no matrix with a downwind order)
	bool UAMGCollapseBoundaryFaces = false; // -uamg-bfc: U-AMG's coarse faces of the boundary (UncondensedAMG::CollapseBoundaryFaces)
	bool UseHigherOrderReconstruction = true;
	bool UseHeterogeneousWeighting = true;
	bool UseGalerkinOperator = false;
	// Default (no -smoothers): set by ApplyProgramArgumentDefaults() (block Chebyshev for U-AMG on a symmetric matrix,
	// block Gauss-Seidel otherwise); the post-smoother: the adjoint of the pre-smoother
	SmootherType PreSmoother = SmootherType::Default;
	SmootherType PostSmoother = SmootherType::Default;
	int PreSmoothingIterations = 1;
	int PostSmoothingIterations = 1;
	double L1Theta = 0.5; // -gs-l1: the theta of the l1 Gauss-Seidel smoothers (Multigrid::L1Theta)
	int CoarseLevelChangeSmoothingCoeff = 0;
	SmoothingChangeOperator CoarseLevelChangeSmoothingOperator = SmoothingChangeOperator::Add;
	HP_CoarsStgy HP_CS = HP_CoarsStgy::H_only;
	H_CoarsStgy H_CS = H_CoarsStgy::None;
	P_CoarsStgy P_CS = P_CoarsStgy::Minus2;
	FaceCoarseningStrategy FaceCoarseningStgy = FaceCoarseningStrategy::InterfaceCollapsing;
	double CoarseningFactor = 0;
	BigNumber CoarseN = 2;
	string CoarseSolverCode = "ch";
	FaceCollapsing BoundaryFaceCollapsing = FaceCollapsing::OnlyCollinear;
	double FaceCollapsingCoplanarityTolerance = 1e-12;
	ReEntrantCornerMgmt ReEntrantCornerManagement = ReEntrantCornerMgmt::Disabled;
	bool ManageAnisotropy = true; // used only in UAMG
};

struct SolverArguments
{
	string SolverCode = "default";
	string PreconditionerCode = "default";
	string InitialGuessCode = "0";
	StoppingCriteria StoppingCrit = StoppingCriteria::NormalizedResidual;
	double Tolerance = 1e-8;
	double Tolerance2 = 1e-8;
	double StagnationConvRate = 0.90;
	int MaxIterations = 200;
	bool PrintIterationResults = true;
	double RelaxationParameter = 1;
	int BlockSize = -1;
	int Restart = 0;
	ReproducibilityMode Reproducibility = ReproducibilityMode::None; // -reproducibility
	int CoarseSolverMaxRowsPerProcess = 20000; // -coarse-solver-max-rows-per-proc: MUMPS on several processes (MUMPSSolver::MaxRowsPerProcess)
	bool UAMGLibraryDefaults = false; // -uamg-library-defaults: -s libuamg keeps the library's defaults (LibraryUAMG.cpp)

	string BiHarmonicSolverCode = "fcg";
	string BiHarmonicPreconditionerCode = "s";
	string BiHarmonicPrecSolverCode = "bicgstab";
	double BiHarmonicPrecSolverTol = 0;
	double BiHarmonicPrecSolverMaxIter = 1000;
	bool ComputeIterL2Error = false;
	MultigridArguments MG;
	bool BiHarReconstructBoundary = false;
	int NeighbourhoodDepth = 1;
	int PatchSize = 3;

	// U-AMG, compiled in the program (uamg) or called through the library fhhos4 (libuamg), as the solver or the
	// preconditioner
	bool UsesUncondensedAMG() const
	{
		return SolverCode == "uamg" || PreconditionerCode == "uamg" || SolverCode == "libuamg" || PreconditionerCode == "libuamg";
	}

	// U-AMG called through the library fhhos4 (-s libuamg, fcglibuamg, gcrlibuamg)
	bool UsesLibraryUAMG() const
	{
		return SolverCode.find("libuamg") != string::npos || PreconditionerCode == "libuamg";
	}
};

struct ExportArguments
{
	bool LinearSystem = false;
	bool AssemblyTermMatrices = false;
	bool MeshToMatlab = false;
	bool MultigridComponents = false;
	bool MultigridIterationVectors = false;
	bool SolutionVectors = false;
	bool SolutionToGMSH = false;
	bool ExactSolutionToGMSH = false;
	bool ErrorToGMSH = false;
	bool AbsErrorToGMSH = false;
	bool SourceToGMSH = false;
	bool Iterations = false;
	bool IterationResiduals = false;
	bool IterationL2Errors = false;
	string ValueSeparator = ","; // ",\n";
	double VisuTolerance = 1e-3;
	int VisuMaxRefinements = 6;
};

struct ActionsArguments
{
	bool SolveLinearSystem = true;
	bool ComputeErrors = true;
	bool UseCache = true;
	bool LogAssembly = true;
	bool AssembleRightHandSide = true;
	bool InitReferenceShapes = true;
	bool UnitTests = false;
	bool GMSHLogEnabled = false;
	bool PrintDebug = false;
	int Option1 = 0;
	int Option2 = 0;
	double DoubleParam1 = 0.0;
	ExportArguments Export;
};

struct ProgramArguments
{
	string ActionCodes = "sr";
	ActionsArguments Actions;
	ProblemArguments Problem;
	DiscretizationArguments Discretization;
	SolverArguments Solver;
	string OutputDirectory = "./out";
	string CacheDirectory; // -cache-dir (empty: FileSystem::CacheDirectory())
	set<string> GivenOptions; // the long options given on the command line, without the dash (main())
};