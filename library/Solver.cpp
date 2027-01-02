// The shared library fhhos4: the algebraic multigrid of fhhos4 for hybrid discretizations (U-AMG), for the codes
// that discretize the problem themselves (include/fhhos4.h). Compiled with fhhos4's flags and -fvisibility=hidden: only
// the classes of the public header are exported. The multigrid is built as in the program (SolverFactory,
// ApplyProgramArgumentDefaults), from the same code (AlgebraicSolverFactory, ApplyUncondensedAMGDefaults).
#include <array>
#include <chrono>
#include <iomanip>
#include <limits>
#include <sstream>
#include <tuple>
#include <type_traits>
#include "fhhos4.h"
#include "ProgramArgumentsDefaults.h"
#include "Solver/AlgebraicSolverFactory.h"
#include "Solver/DiscretizationInference.h"
#include "Solver/LibraryParameters.h"
#include "Solver/DistributedStaticCondensation.h"
#include "Solver/StaticCondensation.h"
#include "Utils/BorrowedSparseMatrix.h"
#include "Utils/PhaseTimes.h"
#include "Utils/SparseMatrixOps.h"

namespace fhhos4
{
	static_assert(is_same_v<fhhos4::SparseMatrix, ::SparseMatrix> && is_same_v<SparseIndex, SparseMatrixIndex>, "FHHOS4_SPARSE_INDEX (fhhos4_version.h) must be fhhos4's SparseMatrixIndex");

	using detail::BasicCSRView;
	using detail::CSRView;
	using detail::CSRMatrix;

	namespace
	{
		// Discards the messages (no stream buffer)
		ostream& NullStream()
		{
			static ostream stream(nullptr);
			return stream;
		}

		// During a call of the library: fhhos4's messages (Utils::Log()) from the verbosity messagesFrom (on several
		// processes, those of the process of rank 0), the number of threads (Solver::Threads and Verbosity; the helpers: 0 and 0), and
		// the processes of the solver (Communicator::Current(): one by default). Restores them at the end, with the format
		// of cout, which printing the iterations changes.
		class CallScope
		{
		private:
			ostream* _savedLog;
			ios_base::fmtflags _savedCoutFlags;
			streamsize _savedCoutPrecision;
			int _savedThreads = 0;
			CurrentCommunicator _comm;
		public:
			// sharingProcesses: the processes of comm that run on the same CPUs as this one (Parallelism::SharingProcesses()),
			// among which the automatic number of threads divides the cores
			CallScope(const Solver& solver, const Communicator& comm, int sharingProcesses, int messagesFrom = 3)
				: CallScope(solver.Threads, solver.Verbosity, comm, sharingProcesses, messagesFrom)
			{}

			CallScope(int threads, int verbosity, const Communicator& comm = Communicator(), int sharingProcesses = 1, int messagesFrom = 3)
				: _comm(comm)
			{
				_savedLog = Utils::LogStream;
				Utils::LogStream = verbosity >= messagesFrom && comm.IsRoot() ? &cout : &NullStream();
				_savedCoutFlags = cout.flags();
				_savedCoutPrecision = cout.precision();
#ifdef _OPENMP
				if (threads <= 0)
					threads = Parallelism::WithoutHyperThreads(omp_get_max_threads(), sharingProcesses);
				if (threads != omp_get_max_threads())
				{
					_savedThreads = omp_get_max_threads();
					omp_set_num_threads(threads);
				}
#endif
			}

			~CallScope()
			{
				Utils::LogStream = _savedLog;
				cout.flags(_savedCoutFlags);
				cout.precision(_savedCoutPrecision);
#ifdef _OPENMP
				if (_savedThreads > 0)
					omp_set_num_threads(_savedThreads);
#endif
			}
		};

		double Seconds(chrono::steady_clock::time_point start)
		{
			return chrono::duration<double>(chrono::steady_clock::now() - start).count();
		}

		// Verbosity 3: the time of each phase (times.Seconds[level][phase], summed over the levels) and its share of total,
		// those under 2% in "Others" with the time outside the phases; then the share of each level, and its visits if counted
		// (the solve). The columns as wide as their largest value (a setup of minutes).
		template <int NPhases>
		void PrintTimes(const vector<string>& names, const PhaseTimes<NPhases>& times, double total, int levels, bool distributed)
		{
			const vector<array<double, NPhases>>& seconds = times.Seconds;
			array<double, NPhases> phaseSeconds{};
			vector<double> levelSeconds(max(levels, (int)seconds.size()));
			for (size_t l = 0; l < seconds.size(); l++)
			{
				for (size_t phase = 0; phase < NPhases; phase++)
				{
					phaseSeconds[phase] += seconds[l][phase];
					levelSeconds[l] += seconds[l][phase];
				}
			}
			vector<pair<string, double>> rows;
			double others = total;
			for (size_t phase = 0; phase < NPhases; phase++)
			{
				if (phaseSeconds[phase] >= 0.02 * total)
				{
					rows.emplace_back(names[phase], phaseSeconds[phase]);
					others -= phaseSeconds[phase];
				}
			}
			rows.emplace_back("Others", others);

			auto inSeconds = [](double t) { ostringstream os; os << fixed << setprecision(3) << t; return os.str(); };
			string byLevel = "By level";
			size_t nameWidth = byLevel.size();
			for (const auto& [name, t] : rows)
				nameWidth = max(nameWidth, name.size());
			size_t secondsWidth = inSeconds(total).size();
			if (distributed)
				cout << "\tTimes of the process of rank 0:" << endl;
			for (const auto& [name, t] : rows)
				cout << "\t" << left << setw(nameWidth) << name << right << "  " << setw(secondsWidth) << inSeconds(t) << " s  " << fixed << setprecision(1) << setw(5) << 100 * t / total << " %" << endl;
			cout << endl << "\t" << left << setw(nameWidth) << byLevel << right;
			for (size_t l = 0; l < levelSeconds.size(); l++)
				cout << (l == 0 ? "  " : "   ") << l << ": " << fixed << setprecision(1) << 100 * levelSeconds[l] / total << " %";
			cout << endl;
			if (!times.Visits.empty())
			{
				cout << "\t" << left << setw(nameWidth) << "Visits" << right;
				for (size_t l = 0; l < times.Visits.size(); l++)
					cout << (l == 0 ? "  " : "   ") << l << ": " << times.Visits[l];
				cout << endl;
			}
		}

		// The CSR format of a view: RowPointers[0] = 0 and non-decreasing, the columns in [0, Cols) and strictly increasing
		// in each row (no duplicates), the sizes and the number of non-zeros within the index type of the library. One
		// parallel pass on the indices.
		template <typename RowPointer, typename Column>
		void CheckCSR(const BasicCSRView<RowPointer, Column>& M, const string& name)
		{
			string matrix = "fhhos4: the matrix " + name + " (" + to_string(M.Rows) + " x " + to_string(M.Cols) + ")";
			if (M.Rows < 0 || M.Cols < 0)
				Utils::FatalError(matrix + " has a negative size.");
			if (!M.RowPointers)
			{
				if (M.Rows > 0)
					Utils::FatalError(matrix + " has no RowPointers.");
				return;
			}
			std::int64_t nnz = M.RowPointers[M.Rows];
			if (M.RowPointers[0] != 0 || nnz < 0)
				Utils::FatalError(matrix + " is not in the CSR format: RowPointers[0] = " + to_string(M.RowPointers[0]) + " (0 expected), RowPointers[Rows] = " + to_string(nnz) + ".");
			if (nnz > 0 && (!M.ColumnIndices || !M.Values))
				Utils::FatalError(matrix + " has non-zeros, but no ColumnIndices or Values.");
			constexpr std::int64_t maxIndex = numeric_limits<SparseMatrixIndex>::max();
			if (M.Rows > maxIndex || M.Cols > maxIndex || nnz > maxIndex)
				Utils::FatalError(matrix + " has too many rows, columns or non-zeros (" + to_string(nnz) + ") for the index type of the library (compile fhhos4 with -DENABLE_64BIT_INDEX=ON).");
			std::int64_t firstInvalidRow = M.Rows;
			#pragma omp parallel for reduction(min:firstInvalidRow) schedule(static)
			for (std::int64_t i = 0; i < M.Rows; ++i)
			{
				std::int64_t begin = M.RowPointers[i], end = M.RowPointers[i + 1];
				bool valid = begin <= end && end <= nnz;
				for (std::int64_t p = begin; valid && p < end; ++p)
				{
					std::int64_t col = M.ColumnIndices[p];
					valid = col >= 0 && col < M.Cols && (p == begin || col > (std::int64_t)M.ColumnIndices[p - 1]);
				}
				if (!valid)
					firstInvalidRow = min(firstInvalidRow, i);
			}
			if (firstInvalidRow < M.Rows)
				Utils::FatalError(matrix + " is not in the CSR format: in its row " + to_string(firstInvalidRow) + ", the columns are not strictly increasing (duplicates or unsorted: e.g. SciPy's sum_duplicates() sorts them and sums the duplicates), or outside [0, " + to_string(M.Cols) + "), or RowPointers decrease.");
		}

		// A_TT block diagonal: no non-zero value outside the diagonal blocks of blockSize rows (the cells). One parallel pass.
		// cellDoFs: the size of the blocks, for the message.
		void CheckBlockDiagonal(const SparseMatrix& A_TT, int blockSize, const string& cellDoFs)
		{
			BigNumber firstInvalidRow = A_TT.rows();
			#pragma omp parallel for reduction(min:firstInvalidRow) schedule(static)
			for (BigNumber i = 0; i < A_TT.rows(); i++)
			{
				for (SparseMatrix::InnerIterator it(A_TT, i); it; ++it)
					if (it.col() / blockSize != i / blockSize && it.value() != 0)
						firstInvalidRow = min(firstInvalidRow, i);
			}
			if (firstInvalidRow == A_TT.rows())
				return;
			for (SparseMatrix::InnerIterator it(A_TT, firstInvalidRow); it; ++it)
				if (it.col() / blockSize != firstInvalidRow / blockSize && it.value() != 0)
					Utils::FatalError("fhhos4::Solver: A_TT has a non-zero (" + to_string(firstInvalidRow) + ", " + to_string(it.col()) + ") outside the diagonal blocks of the cells, with " + cellDoFs + ".");
		}

		// The triangles of M that the setup reads, in its square part (the columns < M.rows(): on several processes, those of
		// the faces of the process, in their order): both (readInFull), or the lower one. A triangular matrix where both are
		// read, or an upper triangular one where the lower is, would silently give another matrix (e.g. A_FF given
		// lower-only, as SetupSym() reads it on one process, on several processes). One parallel pass. reader: what reads M,
		// for the message.
		void CheckTriangles(const SparseMatrix& M, const string& name, bool readInFull, const string& reader)
		{
			BigNumber lower = 0, upper = 0;
			#pragma omp parallel for reduction(+:lower, upper) schedule(static)
			for (BigNumber i = 0; i < M.rows(); i++)
			{
				for (SparseMatrix::InnerIterator it(M, i); it; ++it)
				{
					if (it.value() != 0 && it.col() < M.rows())
					{
						lower += it.col() < i;
						upper += it.col() > i;
					}
				}
			}
			if (readInFull && (lower == 0) != (upper == 0))
				Utils::FatalError("fhhos4::Solver: " + name + " is " + (lower > 0 ? "lower" : "upper") + " triangular (no non-zero " + (lower > 0 ? "above" : "below") + " its diagonal), but " + reader + " reads it in full (both triangles).");
			if (!readInFull && lower == 0 && upper > 0)
				Utils::FatalError("fhhos4::Solver: " + name + " is upper triangular (no non-zero below its diagonal), but " + reader + " reads its lower triangular part: give it lower-only or in full.");
		}

		// The matrix of a view, read in place, after CheckCSR()
		unique_ptr<BorrowedSparseMatrix> Borrow(const CSRView& M, const string& name)
		{
			CheckCSR(M, name);
			static const SparseMatrixIndex noRows[1] = { 0 }; // the RowPointers of a matrix without rows, if null
			return make_unique<BorrowedSparseMatrix>(M.Rows, M.Cols, M.RowPointers ? M.RowPointers : noRows, M.ColumnIndices, M.Values);
		}

		// The end of the errors of the inputs of a distributed system given on one process: Comm forgotten, if it is not set
		// and MPI runs several processes
		string ForgottenComm(const Solver& s)
		{
#if FHHOS4_MPI
			int initialized = 0, finalized = 0, size = 1;
			MPI_Initialized(&initialized);
			MPI_Finalized(&finalized);
			if (s.Comm == MPI_COMM_NULL && initialized && !finalized)
				MPI_Comm_size(MPI_COMM_WORLD, &size);
			if (size > 1)
				return " Comm is not set, and MPI_COMM_WORLD has " + to_string(size) + " processes: for a system distributed over them, set Comm to their communicator (e.g. MPI_COMM_WORLD).";
#endif
			return "";
		}

		// The parameters of the discretization as set (-1, PolynomialSpace::Inferred: not set), checked
		DiscretizationInference::Discretization DiscretizationParametersSet(const Solver& s)
		{
			if (s.Dimension != -1 && s.Dimension != 2 && s.Dimension != 3)
				Utils::FatalError("fhhos4::Solver: Dimension must be 2 or 3 (-1: inferred from the blocks), got " + to_string(s.Dimension) + ".");
			if (s.FaceDegree < -1)
				Utils::FatalError("fhhos4::Solver: FaceDegree must be >= 0 (-1: inferred from the blocks), got " + to_string(s.FaceDegree) + ".");
			if (s.CellDegree < -1)
				Utils::FatalError("fhhos4::Solver: CellDegree must be >= 0 (-1: inferred from the blocks), got " + to_string(s.CellDegree) + ".");
			if (s.FaceDegree >= 0 && s.CellDegree >= 0 && abs(s.CellDegree - s.FaceDegree) > 1)
				Utils::FatalError("fhhos4::Solver: CellDegree must be FaceDegree - 1, FaceDegree or FaceDegree + 1, got " + to_string(s.CellDegree) + " with FaceDegree " + to_string(s.FaceDegree) + ".");
			if (s.PolynomialSpace != fhhos4::PolynomialSpace::Inferred)
				LibraryParameters::ProgramPolynomialSpace(s.PolynomialSpace); // refuses a value out of the enum
			if (s.VectorComponents < 1 && s.VectorComponents != -1)
				Utils::FatalError("fhhos4::Solver: VectorComponents must be >= 1 (1 for a scalar problem), got " + to_string(s.VectorComponents) + ".");
			return { s.Dimension, s.PolynomialSpace, s.FaceDegree, s.CellDegree };
		}

		// The DoFs of a cell and of a face, from Dimension, the degrees, PolynomialSpace and VectorComponents (-1: 1), set
		// or inferred by a setup (checked)
		pair<int, int> BlockSizes(const Solver& s)
		{
			DiscretizationParametersSet(s);
			if (s.Dimension == -1 || s.FaceDegree == -1 || s.CellDegree == -1 || s.PolynomialSpace == fhhos4::PolynomialSpace::Inferred)
				Utils::FatalError("fhhos4::Solver: the DoFs per cell and face need Dimension, FaceDegree, CellDegree and PolynomialSpace: set them, or call a setup first, which infers those not set from the blocks.");
			bool q = LibraryParameters::ProgramPolynomialSpace(s.PolynomialSpace);
			int components = s.VectorComponents == -1 ? 1 : s.VectorComponents;
			return { components * (int)PolynomialSpaceDimension(s.Dimension, s.CellDegree, q), components * (int)PolynomialSpaceDimension(s.Dimension - 1, s.FaceDegree, q) };
		}

		// The parameters of the discretization not set, inferred from the blocks (ADR-0023) and written into s (printed at
		// Verbosity >= 1). Dimension or a degree not set: from the stored entries of A_TT and A_TF of all the processes
		// (DiscretizationInference.h), VectorComponents then required. Otherwise PolynomialSpace alone, from these stored
		// entries too (those of Q, or P: which the checks of the setup then refuse if wrong, with the sizes it needs).
		// Collective.
		void InferDiscretization(Solver& s, const SparseMatrix& A_TT, const SparseMatrix& A_TF, const Communicator& comm)
		{
			using namespace DiscretizationInference;
			Discretization set;
			bool degreesSet = false;
			CollectiveCheck(comm, [&]()
			{
				set = DiscretizationParametersSet(s);
				degreesSet = set.Dimension != -1 && set.FaceDegree != -1 && set.CellDegree != -1;
				if (!degreesSet && s.VectorComponents == -1)
					Utils::FatalError("fhhos4::Solver: set VectorComponents (1 for a scalar unknown): Dimension, FaceDegree or CellDegree is inferred from the blocks, whose DoFs per cell and face don't give the number of components.");
				LibraryParameters::ProgramPCoarsening(s.PCoarsening); // refuses a value out of the enum
			});
			if (degreesSet && s.VectorComponents == -1)
				s.VectorComponents = 1;
			if (degreesSet && set.PolynomialSpace != fhhos4::PolynomialSpace::Inferred)
				return;
			if (degreesSet)
			{
				// The space alone: Q if P and Q have different DoFs per cell or face and the stored entries show those of Q
				// (the zeros inside the blocks of each cell stored), P otherwise
				auto sizes = [&](bool q) { return pair<int, int>(s.VectorComponents * (int)PolynomialSpaceDimension(s.Dimension, s.CellDegree, q), s.VectorComponents * (int)PolynomialSpaceDimension(s.Dimension - 1, s.FaceDegree, q)); };
				s.PolynomialSpace = fhhos4::PolynomialSpace::P;
				if (sizes(false) == sizes(true))
					return;
				BlockAnalysis local;
				bool failed = false;
				try
				{
					local = AnalyzeBlocks(A_TT, A_TF);
				}
				catch (const Error&)
				{
					failed = true;
				}
				if (comm.Any(failed))
					return;
				try // the same on all the processes
				{
					if (CombineAnalyses(comm.AllGatherV(vector<BlockAnalysis>{ local }), MemberNames) == sizes(true))
						s.PolynomialSpace = fhhos4::PolynomialSpace::Q;
				}
				catch (const Error&)
				{}
				return;
			}
			int cellBlockSize, faceBlockSize;
			BlockAnalysis local;
			CollectiveCheck(comm, [&]() { local = AnalyzeBlocks(A_TT, A_TF); });
			tie(cellBlockSize, faceBlockSize) = CombineAnalyses(comm.AllGatherV(vector<BlockAnalysis>{ local }), MemberNames);
			Inference inference = DiscretizationInference::InferDiscretization(cellBlockSize, faceBlockSize, s.VectorComponents, set, s.PCoarsening);
			if (inference.Solvers != 1)
				Utils::FatalError(Message(inference, MemberNames));
			s.Dimension = inference.Result.Dimension;
			s.PolynomialSpace = inference.Result.PolynomialSpace;
			s.FaceDegree = inference.Result.FaceDegree;
			s.CellDegree = inference.Result.CellDegree;
			if (s.Verbosity >= 1 && comm.IsRoot())
				cout << Description(inference, MemberNames) << endl;
		}
	}

	namespace
	{
		// The near null space vectors of the calling code, read in place: one column per function, one row per DoF
		using NearNullSpace = Eigen::Map<const Eigen::MatrixXd, 0, Eigen::OuterStride<>>;

		NearNullSpace MapNearNullSpace(const detail::ConstMatrixView& view)
		{
			return NearNullSpace(view.Data, view.Rows, view.Cols, Eigen::OuterStride<>(view.OuterStride));
		}

		void CheckNearNullSpaceSizes(const NearNullSpace& cells, const NearNullSpace& faces, Eigen::Index nCellDoFs, Eigen::Index nFaceDoFs, int components)
		{
			if (cells.rows() != nCellDoFs || faces.rows() != nFaceDoFs)
				Utils::FatalError("fhhos4::Solver: cellNearNullSpace and faceNearNullSpace have one row per DoF of the cells (" + to_string(nCellDoFs) + ") and of the faces (" + to_string(nFaceDoFs) + "), got " + to_string(cells.rows()) + " and " + to_string(faces.rows()) + " rows: they are the functions interpolated on the bases of all the cells and faces (a scalar unknown: the function 1), not one coefficient per cell and per face.");
			if (cells.cols() != faces.cols() || cells.cols() < components)
				Utils::FatalError("fhhos4::Solver: cellNearNullSpace and faceNearNullSpace have one column per function, the same functions in both, at least the constant of each of the " + to_string(components) + " components (VectorComponents), got " + to_string(cells.cols()) + " and " + to_string(faces.cols()) + " columns.");
			if (!cells.allFinite() || !faces.allFinite())
				Utils::FatalError("fhhos4::Solver: cellNearNullSpace or faceNearNullSpace has a coefficient that is not finite.");
		}

		// The rounding errors accepted in the near null space given, relative to each block: the calling code's interpolation
		// on an element of size h at coordinates of size |x| has errors of the order of eps |x| / h (a few 1e-9 on a sliver
		// face of a Voronoi mesh): elements down to about 1e-9 |x| pass. Wrong inputs (bases not hierarchical, block sizes)
		// give errors of order 1.
		constexpr double NearNullSpaceTolerance = 1e-6;

		// True if the columns of N are the constants of each component, in their order, on hierarchical bases whose first
		// function is constant: the column c has one non-zero coefficient per block, that of the DoF c (the constant of
		// the scalar basis times e_c), the same as in the first column up to the scale of the column (both to
		// NearNullSpaceTolerance). interpOfOne: then the interpolation of 1 on the scalar basis of each block, what the
		// multigrid takes (the first column).
		bool ConstantsOnly(const NearNullSpace& N, int blockSize, int components, Vector& interpOfOne)
		{
			if (N.cols() != components)
				return false;
			Eigen::Index nBlocks = N.rows() / blockSize;
			interpOfOne.resize(nBlocks);
			bool ok = true;
			#pragma omp parallel for reduction(&& : ok)
			for (Eigen::Index b = 0; b < nBlocks; ++b)
			{
				double first = N(b * blockSize, 0);
				interpOfOne[b] = first;
				for (int c = 0; c < components; ++c)
				{
					double constant = N(b * blockSize + c, c);
					ok = ok && constant != 0 && abs(constant * N(0, 0) - first * N(c, c)) <= NearNullSpaceTolerance * abs(first * N(c, c));
					for (int i = 0; i < blockSize; ++i)
						ok = ok && (i == c || abs(N(b * blockSize + i, c)) <= NearNullSpaceTolerance * abs(constant));
				}
			}
			return ok;
		}

		// The near null space functions (more than the constants of the components, e.g. the rigid body modes) on the
		// DoFs of degree <= 1 of each block (cells or faces), its first lowSize ones: what the multigrid takes
		// (UncondensedAMG::CellNearNullSpace), lowSize rows per block. Checked: on each block, independent functions of
		// degree <= 1 (their coefficients on its other DoFs zero, to NearNullSpaceTolerance relative).
		DenseMatrix LowDegreeFunctions(const NearNullSpace& N, int blockSize, int lowSize, const string& entity)
		{
			Eigen::Index nBlocks = N.rows() / blockSize;
			int m = (int)N.cols();
			if (lowSize > blockSize || m > lowSize)
				Utils::FatalError("fhhos4::Solver: " + to_string(m) + " near null space functions (more than the constants of the components: e.g. the rotations): the " + entity + "s need at least the degree 1 to hold them (CellDegree and FaceDegree >= 1), and no more functions than their " + to_string(min(lowSize, blockSize)) + " DoFs of degree <= 1.");
			DenseMatrix functions(nBlocks * lowSize, m);
			Eigen::Index wrongBlock = -1;
			#pragma omp parallel for
			for (Eigen::Index b = 0; b < nBlocks; ++b)
			{
				auto low = functions.middleRows(b * lowSize, lowSize);
				low = N.block(b * blockSize, 0, lowSize, m);
				double scale = low.cwiseAbs().maxCoeff();
				bool ok = scale > 0 && (blockSize == lowSize || N.block(b * blockSize + lowSize, 0, blockSize - lowSize, m).cwiseAbs().maxCoeff() <= NearNullSpaceTolerance * scale);
				if (!ok || Eigen::ColPivHouseholderQR<DenseMatrix>(low).rank() != m)
				{
					#pragma omp critical
					wrongBlock = b;
				}
			}
			if (wrongBlock != -1)
				Utils::FatalError("fhhos4::Solver: the near null space functions on the " + entity + " " + to_string(wrongBlock) + " are not " + to_string(m) + " independent functions of degree <= 1 on a hierarchical basis (their coefficients zero beyond its first " + to_string(lowSize) + " DoFs, those of degree <= 1): for a vector-valued unknown, give the constant of each component, in their order, or the rigid body modes (the translations and the rotations).");
			return functions;
		}
	}

	struct Solver::Impl
	{
		// Set by the setup
		bool Symmetric = true; // the matrix is symmetric (SetupSym()), or not (SetupNonSym())
		fhhos4::Krylov Krylov = fhhos4::Krylov::FCG;                       // Solver::Krylov, or its default for the symmetry of the matrix
		fhhos4::CoarseSolver CoarseSolver = fhhos4::CoarseSolver::Cholesky; // Solver::CoarseSolver, or its default for the symmetry of the matrix
		bool PolynomialSpaceQ = false; // Solver::PolynomialSpace
		int CellBlockSize = 0;
		int FaceBlockSize = 0;
		Eigen::Index NCellDoFs = 0;
		SparseMatrix A; // the condensed matrix, computed by the setup (on one process): the solvers keep a pointer to it
		bool Singular = false; // Solver::SingularMatrix, at the setup: the kernel of A is Multigrid->Kernel()
		int NearNullSpaceFunctions = 0; // more near null space functions than the constants (e.g. the rotations): their number, 0 otherwise
		unique_ptr<BorrowedSparseMatrix> GivenA_FT; // the caller's A_FT, read in place by Condensation (SetupNonSym())
		unique_ptr<StaticCondensation> Condensation; // after a setup from the blocks: for Solve(b_T, b_F, x_T, x_F)
		unique_ptr<UncondensedAMG> Multigrid;
		unique_ptr<IterativeSolver> KrylovSolver; // preconditioned by Multigrid; null if Krylov is None
		bool IsSetUp = false;

		// The processes of the solver (Solver::Comm with MPI; one otherwise), and, on several processes, the faces of the
		// cells of the process (owned, then ghosts), the condensation and the condensed matrix, distributed
		Communicator Comm;
		int SharingProcesses = 1; // of Comm on the node of this process (see CallScope)
		shared_ptr<const IndexMap> Faces;
		unique_ptr<DistributedStaticCondensation> DistributedCondensation;
		DistributedMatrix DistributedA;
		Eigen::Index NFaceDoFs = 0; // of the process

		bool IsDistributed() const
		{
			return Comm.IsDistributed();
		}

		// The communicator of the solver: Solver::Comm with MPI; one process if it is not set, with no MPI call (MPI may
		// not be initialized), but MUMPS's, compiled with MPI
		void SetCommunicator(const Solver& s)
		{
#if FHHOS4_MPI
			int initialized = 0;
			MPI_Initialized(&initialized); // allowed before MPI_Init()
			if (s.Comm == MPI_COMM_NULL && s.CoarseSolver == fhhos4::CoarseSolver::MUMPS && !initialized)
				Utils::FatalError("fhhos4::Solver: CoarseSolver::MUMPS needs MPI initialized (MPI_Init()): the library is compiled with MPI, and so is its MUMPS.");
			Comm = s.Comm == MPI_COMM_NULL ? Communicator() : Communicator(s.Comm);
#else
			Comm = Communicator();
#endif
			SharingProcesses = Comm.SharingProcesses();
		}

		IterativeSolver* ActiveSolver() const
		{
			if (KrylovSolver)
				return KrylovSolver.get();
			return Multigrid.get();
		}

		// Checks the parameters, and computes the block sizes and the Krylov method for the symmetry of the matrix
		void CheckParameters(const Solver& s, bool symmetric)
		{
			tie(CellBlockSize, FaceBlockSize) = BlockSizes(s);
			PolynomialSpaceQ = LibraryParameters::ProgramPolynomialSpace(s.PolynomialSpace);
			switch (s.Krylov)
			{
				case fhhos4::Krylov::Default:
					Krylov = symmetric ? fhhos4::Krylov::FCG : fhhos4::Krylov::GCR;
					break;
				case fhhos4::Krylov::FCG:
				case fhhos4::Krylov::GCR:
				case fhhos4::Krylov::None:
					Krylov = s.Krylov;
					break;
				default:
					Utils::FatalError("fhhos4::Solver: invalid Krylov (" + to_string((int)s.Krylov) + ").");
			}
			Symmetric = symmetric;
			CoarseSolver = s.CoarseSolver != fhhos4::CoarseSolver::Default ? s.CoarseSolver : (symmetric ? fhhos4::CoarseSolver::Cholesky : fhhos4::CoarseSolver::LU);
			if (!symmetric && Krylov == fhhos4::Krylov::FCG)
				Utils::FatalError("fhhos4::Solver: the flexible conjugate gradient requires a symmetric matrix: set Krylov to Krylov::GCR (or Default) for a non-symmetric one.");
			if (!symmetric && CoarseSolver == fhhos4::CoarseSolver::Cholesky)
				Utils::FatalError("fhhos4::Solver: the Cholesky factorization requires a symmetric matrix: set CoarseSolver to CoarseSolver::LU (or Default) for a non-symmetric one.");
			if (!symmetric && s.SingularMatrix)
				Utils::FatalError("fhhos4::Solver: SingularMatrix requires a symmetric matrix (SetupSym()): the kernel of the transpose of a non-symmetric matrix is not the interpolation of 1 in general.");
			if (s.Restart < 1 && s.Restart != -1)
				Utils::FatalError("fhhos4::Solver: Restart must be >= 1, or -1 (the Krylov method's default), got " + to_string(s.Restart) + ".");
			if (s.PreSmoothingIterations < -1 || s.PostSmoothingIterations < -1)
				Utils::FatalError("fhhos4::Solver: PreSmoothingIterations and PostSmoothingIterations must be >= 0, or -1 (the smoother's default), got " + to_string(s.PreSmoothingIterations) + " and " + to_string(s.PostSmoothingIterations) + ".");
			LibraryParameters::ProgramReproducibility(s.Reproducibility); // refuses a value out of the enum
			string mode = s.Reproducibility == fhhos4::ReproducibilityMode::OnAnyNThreads ? "ReproducibilityMode::OnAnyNThreads" : "ReproducibilityMode::OnFixedNThreads";
			for (fhhos4::Smoother smoother : { s.PreSmoother, s.PostSmoother })
			{
				if (!symmetric && SmootherFactory::IsChebyshev(LibraryParameters::ProgramSmoother(smoother)))
					Utils::FatalError("fhhos4::Solver: the Chebyshev smoothers require a symmetric positive definite matrix: leave PreSmoother and PostSmoother Default for a non-symmetric one.");
				if (s.Reproducibility == fhhos4::ReproducibilityMode::OnAnyNThreads && SmootherFactory::IsHybrid(LibraryParameters::ProgramSmoother(smoother)))
					Utils::FatalError("fhhos4::Solver: " + mode + ", but the results of the hybrid smoothers (HybridBlockGaussSeidel, L1HybridBlockGaussSeidel and their backward versions) depend on the number of threads: set PreSmoother to L1BlockGaussSeidel, sequential in each process (or leave PreSmoother and PostSmoother Default).");
			}
			if (s.Reproducibility != fhhos4::ReproducibilityMode::None && CoarseSolver == fhhos4::CoarseSolver::MUMPS && Comm.IsDistributed())
				Utils::FatalError("fhhos4::Solver: " + mode + ", but on several processes the solutions of MUMPS (CoarseSolver::MUMPS) vary from run to run: leave CoarseSolver Default (or Cholesky, LU: the coarse matrix gathered on the process of rank 0).");
			if (!(s.KCycleMinimumOperatorReduction >= 0))
				Utils::FatalError("fhhos4::Solver: KCycleMinimumOperatorReduction must be >= 0, got " + to_string(s.KCycleMinimumOperatorReduction) + ".");
			if (!(s.L1Theta >= 0))
				Utils::FatalError("fhhos4::Solver: L1Theta must be >= 0, got " + to_string(s.L1Theta) + ".");
#if FHHOS4_MPI
			if (s.CoarseSolverMaxRowsPerProcess < 0)
				Utils::FatalError("fhhos4::Solver: CoarseSolverMaxRowsPerProcess must be >= 0 (0: MUMPS on all the processes), got " + to_string(s.CoarseSolverMaxRowsPerProcess) + ".");
#endif
		}

		// The sizes and structure of the inputs, against the dimension and the degrees. A_FT: null if the matrix is
		// symmetric.
		void CheckInputs(const Solver& s, const SparseMatrix& A_TT, const SparseMatrix& A_TF, const SparseMatrix* A_FT, const SparseMatrix& A_FF) const
		{
			string space = string(", PolynomialSpace ") + (PolynomialSpaceQ ? "Q" : "P") + (s.VectorComponents > 1 ? ", VectorComponents " + to_string(s.VectorComponents) : "");
			string cellDoFs = to_string(CellBlockSize) + " DoFs per cell (CellDegree " + to_string(s.CellDegree) + ", Dimension " + to_string(s.Dimension) + space + ")";
			string faceDoFs = to_string(FaceBlockSize) + " DoFs per face (FaceDegree " + to_string(s.FaceDegree) + ", Dimension " + to_string(s.Dimension) + space + ")";
			Eigen::Index nCellDoFs = A_TF.rows();
			Eigen::Index nFaceDoFs = A_TF.cols();
			auto size = [](const SparseMatrix& M) { return to_string(M.rows()) + " x " + to_string(M.cols()); };
			if (nCellDoFs % CellBlockSize != 0)
				Utils::FatalError("fhhos4::Solver: the number of rows of A_TF (" + to_string(nCellDoFs) + ") is not a multiple of the " + cellDoFs + ".");
			if (nFaceDoFs % FaceBlockSize != 0)
				Utils::FatalError("fhhos4::Solver: the number of columns of A_TF (" + to_string(nFaceDoFs) + ") is not a multiple of the " + faceDoFs + ".");
			if (A_TT.rows() != nCellDoFs || A_TT.cols() != nCellDoFs)
				Utils::FatalError("fhhos4::Solver: A_TT is " + size(A_TT) + ", expected " + to_string(nCellDoFs) + " x " + to_string(nCellDoFs) + " (the rows of A_TF).");
			if (A_FT && (A_FT->rows() != nFaceDoFs || A_FT->cols() != nCellDoFs))
				Utils::FatalError("fhhos4::Solver: A_FT is " + size(*A_FT) + ", expected " + to_string(nFaceDoFs) + " x " + to_string(nCellDoFs) + " (the transpose of A_TF).");
			if (A_FF.rows() != nFaceDoFs || A_FF.cols() != nFaceDoFs)
				Utils::FatalError("fhhos4::Solver: A_FF is " + size(A_FF) + ", expected " + to_string(nFaceDoFs) + " x " + to_string(nFaceDoFs) + " (the columns of A_TF).");

			CheckBlockDiagonal(A_TT, CellBlockSize, cellDoFs);
			string reader = Symmetric ? "SetupSym()" : "SetupNonSym()";
			CheckTriangles(A_TT, "A_TT", !Symmetric, reader);
			CheckTriangles(A_FF, "A_FF", !Symmetric, reader);
		}

		// The near null space as the multigrid takes it. The constants of the components: their interpolation of 1, one
		// coefficient per cell and per face (false). More functions (e.g. the rotations): true, see NearNullSpaceBeyondConstants().
		// Collective: the same answer on all the processes.
		bool ReduceNearNullSpace(const Solver& s, const NearNullSpace& cells, const NearNullSpace& faces, Eigen::Index nCellDoFs, Eigen::Index nFaceDoFs, Vector& cellInterpOfOne, Vector& faceInterpOfOne) const
		{
			// The same functions on all the processes, so that they all take the same path
			int functions = (int)cells.cols();
			if (Comm.Min(functions) != Comm.Max(functions))
				Utils::FatalError("fhhos4::Solver: cellNearNullSpace has " + to_string(Comm.Min(functions)) + " to " + to_string(Comm.Max(functions)) + " columns on the processes: the same functions on all of them.");
			bool constants = false;
			CollectiveCheck(Comm, [&]()
			{
				CheckNearNullSpaceSizes(cells, faces, nCellDoFs, nFaceDoFs, s.VectorComponents);
				bool cellConstants = ConstantsOnly(cells, CellBlockSize, s.VectorComponents, cellInterpOfOne);
				constants = ConstantsOnly(faces, FaceBlockSize, s.VectorComponents, faceInterpOfOne) && cellConstants;
				if (!constants && cells.cols() == s.VectorComponents)
				{
					string entity = cellConstants ? "face" : "cell";
					ostringstream tolerance;
					tolerance << NearNullSpaceTolerance;
					bool scalar = s.VectorComponents == 1;
					Utils::FatalError("fhhos4::Solver: the given " + entity + "NearNullSpace seems not to be the interpolation of " + (scalar ? "1" : "the constants of the " + to_string(s.VectorComponents) + " components") + " on bases whose first function is constant: " + (scalar ? "the first coefficient" : "in the column c, the coefficient c") + " of each " + entity + " must be non-zero, the others at most " + tolerance.str() + " times that coefficient.");
				}
			});
			return !constants;
		}

		// The number of iterations of the smoother when Solver::Pre/PostSmoothingIterations is -1: the degree 2 for the
		// Chebyshev smoothers (PERFORMANCE.md), 1 otherwise
		static int DefaultSmoothingIterations(SmootherType smoother)
		{
			return SmootherFactory::IsChebyshev(smoother) ? 2 : 1;
		}

		// The arguments of the program fhhos4 that give the same multigrid
		ProgramArguments Arguments(const Solver& s) const
		{
			ProgramArguments args;
			args.Solver.Tolerance = s.Tolerance;
			args.Solver.MaxIterations = s.MaxIterations;
			args.Solver.PrintIterationResults = s.Verbosity >= 2;
			args.Solver.Reproducibility = LibraryParameters::ProgramReproducibility(s.Reproducibility);
			MultigridArguments& mg = args.Solver.MG;
			mg.Cycle = LibraryParameters::ProgramCycle(s.Cycle);
			mg.WLoops = s.Cycle == fhhos4::Cycle::W ? 2 : 1;
			mg.P_CS = LibraryParameters::ProgramPCoarsening(s.PCoarsening);
			mg.CoarseningProlongationCode = (int)LibraryParameters::ProgramProlongation(s.Prolongation);
			mg.KCycleKrylov = Krylov == fhhos4::Krylov::GCR || !Symmetric ? KrylovMethod::GCR : KrylovMethod::FCG; // GCR under GCR (Notay)
			// Default: whatever the Krylov method (PERFORMANCE.md)
			mg.PreSmoother = s.PreSmoother != fhhos4::Smoother::Default ? LibraryParameters::ProgramSmoother(s.PreSmoother) : UncondensedAMGDefaultPreSmoother(Symmetric, args.Solver.Reproducibility);
			mg.PostSmoother = LibraryParameters::ProgramSmoother(s.PostSmoother); // Default: the program's, the adjoint of the pre-smoother (rbgs after bgs, the same Chebyshev...)
			mg.PreSmoothingIterations = s.PreSmoothingIterations >= 0 ? s.PreSmoothingIterations : DefaultSmoothingIterations(mg.PreSmoother);
			// PostSmoother Default: of the type of the pre-smoother
			mg.PostSmoothingIterations = s.PostSmoothingIterations >= 0 ? s.PostSmoothingIterations : DefaultSmoothingIterations(mg.PostSmoother != SmootherType::Default ? mg.PostSmoother : mg.PreSmoother);
			mg.L1Theta = s.L1Theta;
			mg.KCycleMinimumOperatorReduction = s.KCycleMinimumOperatorReduction;
			mg.CoarseningFactor = s.CoarseningFactor;
			mg.MatrixMaxSizeForCoarsestLevel = s.CoarseMatrixMaxRows;
#if FHHOS4_MPI
			mg.CoarseLevelMinRowsPerProcess = s.CoarseLevelMinRowsPerProcess;
			args.Solver.CoarseSolverMaxRowsPerProcess = s.CoarseSolverMaxRowsPerProcess;
			mg.RedistributeCoarseLevels = s.RedistributeCoarseLevels;
			mg.RedistributeCoarseLevelsOnFirstNode = s.RedistributeCoarseLevelsOnFirstNode;
#endif
			mg.CoarseSolverCode = LibraryParameters::ProgramCoarseSolver(CoarseSolver, Symmetric);
			mg.UAMGMixedPrecision = s.MixedPrecision;
			mg.UAMGBlockCSRStorage = s.BlockCSRStorage;
			mg.UAMGPermuteInDownwindOrder = s.PermuteInDownwindOrder;
			bool defaultCoarseOperator = true, defaultCycle = false, defaultHPCoarseningStgy = true;
			ApplyUncondensedAMGDefaults(mg, s.FaceDegree, defaultCoarseOperator, defaultCycle, defaultHPCoarseningStgy);
			return args;
		}

		// More near null space functions than the constants of the components (the rigid body modes of elasticity:
		// ReduceNearNullSpace()), checked, on the DoFs of degree <= 1 of the cells and faces: what Setup() gives to the
		// multigrid, whose last p-level and h-levels hold them instead of the constants (UncondensedAMG::CellNearNullSpace)
		pair<DenseMatrix, DenseMatrix> NearNullSpaceBeyondConstants(const Solver& s, const NearNullSpace& cells, const NearNullSpace& faces) const
		{
			if (!Symmetric)
				Utils::FatalError("fhhos4::Solver: more near null space functions than the constants of the components (e.g. the rotations): SetupSym() only.");
			if (s.FaceDegree < 1 || s.CellDegree < 1)
				Utils::FatalError("fhhos4::Solver: more near null space functions than the constants of the components (e.g. the rotations): FaceDegree and CellDegree must be >= 1, the degree of these functions.");
			int components = s.VectorComponents;
			DenseMatrix cellFunctions = LowDegreeFunctions(cells, CellBlockSize, components * (int)PolynomialSpaceDimension(s.Dimension, 1, PolynomialSpaceQ), "cell");
			DenseMatrix faceFunctions = LowDegreeFunctions(faces, FaceBlockSize, components * (int)PolynomialSpaceDimension(s.Dimension - 1, 1, PolynomialSpaceQ), "face");
			return { std::move(cellFunctions), std::move(faceFunctions) };
		}

		// A_FT: null if the matrix is symmetric; kept until the next setup (the solves read it).
		// cellFunctions, faceFunctions: empty, or NearNullSpaceBeyondConstants() (then the interpolations of 1 are ones).
		void Setup(const Solver& s, const SparseMatrix& A_TT, const SparseMatrix& A_TF, unique_ptr<BorrowedSparseMatrix> A_FT, const SparseMatrix& A_FF, const Vector& cellInterpOfOne, const Vector& faceInterpOfOne,
		           DenseMatrix cellFunctions = DenseMatrix(), DenseMatrix faceFunctions = DenseMatrix())
		{
			auto start = chrono::steady_clock::now();
			Reset();
			GivenA_FT = std::move(A_FT);
			NCellDoFs = A_TF.rows();
			NFaceDoFs = A_TF.cols();

			ProgramArguments args = Arguments(s);
			CreateSolvers(args, s, std::move(cellFunctions), std::move(faceFunctions));

			SetupTimes::Scope condensation(SetupTimes::Condensation, 0);
			Condensation = make_unique<StaticCondensation>(A_TT, A_TF, GivenA_FT.get(), CellBlockSize);
			A = Condensation->CondensedMatrix(A_FF, Symmetric);
			condensation.Stop();

			// The blocks are only read during the setup (UncondensedAMG::Setup())
			SparseMatrix symmetric; // empty A_FT: symmetric matrix
			ActiveSolver()->Setup(A, A_TT, A_TF, GivenA_FT ? *GivenA_FT : symmetric, A_FF, cellInterpOfOne, faceInterpOfOne);
			if (s.SingularMatrix)
				CheckKernel(s);
			IsSetUp = true;
			PrintLevelsPrecision(s);
			PrintSetupTimes(s);

			if (s.Verbosity == 1 || s.Verbosity == 2)
				cout << "fhhos4: setup of " << Multigrid->NumberOfLevels() << " levels in " << Seconds(start) << " s" << endl;
		}

		// On several processes: from the blocks of the uncondensed system, the rows of the process (see
		// Solver::SetupSym()), A_FF in full; A_FT on the rows of all the faces of faces and the columns of the cells
		// of the process (DistributedStaticCondensation), empty if the system is symmetric. cellFunctions,
		// faceFunctions: as in Setup(), on the cells and faces of the process.
		void SetupDistributed(const Solver& s, const SparseMatrix& A_TT, const SparseMatrix& A_TF, SparseMatrix A_FT, const SparseMatrix& A_FF, shared_ptr<const IndexMap> faces, const Vector& cellInterpOfOne, const Vector& faceInterpOfOne,
		                      DenseMatrix cellFunctions, DenseMatrix faceFunctions)
		{
			auto start = chrono::steady_clock::now();
			Reset();
			Faces = faces;
			NCellDoFs = A_TF.rows();
			NFaceDoFs = A_FF.rows();

			ProgramArguments args = Arguments(s);
			CreateSolvers(args, s, std::move(cellFunctions), std::move(faceFunctions));

			SetupTimes::Scope condensation(SetupTimes::Condensation, 0);
			DistributedCondensation = make_unique<DistributedStaticCondensation>(A_TT, A_TF, std::move(A_FT), faces, CellBlockSize, FaceBlockSize);
			DistributedA = DistributedCondensation->CondensedMatrix(A_FF);
			condensation.Stop();
			ActiveSolver()->Setup(DistributedA, A_TT, A_TF, DistributedCondensation->A_FT(), faces, cellInterpOfOne, faceInterpOfOne);
			if (s.SingularMatrix)
				CheckKernel(s);
			IsSetUp = true;
			PrintLevelsPrecision(s);
			PrintSetupTimes(s);

			if ((s.Verbosity == 1 || s.Verbosity == 2) && Comm.IsRoot())
				cout << "fhhos4: setup of " << Multigrid->NumberOfLevels() << " levels on " << Comm.Size() << " processes in " << Seconds(start) << " s" << endl;
		}

		// Verbosity >= 3, after the setup of the multigrid: the precision of its levels, and why if it is not the one
		// asked for (Solver::MixedPrecision)
		void PrintLevelsPrecision(const Solver& s) const
		{
			if (s.Verbosity < 3 || !Comm.IsRoot())
				return;
			if (Multigrid->LevelsInSinglePrecision() && NearNullSpaceFunctions > 0)
				cout << "fhhos4: levels of degree >= 1 in single precision (MixedPrecision), the coarser ones in double precision (more near null space functions than the constants of the components)" << endl;
			else if (Multigrid->LevelsInSinglePrecision())
				cout << "fhhos4: levels in single precision (MixedPrecision)" << endl;
			else if (!s.MixedPrecision)
				cout << "fhhos4: levels in double precision (MixedPrecision is false)" << endl;
			else
				cout << "fhhos4: levels in double precision (MixedPrecision does not apply to these parameters: see the setup above)" << endl;
		}

		// Verbosity >= 3, at the end of the setup: the time of its phases since Solver::Setup() (SetupTimes), and the share of
		// each level
		void PrintSetupTimes(const Solver& s) const
		{
			if (s.Verbosity < 3 || !Comm.IsRoot())
				return;
			double total = SetupTimes::Current.SecondsSinceStart();
			cout << "fhhos4: setup of " << Multigrid->NumberOfLevels() << " levels" << (IsDistributed() ? " on " + to_string(Comm.Size()) + " processes" : "") << " in " << fixed << setprecision(3) << total << " s" << endl;
			PrintTimes(vector<string>(begin(SetupTimes::Names), end(SetupTimes::Names)), SetupTimes::Current, total, Multigrid->NumberOfLevels(), IsDistributed());
		}

		// Solver::SingularMatrix, after the setup of the multigrid: the kernel of A, the multigrid's (the interpolation of 1
		// on the faces of each component, or the near null space functions orthonormalized; on several processes, on the
		// faces of the process), checked: A z = 0 up to the rounding errors. Otherwise the projections of the right-hand
		// sides would silently solve another problem (e.g. a Dirichlet face in the system, or a wrong near null space).
		void CheckKernel(const Solver& s)
		{
			Singular = true;
			for (const Vector& z : Multigrid->Kernel())
			{
				double relative;
				if (IsDistributed())
					relative = Parallel::Norm(DistributedA * z) / sqrt(Comm.Sum(DistributedA.Diag.squaredNorm() + DistributedA.Offd.squaredNorm()));
				else
					relative = Vector(A.selfadjointView<Eigen::Lower>() * z).norm() / A.norm(); // A: lower triangular part
				if (!(relative < 1e-8) && NearNullSpaceFunctions > 0)
					Utils::FatalError("fhhos4::Solver: SingularMatrix, but the near null space functions are not in the kernel of the matrix (|A z| / (|A| |z|) = " + to_string(relative) + ", z: a combination of the functions on the faces): is there a Dirichlet face in the system (e.g. a clamped face for elasticity), or are the functions wrong?");
				if (!(relative < 1e-8))
					Utils::FatalError("fhhos4::Solver: SingularMatrix, but the interpolation of 1 is not in the kernel of the matrix (|A z| / (|A| |z|) = " + to_string(relative) + ", z: the interpolation of 1 on the faces" + (s.VectorComponents > 1 ? ", on a component" : "") + "): is there a Dirichlet face in the system, or is the interpolation of 1 wrong?");
			}
		}

		void Reset()
		{
			IsSetUp = false;
			Singular = false;
			NearNullSpaceFunctions = 0;
			KrylovSolver.reset();
			Multigrid.reset();
			Condensation.reset();
			DistributedCondensation.reset();
			DistributedA = DistributedMatrix();
			Faces.reset();
			A = SparseMatrix();
		}

		// The multigrid, and the Krylov method preconditioned by one cycle (SolverPreconditioner), as SolverFactory (-s
		// fcguamg, gcruamg), except the residual replacement: the tolerance applies to the true residual
		// (Result::RelativeResidual = |b - Ax|/|b|). cellFunctions, faceFunctions: see Setup().
		void CreateSolvers(const ProgramArguments& args, const Solver& s, DenseMatrix cellFunctions, DenseMatrix faceFunctions)
		{
			ExportModule out;
			Multigrid.reset(AlgebraicSolverFactory::CreateUncondensedAMG(args, s.Dimension, s.FaceDegree, PolynomialSpaceQ, CellBlockSize, FaceBlockSize, FaceBlockSize, out, AlgebraicSolverFactory::AlgebraicCoarseSolvers(s.Dimension, out)));
			Multigrid->SingularMatrix = s.SingularMatrix;
			Multigrid->VectorComponents = s.VectorComponents;
			NearNullSpaceFunctions = (int)faceFunctions.cols();
			if (NearNullSpaceFunctions > 0)
			{
				Multigrid->CellNearNullSpace = std::move(cellFunctions);
				Multigrid->FaceNearNullSpace = std::move(faceFunctions);
			}
			if (Krylov == fhhos4::Krylov::FCG)
			{
				auto fcg = make_unique<FlexibleConjugateGradient>(s.Restart > 0 ? s.Restart : 1);
				fcg->ResidualRecomputation = 20;
				fcg->Precond = SolverPreconditioner(Multigrid.get());
				KrylovSolver = std::move(fcg);
			}
			else if (Krylov == fhhos4::Krylov::GCR)
			{
				auto gcr = s.Restart > 0 ? make_unique<GeneralizedConjugateResidual>(s.Restart) : make_unique<GeneralizedConjugateResidual>();
				gcr->ResidualReplacement = true;
				gcr->Precond = SolverPreconditioner(Multigrid.get());
				KrylovSolver = std::move(gcr);
			}
			ActiveSolver()->PrintIterationResults = args.Solver.PrintIterationResults;
		}

		void CheckSetUp(const char* function) const
		{
			if (!IsSetUp)
				Utils::FatalError(string("fhhos4::Solver::") + function + "(): a setup function must be called first (and succeed).");
		}

		void CheckVectorSize(Eigen::Index size, const char* vector) const
		{
			if (size != NFaceDoFs)
				Utils::FatalError(string("fhhos4::Solver: the vector ") + vector + " has " + to_string(size) + " rows, expected " + to_string(NFaceDoFs) + " (the faces DoFs" + (IsDistributed() ? " of the process" : "") + ").");
		}

		void CheckCellVectorSize(Eigen::Index size, const char* vector) const
		{
			if (size != NCellDoFs)
				Utils::FatalError(string("fhhos4::Solver: the vector ") + vector + " has " + to_string(size) + " rows, expected " + to_string(NCellDoFs) + " (the cells DoFs" + (IsDistributed() ? " of the process" : "") + ").");
		}

		// Calls f on the static condensation of the setup, distributed or not (the same functions)
		template <typename F>
		auto WithCondensation(F f) const
		{
			if (DistributedCondensation)
				return f(*DistributedCondensation);
			return f(*Condensation);
		}
	};

	Solver::Solver()
		: _impl(make_unique<Impl>())
	{}

	Solver::~Solver() = default;
	Solver::Solver(Solver&&) noexcept = default;
	Solver& Solver::operator=(Solver&&) noexcept = default;

	void Solver::Setup(bool symmetric, const CSRView& A_TT, const CSRView& A_TF, const CSRView* A_FT, const CSRView& A_FF,
	                   detail::ConstMatrixView cellNearNullSpace, detail::ConstMatrixView faceNearNullSpace, const GhostGlobalNumbers& faceGhostGlobalNumbers,
	                   const GhostGlobalNumbers& cellGhostGlobalNumbers)
	{
		_impl->SetCommunicator(*this);
		CallScope scope(*this, _impl->Comm, _impl->SharingProcesses);
		SetupTimes::Current.Reset();
		if (_impl->IsDistributed())
		{
			SetupDistributed(symmetric, A_TT, A_TF, A_FT, A_FF, cellNearNullSpace, faceNearNullSpace, faceGhostGlobalNumbers, cellGhostGlobalNumbers);
			return;
		}
		if (faceGhostGlobalNumbers.Count != 0 || cellGhostGlobalNumbers.Count != 0)
			Utils::FatalError("fhhos4::Solver: faceGhostGlobalNumbers or cellGhostGlobalNumbers on one process (Comm): the ghosts are the faces and cells of other processes." + ForgottenComm(*this));
		// The inputs, read in place, checked before the previous setup is replaced
		SetupTimes::Scope checks(SetupTimes::InputChecks, 0);
		unique_ptr<BorrowedSparseMatrix> a_TT = Borrow(A_TT, "A_TT"), a_TF = Borrow(A_TF, "A_TF");
		unique_ptr<BorrowedSparseMatrix> a_FT = A_FT ? Borrow(*A_FT, "A_FT") : nullptr;
		unique_ptr<BorrowedSparseMatrix> a_FF = Borrow(A_FF, "A_FF");
		if (a_FF->cols() > a_FF->rows()) // the columns of ghost faces: the rows of a process of a distributed system
			Utils::FatalError("fhhos4::Solver: A_FF (" + to_string(a_FF->rows()) + " x " + to_string(a_FF->cols()) + ") has more columns than rows: on one process (Comm), it is square." + ForgottenComm(*this));
		InferDiscretization(*this, *a_TT, *a_TF, _impl->Comm);
		_impl->CheckParameters(*this, symmetric);
		_impl->CheckInputs(*this, *a_TT, *a_TF, a_FT.get(), *a_FF);
		NearNullSpace cells = MapNearNullSpace(cellNearNullSpace);
		NearNullSpace faces = MapNearNullSpace(faceNearNullSpace);
		Vector cellOne, faceOne;
		if (_impl->ReduceNearNullSpace(*this, cells, faces, a_TF->rows(), a_TF->cols(), cellOne, faceOne))
		{
			auto [cellFunctions, faceFunctions] = _impl->NearNullSpaceBeyondConstants(*this, cells, faces);
			checks.Stop();
			_impl->Setup(*this, *a_TT, *a_TF, nullptr, *a_FF, Vector::Ones(a_TF->rows() / _impl->CellBlockSize), Vector::Ones(a_TF->cols() / _impl->FaceBlockSize), std::move(cellFunctions), std::move(faceFunctions));
		}
		else
		{
			checks.Stop();
			_impl->Setup(*this, *a_TT, *a_TF, std::move(a_FT), *a_FF, cellOne, faceOne);
		}
	}

	// On several processes, the parameters are those of the process of rank 0 (the same on all of them)
	void Solver::SetupDistributed(bool symmetric, const CSRView& A_TT, const CSRView& A_TF, const CSRView* A_FT, const CSRView& A_FF,
	                              detail::ConstMatrixView cellNearNullSpace, detail::ConstMatrixView faceNearNullSpace, const GhostGlobalNumbers& faceGhostGlobalNumbers,
	                              const GhostGlobalNumbers& cellGhostGlobalNumbers)
	{
		const Communicator& comm = _impl->Comm;
		SetupTimes::Scope checks(SetupTimes::InputChecks, 0);
		unique_ptr<BorrowedSparseMatrix> a_TT, a_TF, a_FT, a_FF;
		shared_ptr<const IndexMap> faces;
		CollectiveCheck(comm, [&]()
		{
			for (auto [ghosts, name] : { pair(&faceGhostGlobalNumbers, "faceGhostGlobalNumbers"), pair(&cellGhostGlobalNumbers, "cellGhostGlobalNumbers") })
				if (ghosts->Count < 0 || (ghosts->Count > 0 && !ghosts->Numbers))
					Utils::FatalError(string("fhhos4::Solver: ") + name + ": a negative Count, or no Numbers.");
			if (symmetric && cellGhostGlobalNumbers.Count != 0)
				Utils::FatalError("fhhos4::Solver: cellGhostGlobalNumbers are the ghost cells of A_FT, for a non-symmetric system only (SetupNonSym()).");
			a_TT = Borrow(A_TT, "A_TT");
			a_TF = Borrow(A_TF, "A_TF");
			if (A_FT)
				a_FT = Borrow(*A_FT, "A_FT");
			a_FF = Borrow(A_FF, "A_FF");
		});
		InferDiscretization(*this, *a_TT, *a_TF, comm);
		CollectiveCheck(comm, [&]() { _impl->CheckParameters(*this, symmetric); });
		int cbs = _impl->CellBlockSize, fbs = _impl->FaceBlockSize;
		CollectiveCheck(comm, [&]()
		{
			auto size = [](const SparseMatrix& M) { return to_string(M.rows()) + " x " + to_string(M.cols()); };
			if (a_TF->rows() % cbs != 0 || a_TT->rows() != a_TF->rows() || a_TT->cols() != a_TT->rows())
				Utils::FatalError("fhhos4::Solver: on several processes, A_TT (" + size(*a_TT) + ") and A_TF (" + size(*a_TF) + ") have the rows of the cells of the process (" + to_string(cbs) + " DoFs per cell), A_TT the same columns.");
			if (a_FF->rows() % fbs != 0 || a_FF->cols() != a_TF->cols() || a_FF->cols() != a_FF->rows() + faceGhostGlobalNumbers.Count * fbs)
				Utils::FatalError("fhhos4::Solver: on several processes, A_FF (" + size(*a_FF) + ") has the rows of the faces of the process (" + to_string(fbs) + " DoFs per face), and A_FF and A_TF (" + size(*a_TF) + ") the columns of the faces of the process then of its " + to_string(faceGhostGlobalNumbers.Count) + " ghosts (faceGhostGlobalNumbers).");
			if (a_FT && (a_FT->rows() != a_FF->rows() || a_FT->cols() != a_TF->rows() + cellGhostGlobalNumbers.Count * cbs))
				Utils::FatalError("fhhos4::Solver: on several processes, A_FT (" + size(*a_FT) + ") has the rows of the faces of the process (those of A_FF, " + size(*a_FF) + "), and the columns of the cells of the process (the rows of A_TF, " + size(*a_TF) + ") then of its " + to_string(cellGhostGlobalNumbers.Count) + " ghost cells (cellGhostGlobalNumbers).");
			CheckBlockDiagonal(*a_TT, cbs, to_string(cbs) + " DoFs per cell");
			CheckTriangles(*a_TT, "A_TT", !symmetric, symmetric ? "SetupSym()" : "SetupNonSym()");
			CheckTriangles(*a_FF, "A_FF", true, "on several processes, the setup");
		});
		Vector cellOne, faceOne;
		DenseMatrix cellFunctions, faceFunctions;
		NearNullSpace cellVectors = MapNearNullSpace(cellNearNullSpace);
		NearNullSpace faceVectors = MapNearNullSpace(faceNearNullSpace);
		if (_impl->ReduceNearNullSpace(*this, cellVectors, faceVectors, a_TF->rows(), a_FF->rows(), cellOne, faceOne))
		{
			CollectiveCheck(comm, [&]() { tie(cellFunctions, faceFunctions) = _impl->NearNullSpaceBeyondConstants(*this, cellVectors, faceVectors); });
			cellOne = Vector::Ones(a_TF->rows() / cbs);
			faceOne = Vector::Ones(a_FF->rows() / fbs);
		}
		checks.Stop();
		// The faces of the process and its ghosts (collective, checks the ghosts on all the processes)
		IndexMap owners(comm, a_FF->rows() / fbs);
		faces = make_shared<const IndexMap>(IndexMap::InOrder(owners, vector<GlobalNumber>(faceGhostGlobalNumbers.Numbers, faceGhostGlobalNumbers.Numbers + faceGhostGlobalNumbers.Count)));
		// Non-symmetric: A_FT on the rows of all the faces of the process's cells (those of other processes fetched from
		// them) and the columns of these cells, what the condensation of these cells and their aggregation read (collective,
		// checks the ghost cells on all the processes)
		SparseMatrix localA_FT;
		if (!symmetric)
		{
			IndexMap cellOwners(comm, a_TF->rows() / cbs);
			auto cells = make_shared<const IndexMap>(IndexMap::InOrder(cellOwners, vector<GlobalNumber>(cellGhostGlobalNumbers.Numbers, cellGhostGlobalNumbers.Numbers + cellGhostGlobalNumbers.Count)));
			localA_FT = DistributedMatrix::FromLocalColumns(make_shared<const IndexMap>(owners), cells, *a_FT, fbs, cbs).RowsWithGhosts(*faces, cellOwners);
		}
		_impl->SetupDistributed(*this, *a_TT, *a_TF, std::move(localA_FT), *a_FF, faces, cellOne, faceOne, std::move(cellFunctions), std::move(faceFunctions));
	}

	Result Solver::SolveCondensed(detail::ConstVectorView b, detail::VectorView x)
	{
		_impl->CheckSetUp("Solve");
		CallScope scope(*this, _impl->Comm, _impl->SharingProcesses, 2); // the iterations from Verbosity 2
		CollectiveCheck(_impl->Comm, [&]()
		{
			_impl->CheckVectorSize(b.Size, "b");
			_impl->CheckVectorSize(x.Size, "x");
		});
		auto start = chrono::steady_clock::now();
		SolveTimes::Current.Reset();

		Result result;
		// The vectors of the Krylov method copied by the threads (Parallel::Copy()): their pages on the NUMA nodes of the
		// threads that read them
		Vector rhs;
		Parallel::Copy(rhs, Eigen::Map<const Vector>(b.Data, b.Size));
		if (_impl->Singular)
		{
			// The right-hand side projected onto the image of A (orthogonal to its kernel)
			double norm = Parallel::Norm(rhs);
			double component = SingularSolver::Project(rhs, _impl->Multigrid->Kernel());
			if (Verbosity >= 1 && _impl->Comm.IsRoot() && component > 1e-10 * norm)
				cout << "fhhos4: the right-hand side is not in the image of the singular matrix: its component along the kernel removed (relative size " << component / norm << ")" << endl;
		}
		Eigen::Map<Vector> callerX(x.Data, x.Size);
		if (Parallel::Norm(rhs) == 0)
		{
			callerX.setZero();
			result.Converged = true;
			return result;
		}

		Vector solution;
		Parallel::Copy(solution, callerX);
		bool xEquals0 = _impl->Comm.All((solution.array() == 0).all()); // skips the products by the initial guess, as the program does
		IterativeSolver* solver = _impl->ActiveSolver();
		solver->Tolerance = Tolerance;
		solver->MaxIterations = MaxIterations;
		SolveTimes::Scope krylov(SolveTimes::Krylov, 0);
		solver->Solve(rhs, solution, xEquals0);
		krylov.Stop();
		Parallel::Copy(callerX, solution);

		result.Iterations = solver->IterationCount;
		result.RelativeResidual = solver->LastIterationResult.NormalizedResidualNorm;
		result.Converged = result.RelativeResidual < Tolerance;
		if (Verbosity >= 1 && _impl->Comm.IsRoot())
		{
			double total = Seconds(start);
			cout << "fhhos4: " << result.Iterations << " iterations, relative residual " << scientific << setprecision(2) << result.RelativeResidual << (result.Converged ? "" : " (not converged)") << ", " << defaultfloat << setprecision(6) << total << " s" << endl; // the residual as in the iterations
			if (Verbosity >= 3)
			{
				vector<string> names(begin(SolveTimes::Names), end(SolveTimes::Names));
				string& krylovName = names[SolveTimes::Krylov];
				krylovName = _impl->Krylov == fhhos4::Krylov::None ? "Iterations outside the cycles" : krylovName + (_impl->Krylov == fhhos4::Krylov::FCG ? " (FCG)" : " (GCR)");
				PrintTimes(names, SolveTimes::Current, total, _impl->Multigrid->NumberOfLevels(), _impl->IsDistributed());
			}
		}
		return result;
	}

	Result Solver::SolveUncondensed(detail::ConstVectorView b_T, detail::ConstVectorView b_F, detail::VectorView x_T, detail::VectorView x_F)
	{
		_impl->CheckSetUp("Solve");
		CallScope scope(*this, _impl->Comm, _impl->SharingProcesses);
		CollectiveCheck(_impl->Comm, [&]()
		{
			_impl->CheckCellVectorSize(b_T.Size, "b_T");
			_impl->CheckCellVectorSize(x_T.Size, "x_T");
			_impl->CheckVectorSize(b_F.Size, "b_F");
			_impl->CheckVectorSize(x_F.Size, "x_F");
		});

		return _impl->WithCondensation([&](const auto& condensation)
		{
			Vector invA_TT_b_T = condensation.SolveCells(Eigen::Map<const Vector>(b_T.Data, b_T.Size));
			Vector b = condensation.CondensedRHS(Eigen::Map<const Vector>(b_F.Data, b_F.Size), invA_TT_b_T);
			Result result = SolveCondensed({ b.data(), b.size() }, x_F);
			Eigen::Map<Vector>(x_T.Data, x_T.Size) = condensation.CellUnknowns(invA_TT_b_T, Eigen::Map<const Vector>(x_F.Data, x_F.Size));
			return result;
		});
	}

	void Solver::CondenseRHSView(detail::ConstVectorView b_T, detail::ConstVectorView b_F, detail::VectorView b)
	{
		_impl->CheckSetUp("CondenseRHS");
		CallScope scope(*this, _impl->Comm, _impl->SharingProcesses);
		CollectiveCheck(_impl->Comm, [&]()
		{
			_impl->CheckCellVectorSize(b_T.Size, "b_T");
			_impl->CheckVectorSize(b_F.Size, "b_F");
			_impl->CheckVectorSize(b.Size, "b");
		});
		Eigen::Map<Vector>(b.Data, b.Size) = _impl->WithCondensation([&](const auto& condensation)
		{
			return condensation.CondensedRHS(Eigen::Map<const Vector>(b_F.Data, b_F.Size), condensation.SolveCells(Eigen::Map<const Vector>(b_T.Data, b_T.Size)));
		});
	}

	void Solver::SolveCellUnknownsView(detail::ConstVectorView b_T, detail::ConstVectorView x_F, detail::VectorView x_T)
	{
		_impl->CheckSetUp("SolveCellUnknowns");
		CallScope scope(*this, _impl->Comm, _impl->SharingProcesses);
		CollectiveCheck(_impl->Comm, [&]()
		{
			_impl->CheckCellVectorSize(b_T.Size, "b_T");
			_impl->CheckVectorSize(x_F.Size, "x_F");
			_impl->CheckCellVectorSize(x_T.Size, "x_T");
		});
		Eigen::Map<Vector>(x_T.Data, x_T.Size) = _impl->WithCondensation([&](const auto& condensation)
		{
			return condensation.CellUnknowns(condensation.SolveCells(Eigen::Map<const Vector>(b_T.Data, b_T.Size)), Eigen::Map<const Vector>(x_F.Data, x_F.Size));
		});
	}

	void Solver::ApplyCondensedMatrixView(detail::ConstVectorView x, detail::VectorView y)
	{
		_impl->CheckSetUp("ApplyCondensedMatrix");
		CallScope scope(*this, _impl->Comm, _impl->SharingProcesses);
		CollectiveCheck(_impl->Comm, [&]()
		{
			_impl->CheckVectorSize(x.Size, "x");
			_impl->CheckVectorSize(y.Size, "y");
		});
		Eigen::Map<const Vector> callerX(x.Data, x.Size);
		Eigen::Map<Vector> callerY(y.Data, y.Size);
		if (_impl->IsDistributed())
			callerY = _impl->DistributedA * Vector(callerX);
		else
			callerY = _impl->A * callerX; // in a temporary: x and y may be the same vector
	}

	CSRView Solver::CondensedMatrixView() const
	{
		_impl->CheckSetUp("CondensedMatrix");
		if (_impl->IsDistributed())
			Utils::FatalError("fhhos4::Solver::CondensedMatrix(): not available on several processes.");
		const SparseMatrix& A = _impl->A;
		return CSRView(A.rows(), A.cols(), A.outerIndexPtr(), A.innerIndexPtr(), A.valuePtr());
	}

	bool Solver::IsSetUp() const
	{
		return _impl->IsSetUp;
	}

	int Solver::CellBlockSize() const
	{
		CallScope scope(0, 0);
		return BlockSizes(*this).first;
	}

	int Solver::FaceBlockSize() const
	{
		CallScope scope(0, 0);
		return BlockSizes(*this).second;
	}

	int Solver::NumberOfLevels() const
	{
		_impl->CheckSetUp("NumberOfLevels");
		return _impl->Multigrid->NumberOfLevels();
	}

	//------------------------------------------------------------------------------------------------------------------//
	//                            Helpers: the blocks from the monolithic matrix (copies)                             //
	//------------------------------------------------------------------------------------------------------------------//

	namespace detail
	{
		struct CSRMatrix::Impl
		{
			SparseMatrix Matrix;
		};

		CSRMatrix::CSRMatrix() = default;
		CSRMatrix::CSRMatrix(unique_ptr<Impl> impl)
			: _impl(std::move(impl))
		{}
		CSRMatrix::~CSRMatrix() = default;
		CSRMatrix::CSRMatrix(CSRMatrix&&) noexcept = default;
		CSRMatrix& CSRMatrix::operator=(CSRMatrix&&) noexcept = default;

		CSRView CSRMatrix::View() const&
		{
			if (!_impl)
				return CSRView();
			const SparseMatrix& M = _impl->Matrix;
			return CSRView(M.rows(), M.cols(), M.outerIndexPtr(), M.innerIndexPtr(), M.valuePtr());
		}

		struct IndexArray::Impl
		{
			vector<std::int64_t> Numbers;
		};

		IndexArray::IndexArray() = default;
		IndexArray::IndexArray(unique_ptr<Impl> impl)
			: _impl(std::move(impl))
		{}
		IndexArray::~IndexArray() = default;
		IndexArray::IndexArray(IndexArray&&) noexcept = default;
		IndexArray& IndexArray::operator=(IndexArray&&) noexcept = default;

		GhostGlobalNumbers IndexArray::View() const&
		{
			if (!_impl)
				return GhostGlobalNumbers();
			return GhostGlobalNumbers(_impl->Numbers.size(), _impl->Numbers.data());
		}
	}

	namespace
	{
		CSRMatrix Own(SparseMatrix&& M)
		{
			auto impl = make_unique<CSRMatrix::Impl>();
			impl->Matrix = std::move(M);
			impl->Matrix.makeCompressed();
			return CSRMatrix(std::move(impl));
		}

		// The lists: Count >= 0, Offsets[0] = 0 and non-decreasing, the DoFs in [0, n). Returns their number of DoFs.
		template <typename Index>
		BigNumber CheckDoFLists(const DoFLists<Index>& lists, std::int64_t n, const string& name)
		{
			string error = "fhhos4: the DoF lists of the " + name + " (" + to_string(lists.Count) + ")";
			if (lists.Count < 0)
				Utils::FatalError(error + ": negative Count.");
			if (lists.Count == 0)
				return 0;
			if (!lists.Offsets)
				Utils::FatalError(error + " have no Offsets.");
			if (lists.Offsets[0] != 0)
				Utils::FatalError(error + ": Offsets[0] = " + to_string(lists.Offsets[0]) + " (0 expected).");
			for (std::int64_t i = 0; i < lists.Count; ++i)
			{
				if (lists.Offsets[i + 1] < lists.Offsets[i])
					Utils::FatalError(error + ": the Offsets decrease at " + to_string(i) + ".");
			}
			std::int64_t nDoFs = lists.Offsets[lists.Count];
			if (nDoFs > 0 && !lists.DoFs)
				Utils::FatalError(error + " have no DoFs.");
			if (nDoFs > numeric_limits<SparseMatrixIndex>::max())
				Utils::FatalError(error + " have too many DoFs (" + to_string(nDoFs) + ") for the index type of the library (compile fhhos4 with -DENABLE_64BIT_INDEX=ON).");
			std::int64_t firstInvalid = nDoFs;
			#pragma omp parallel for reduction(min:firstInvalid) schedule(static)
			for (std::int64_t p = 0; p < nDoFs; ++p)
			{
				if (lists.DoFs[p] < 0 || lists.DoFs[p] >= n)
					firstInvalid = min(firstInvalid, p);
			}
			if (firstInvalid < nDoFs)
				Utils::FatalError(error + ": the DoF " + to_string(lists.DoFs[firstInvalid]) + " (DoFs[" + to_string(firstInvalid) + "]) is outside [0, " + to_string(n) + ").");
			return nDoFs;
		}

		// The DoFs of the monolithic matrix: of a cell, of a face, or of none
		enum class DoFKind : uint8_t { None, Cell, Face };

		// The rows of M whose numbers in M are rows[0..nRows), in this order, restricted to the columns of the kind
		// columnKind, renumbered by their positions in their lists. lower: only the columns whose position is <= that of
		// the row (the lower triangular part of a diagonal block). M: after CheckCSR().
		template <typename RowPointer, typename Column, typename Index>
		SparseMatrix ExtractBlock(const BasicCSRView<RowPointer, Column>& M, const Index* rows, BigNumber nRows, const vector<SparseMatrixIndex>& position, const vector<DoFKind>& kind, DoFKind columnKind, BigNumber nCols, bool lower)
		{
			ThreadLocal<vector<pair<SparseMatrixIndex, double>>> rowsOfThreads;
			return SparseMatrixOps::BuildByRows(nRows, nCols, 1, [&](BigNumber firstRow, BigNumber lastRow, SparseMatrixOps::RowChunk& chunk)
			{
				vector<pair<SparseMatrixIndex, double>>& row = rowsOfThreads.Local();
				for (BigNumber i = firstRow; i < lastRow; ++i)
				{
					std::int64_t g = rows[i];
					row.clear();
					for (std::int64_t p = M.RowPointers[g]; p < (std::int64_t)M.RowPointers[g + 1]; ++p)
					{
						std::int64_t col = M.ColumnIndices[p];
						if (kind[col] == columnKind && (!lower || position[col] <= (SparseMatrixIndex)i))
							row.push_back({ position[col], M.Values[p] });
					}
					auto byColumn = [](const pair<SparseMatrixIndex, double>& x, const pair<SparseMatrixIndex, double>& y) { return x.first < y.first; };
					if (!is_sorted(row.begin(), row.end(), byColumn)) // the lists don't follow the numbering of M
						sort(row.begin(), row.end(), byColumn);
					for (const pair<SparseMatrixIndex, double>& coeff : row)
						chunk.Add(coeff.first, coeff.second);
					chunk.EndRow();
				}
			});
		}

		template <typename RowPointer, typename Column, typename Index>
		detail::HybridBlocks ExtractBlocks(const BasicCSRView<RowPointer, Column>& M, const DoFLists<Index>& cells, const DoFLists<Index>& faces, bool symmetric)
		{
			CallScope scope(0, 0);
			if (M.Rows != M.Cols)
				Utils::FatalError("fhhos4: the monolithic matrix M (" + to_string(M.Rows) + " x " + to_string(M.Cols) + ") must be square.");
			CheckCSR(M, "M");
			BigNumber nT = CheckDoFLists(cells, M.Rows, "cells");
			BigNumber nF = CheckDoFLists(faces, M.Rows, "faces");

			// The position of each DoF of M in the cells (resp. faces) DoFs: in the order of the lists
			vector<SparseMatrixIndex> position(M.Rows, -1);
			vector<DoFKind> kind(M.Rows, DoFKind::None);
			for (auto [lists, nDoFs, k] : { tuple{ &cells, nT, DoFKind::Cell }, { &faces, nF, DoFKind::Face } })
			{
				for (BigNumber p = 0; p < nDoFs; ++p)
				{
					std::int64_t g = lists->DoFs[p];
					if (kind[g] != DoFKind::None)
						Utils::FatalError("fhhos4: the DoF " + to_string(g) + " of the monolithic matrix is in two lists (of the cells or faces).");
					kind[g] = k;
					position[g] = p;
				}
			}

			detail::HybridBlocks blocks;
			blocks.A_TT = Own(ExtractBlock(M, cells.DoFs, nT, position, kind, DoFKind::Cell, nT, symmetric));
			blocks.A_TF = Own(ExtractBlock(M, cells.DoFs, nT, position, kind, DoFKind::Face, nF, false));
			if (!symmetric)
				blocks.A_FT = Own(ExtractBlock(M, faces.DoFs, nF, position, kind, DoFKind::Cell, nT, false));
			blocks.A_FF = Own(ExtractBlock(M, faces.DoFs, nF, position, kind, DoFKind::Face, nF, symmetric));
			return blocks;
		}

		detail::IndexArray OwnNumbers(vector<GlobalNumber>&& numbers)
		{
			auto impl = make_unique<detail::IndexArray::Impl>();
			impl->Numbers = std::move(numbers);
			return detail::IndexArray(std::move(impl));
		}

		// The parts of a block of MergeOffDiag() in the CSR format, with the same rows, and OffdColumns >= 0, strictly
		// increasing
		template <typename Index, typename Global>
		void CheckTwoParts(const detail::TwoPartBlock<Index, Global>& A, const string& name, const string& function)
		{
			CheckCSR(A.Diag, name + "_diag");
			CheckCSR(A.Offd, name + "_offd");
			if (A.Diag.Rows != A.Offd.Rows)
				Utils::FatalError(function + ": " + name + "_diag and " + name + "_offd have " + to_string(A.Diag.Rows) + " and " + to_string(A.Offd.Rows) + " rows: the parts of the same rows.");
			if (A.Offd.Cols > 0 && !A.OffdColumns)
				Utils::FatalError(function + ": " + name + "_offdColumns is null, but " + name + "_offd has " + to_string(A.Offd.Cols) + " columns.");
			for (std::int64_t j = 0; j < A.Offd.Cols; ++j)
			{
				if (A.OffdColumns[j] < 0 || (j > 0 && A.OffdColumns[j] <= A.OffdColumns[j - 1]))
					Utils::FatalError(function + ": " + name + "_offdColumns, the global numbers of the columns of " + name + "_offd, must be >= 0 and strictly increasing: " + name + "_offdColumns[" + to_string(j) + "] = " + to_string(A.OffdColumns[j]) + ".");
			}
		}

		// The ghosts of the blocks (sorted, no repetition): the entities e of the global numbers g of their off-diagonal
		// columns, g = e * blockSize + k. Their columns increasing: the entities are too.
		template <typename Index, typename Global>
		vector<GlobalNumber> GhostEntities(initializer_list<const detail::TwoPartBlock<Index, Global>*> blocks, int blockSize)
		{
			vector<GlobalNumber> ghosts;
			for (const detail::TwoPartBlock<Index, Global>* A : blocks)
			{
				vector<GlobalNumber> entities, merged;
				for (std::int64_t j = 0; j < A->Offd.Cols; ++j)
				{
					GlobalNumber e = A->OffdColumns[j] / blockSize;
					if (entities.empty() || entities.back() != e)
						entities.push_back(e);
				}
				set_union(ghosts.begin(), ghosts.end(), entities.begin(), entities.end(), back_inserter(merged));
				ghosts = std::move(merged);
			}
			return ghosts;
		}

		// The block with its local columns: those of Diag, then the DoFs of the ghosts (sorted). The rows stay sorted:
		// Diag's columns come first, and Offd's map to increasing local columns.
		template <typename Index, typename Global>
		SparseMatrix Merge(const detail::TwoPartBlock<Index, Global>& A, const vector<GlobalNumber>& ghosts, int blockSize, const string& name, const string& function)
		{
			std::int64_t nCols = A.Diag.Cols + (std::int64_t)ghosts.size() * blockSize, nnz = A.Diag.NonZeros() + A.Offd.NonZeros();
			if (nCols > numeric_limits<SparseMatrixIndex>::max() || nnz > numeric_limits<SparseMatrixIndex>::max())
				Utils::FatalError(function + ": " + name + " has too many columns or non-zeros (" + to_string(nnz) + ") for the index type of the library (compile fhhos4 with -DENABLE_64BIT_INDEX=ON).");
			vector<SparseMatrixIndex> localColumn(A.Offd.Cols);
			for (std::int64_t j = 0; j < A.Offd.Cols; ++j)
			{
				GlobalNumber g = A.OffdColumns[j];
				BigNumber ghost = lower_bound(ghosts.begin(), ghosts.end(), g / blockSize) - ghosts.begin();
				localColumn[j] = (SparseMatrixIndex)(A.Diag.Cols + ghost * blockSize + g % blockSize);
			}
			SparseMatrix M(A.Diag.Rows, nCols);
			M.resizeNonZeros(nnz);
			SparseMatrixIndex* rowPointers = M.outerIndexPtr();
			SparseMatrixIndex* columns = M.innerIndexPtr();
			double* values = M.valuePtr();
			#pragma omp parallel for schedule(static)
			for (BigNumber i = 0; i <= (BigNumber)A.Diag.Rows; ++i)
				rowPointers[i] = (SparseMatrixIndex)(A.Diag.Rows > 0 ? A.Diag.RowPointers[i] + A.Offd.RowPointers[i] : 0); // no rows: the arrays may be null
			#pragma omp parallel for schedule(static)
			for (BigNumber i = 0; i < (BigNumber)A.Diag.Rows; ++i)
			{
				std::int64_t p = rowPointers[i];
				for (std::int64_t q = A.Diag.RowPointers[i]; q < (std::int64_t)A.Diag.RowPointers[i + 1]; ++q, ++p)
				{
					columns[p] = (SparseMatrixIndex)A.Diag.ColumnIndices[q];
					values[p] = A.Diag.Values[q];
				}
				for (std::int64_t q = A.Offd.RowPointers[i]; q < (std::int64_t)A.Offd.RowPointers[i + 1]; ++q, ++p)
				{
					columns[p] = localColumn[A.Offd.ColumnIndices[q]];
					values[p] = A.Offd.Values[q];
				}
			}
			return M;
		}

		void CheckVectorSize(std::int64_t size, std::int64_t expected, const string& vector, const string& of)
		{
			if (size != expected)
				Utils::FatalError("fhhos4: the vector " + vector + " has " + to_string(size) + " rows, expected " + to_string(expected) + " (" + of + ").");
		}
	}

	namespace detail
	{
		template <typename RowPointer, typename Column, typename Index>
		HybridBlocks ExtractBlocksSym(const BasicCSRView<RowPointer, Column>& M, const DoFLists<Index>& cells, const DoFLists<Index>& faces)
		{
			return ExtractBlocks(M, cells, faces, true);
		}

		template <typename RowPointer, typename Column, typename Index>
		HybridBlocks ExtractBlocksNonSym(const BasicCSRView<RowPointer, Column>& M, const DoFLists<Index>& cells, const DoFLists<Index>& faces)
		{
			return ExtractBlocks(M, cells, faces, false);
		}

		template <typename Index, typename Global>
		DistributedBlocks MergeOffDiag(const TwoPartBlock<Index, Global>& A_TF, const TwoPartBlock<Index, Global>* A_FT, const TwoPartBlock<Index, Global>& A_FF, int faceBlockSize, int cellBlockSize)
		{
			CallScope scope(0, 0);
			string function = "fhhos4::MergeOffDiag()";
			int fbs = faceBlockSize, cbs = cellBlockSize;
			if (fbs < 1 || (A_FT && cbs < 1))
				Utils::FatalError(function + ": the block sizes must be >= 1, got " + to_string(fbs) + (A_FT ? " and " + to_string(cbs) : "") + ".");
			CheckTwoParts(A_TF, "A_TF", function);
			CheckTwoParts(A_FF, "A_FF", function);
			if (A_FT)
				CheckTwoParts(*A_FT, "A_FT", function);
			auto size = [](const BasicCSRView<Index, Index>& M) { return to_string(M.Rows) + " x " + to_string(M.Cols); };
			if (A_FF.Diag.Rows != A_FF.Diag.Cols || A_FF.Diag.Rows % fbs != 0 || A_TF.Diag.Cols != A_FF.Diag.Cols)
				Utils::FatalError(function + ": A_FF_diag (" + size(A_FF.Diag) + ") has the rows and columns of the faces of the process (" + to_string(fbs) + " DoFs per face), and A_TF_diag (" + size(A_TF.Diag) + ") the same columns.");
			if (A_FT && (A_FT->Diag.Rows != A_FF.Diag.Rows || A_FT->Diag.Cols != A_TF.Diag.Rows || A_TF.Diag.Rows % cbs != 0))
				Utils::FatalError(function + ": A_FT_diag (" + size(A_FT->Diag) + ") has the rows of the faces of the process (those of A_FF_diag, " + size(A_FF.Diag) + "), and the columns of its cells (the rows of A_TF_diag, " + size(A_TF.Diag) + ", " + to_string(cbs) + " DoFs per cell).");

			DistributedBlocks blocks;
			vector<GlobalNumber> faceGhosts = GhostEntities({ &A_TF, &A_FF }, fbs);
			blocks.A_TF = Own(Merge(A_TF, faceGhosts, fbs, "A_TF", function));
			blocks.A_FF = Own(Merge(A_FF, faceGhosts, fbs, "A_FF", function));
			blocks.FaceGhostGlobalNumbers = OwnNumbers(std::move(faceGhosts));
			if (A_FT)
			{
				vector<GlobalNumber> cellGhosts = GhostEntities({ A_FT }, cbs);
				blocks.A_FT = Own(Merge(*A_FT, cellGhosts, cbs, "A_FT", function));
				blocks.CellGhostGlobalNumbers = OwnNumbers(std::move(cellGhosts));
			}
			return blocks;
		}

		template <typename RowPointer, typename Column>
		CSRMatrix ToCSR(const BasicCSRView<RowPointer, Column>& M)
		{
			CallScope scope(0, 0);
			CheckCSR(M, "M");
			SparseMatrix copy(M.Rows, M.Cols);
			BigNumber nnz = M.NonZeros();
			copy.resizeNonZeros(nnz);
			SparseMatrixIndex* rowPointers = copy.outerIndexPtr();
			SparseMatrixIndex* columns = copy.innerIndexPtr();
			double* values = copy.valuePtr();
			#pragma omp parallel for schedule(static)
			for (BigNumber i = 0; i <= (BigNumber)M.Rows; ++i)
				rowPointers[i] = M.RowPointers[i];
			#pragma omp parallel for schedule(static)
			for (BigNumber p = 0; p < nnz; ++p)
			{
				columns[p] = M.ColumnIndices[p];
				values[p] = M.Values[p];
			}
			return Own(std::move(copy));
		}

		template <typename Index>
		CSRMatrix Transpose(const BasicCSRView<Index, Index>& M)
		{
			CallScope scope(0, 0);
			CheckCSR(M, "M");
			Eigen::Map<const Eigen::SparseMatrix<double, Eigen::RowMajor, Index>> arrays(M.Rows, M.Cols, M.NonZeros(), M.RowPointers, M.ColumnIndices, M.Values);
			return Own(SparseMatrixOps::Transpose(arrays));
		}

		template <typename Index>
		void SplitVector(ConstVectorView x, const DoFLists<Index>& cells, const DoFLists<Index>& faces, VectorView x_T, VectorView x_F)
		{
			CallScope scope(0, 0);
			BigNumber nT = CheckDoFLists(cells, x.Size, "cells");
			BigNumber nF = CheckDoFLists(faces, x.Size, "faces");
			CheckVectorSize(x_T.Size, nT, "x_T", "the DoFs of the cells");
			CheckVectorSize(x_F.Size, nF, "x_F", "the DoFs of the faces");
			#pragma omp parallel for schedule(static)
			for (BigNumber p = 0; p < nT; ++p)
				x_T.Data[p] = x.Data[cells.DoFs[p]];
			#pragma omp parallel for schedule(static)
			for (BigNumber p = 0; p < nF; ++p)
				x_F.Data[p] = x.Data[faces.DoFs[p]];
		}

		template <typename Index>
		void JoinVector(ConstVectorView x_T, ConstVectorView x_F, const DoFLists<Index>& cells, const DoFLists<Index>& faces, VectorView x)
		{
			CallScope scope(0, 0);
			BigNumber nT = CheckDoFLists(cells, x.Size, "cells");
			BigNumber nF = CheckDoFLists(faces, x.Size, "faces");
			CheckVectorSize(x_T.Size, nT, "x_T", "the DoFs of the cells");
			CheckVectorSize(x_F.Size, nF, "x_F", "the DoFs of the faces");
			#pragma omp parallel for schedule(static)
			for (BigNumber p = 0; p < nT; ++p)
				x.Data[cells.DoFs[p]] = x_T.Data[p];
			#pragma omp parallel for schedule(static)
			for (BigNumber p = 0; p < nF; ++p)
				x.Data[faces.DoFs[p]] = x_F.Data[p];
		}
	}

	// The index types of the helpers: std::int32_t or std::int64_t for each array
#define FHHOS4_INSTANTIATE_EXTRACTION(RowPointer, Column, Index) \
	template detail::HybridBlocks detail::ExtractBlocksSym<RowPointer, Column, Index>(const BasicCSRView<RowPointer, Column>&, const DoFLists<Index>&, const DoFLists<Index>&); \
	template detail::HybridBlocks detail::ExtractBlocksNonSym<RowPointer, Column, Index>(const BasicCSRView<RowPointer, Column>&, const DoFLists<Index>&, const DoFLists<Index>&);
#define FHHOS4_INSTANTIATE_CSR(RowPointer, Column) \
	template CSRMatrix detail::ToCSR<RowPointer, Column>(const BasicCSRView<RowPointer, Column>&); \
	FHHOS4_INSTANTIATE_EXTRACTION(RowPointer, Column, std::int32_t) \
	FHHOS4_INSTANTIATE_EXTRACTION(RowPointer, Column, std::int64_t)

	FHHOS4_INSTANTIATE_CSR(std::int32_t, std::int32_t)
	FHHOS4_INSTANTIATE_CSR(std::int32_t, std::int64_t)
	FHHOS4_INSTANTIATE_CSR(std::int64_t, std::int32_t)
	FHHOS4_INSTANTIATE_CSR(std::int64_t, std::int64_t)

#define FHHOS4_INSTANTIATE_MERGE(Index, Global) \
	template detail::DistributedBlocks detail::MergeOffDiag<Index, Global>(const detail::TwoPartBlock<Index, Global>&, const detail::TwoPartBlock<Index, Global>*, const detail::TwoPartBlock<Index, Global>&, int, int);

	FHHOS4_INSTANTIATE_MERGE(std::int32_t, std::int32_t)
	FHHOS4_INSTANTIATE_MERGE(std::int32_t, std::int64_t)
	FHHOS4_INSTANTIATE_MERGE(std::int64_t, std::int32_t)
	FHHOS4_INSTANTIATE_MERGE(std::int64_t, std::int64_t)

	template CSRMatrix detail::Transpose<std::int32_t>(const BasicCSRView<std::int32_t, std::int32_t>&);
	template CSRMatrix detail::Transpose<std::int64_t>(const BasicCSRView<std::int64_t, std::int64_t>&);
	template void detail::SplitVector<std::int32_t>(detail::ConstVectorView, const DoFLists<std::int32_t>&, const DoFLists<std::int32_t>&, detail::VectorView, detail::VectorView);
	template void detail::SplitVector<std::int64_t>(detail::ConstVectorView, const DoFLists<std::int64_t>&, const DoFLists<std::int64_t>&, detail::VectorView, detail::VectorView);
	template void detail::JoinVector<std::int32_t>(detail::ConstVectorView, detail::ConstVectorView, const DoFLists<std::int32_t>&, const DoFLists<std::int32_t>&, detail::VectorView);
	template void detail::JoinVector<std::int64_t>(detail::ConstVectorView, detail::ConstVectorView, const DoFLists<std::int64_t>&, const DoFLists<std::int64_t>&, detail::VectorView);
}
