#pragma once
#include <limits>
#include <numeric>
#include "../Solver.h"
#include "GatheredOnRoot.h"
using namespace std;

#ifdef MUMPS_ENABLED
#include <dlfcn.h>
#include <dmumps_c.h>

// OpenBLAS on one thread while this object lives, if the client set OpenBLAS's threads (openblas_set_num_threads(), e.g.
// Code_Aster). In OpenBLAS's OpenMP build (from 0.3.34), such a count splits its products, while its parallel region
// follows OpenMP's count, which MUMPS sets to 1 (ICNTL(16)): the one thread waits forever for the parts of the others.
// Nothing is changed otherwise: openblas_set_num_threads() marks the count as set for good, and the client's own
// products with fewer OpenMP threads would then hang. The mark (blas_is_num_threads_set_explicitly) is exported but
// not in OpenBLAS's interface: without it (another BLAS, another version of OpenBLAS), nothing is done.
class OpenBLASOnOneThread
{
private:
	void (*_setNumThreads)(int) = nullptr;
	int _clientNumThreads = 0;

public:
	OpenBLASOnOneThread()
	{
		static const int* numThreadsSetExplicitly = static_cast<const int*>(dlsym(RTLD_DEFAULT, "blas_is_num_threads_set_explicitly"));
		static auto getNumThreads = reinterpret_cast<int (*)()>(dlsym(RTLD_DEFAULT, "openblas_get_num_threads"));
		static auto setNumThreads = reinterpret_cast<void (*)(int)>(dlsym(RTLD_DEFAULT, "openblas_set_num_threads"));
		if (!numThreadsSetExplicitly || !*numThreadsSetExplicitly || !getNumThreads || !setNumThreads || getNumThreads() <= 1)
			return;
		_clientNumThreads = getNumThreads();
		_setNumThreads = setNumThreads;
		_setNumThreads(1);
	}

	~OpenBLASOnOneThread()
	{
		if (_setNumThreads)
			_setNumThreads(_clientNumThreads);
	}

	OpenBLASOnOneThread(const OpenBLASOnOneThread&) = delete;
	OpenBLASOnOneThread& operator=(const OpenBLASOnOneThread&) = delete;
};

// MUMPS's sparse factorization (analysis and factorization in the setup, a solve per Solve()): LDL^T without pivoting
// of a symmetric positive definite matrix (SPD: MUMPS's SYM=1, from its lower triangle), LU otherwise (SYM=0). On
// several processes (the coarse solver of U-AMG), each process gives its rows of the matrix and of the right-hand side
// to MUMPS and gets back its rows of the solution. MUMPS runs on as few of them as keep at most MaxRowsPerProcess rows
// on each (MUMPSProcesses()): the processes are split into groups of consecutive ones, whose rows are gathered on the
// root of each group (GatheredOnRoot), and MUMPS runs on the roots only; on all of them if that takes them all.
class MUMPSSolver : public Solver
{
public:
	const bool SPD;
	// On several processes: the most rows of the matrix per process of MUMPS (0: MUMPS on all the processes). Its solve
	// is latency-bound: one process up to ~12k rows beat 2 to 4 on 4 nodes over TCP (PERFORMANCE.md, 2026-12-26).
	int MaxRowsPerProcess;

private:
	DMUMPS_STRUC_C _id = {};
	bool _initialized = false;
	Communicator _self; // the processes of a matrix that is not distributed: this one
	const Communicator* _comm = nullptr; // MUMPS's processes
	// MUMPS on fewer processes than the matrix's: the groups (0: none), the group of this process, the roots of the
	// groups (on the roots only), and the rows of the group gathered on its root
	int _nGroups = 0;
#ifdef MPI_ENABLED
	MPI_Comm _groupComm = MPI_COMM_NULL;
	MPI_Comm _rootsComm = MPI_COMM_NULL;
#endif
	unique_ptr<Communicator> _group;
	unique_ptr<Communicator> _roots;
	unique_ptr<GatheredOnRoot> _gathered;
	GlobalNumber _firstRow = 0;
	// The entries of the rows of the process (1-based global numbers; the lower triangle if SPD), read by the setup
	vector<MUMPS_INT> _irn, _jcn;
	vector<double> _a;
	// The rows of the process (1-based global numbers) and their right-hand side. MUMPS's arrays have at least one
	// element (a process may have no row).
	vector<MUMPS_INT> _rhsRows;
	vector<double> _rhs;
	// The solution as MUMPS distributes it: _nSolution rows, whose global numbers (1-based) MUMPS gives at the first
	// solve (fixed by the factorization). They go to their owners through _solutionMap: the rows of the process, then
	// as ghosts those of other processes, at _solutionPositions.
	MUMPS_INT _nSolution = 0;
	vector<double> _solution;
	vector<MUMPS_INT> _solutionRows;
	unique_ptr<IndexMap> _solutionMap;
	vector<BigNumber> _solutionPositions;

public:
	MUMPSSolver(bool spd, int maxRowsPerProcess) : Solver(), SPD(spd), MaxRowsPerProcess(maxRowsPerProcess) {}

	MUMPSSolver(const MUMPSSolver&) = delete; // MUMPS keeps pointers to the arrays
	MUMPSSolver& operator=(const MUMPSSolver&) = delete;

	void Serialize(ostream& os) const override
	{
		os << (SPD ? "LDL^T" : "LU") << " factorization (MUMPS";
		if (_nGroups > 0)
			os << " on " << _nGroups << " processes, each the root of a group of consecutive processes whose rows it gathers";
		os << ")";
	}

	void Setup(const SparseMatrix& A) override
	{
		Solver::Setup(A);
		Factorize(A, 0, A.rows(), _self);
	}

	// Collective
	void Setup(const DistributedMatrix& A) override
	{
		Release();
		int processes = MUMPSProcesses(A.GlobalRows(), A.Comm());
#ifdef MPI_ENABLED
		if (processes < A.Comm().Size())
			SetupOnGroupRoots(A, processes);
		else
#endif
			Factorize(A.GlobalColumns(), A.RowMap->Begin * A.RowBlockSize, A.GlobalRows(), A.Comm());
		this->Matrix = &A.Diag;
		this->Distributed = &A;
	}

	// b: the rows of the process. Collective.
	Vector Solve(const Vector& b) override
	{
		this->SolvingComputationalWork = 0;
		if (_gathered)
			return _gathered->SolveWith(b, [this](const Eigen::Map<const Vector>& rows) { return SolveRowsGivenToMUMPS(rows); });
		return SolveRowsGivenToMUMPS(b);
	}

	~MUMPSSolver()
	{
		Release();
	}

private:
	// The processes of MUMPS for a matrix of n rows on those of comm: ceil(n / MaxRowsPerProcess), at least 1, at most
	// all of them (all if MaxRowsPerProcess is 0). Collective: the same count on all the processes, even if a client set
	// MaxRowsPerProcess differently on some.
	int MUMPSProcesses(GlobalNumber n, const Communicator& comm) const
	{
		GlobalNumber processes = comm.Size();
		if (MaxRowsPerProcess > 0)
			processes = clamp<GlobalNumber>((n + MaxRowsPerProcess - 1) / MaxRowsPerProcess, 1, comm.Size());
		return (int)comm.Max(processes);
	}

#ifdef MPI_ENABLED
	// The processes of A in nGroups groups of consecutive ones, of nearly the same size, the rows of each group gathered
	// on its root (rows in rank order: the roots' rows are contiguous), MUMPS on the roots. Collective.
	void SetupOnGroupRoots(const DistributedMatrix& A, int nGroups)
	{
		const Communicator& comm = A.Comm();
		int group = (int)((BigNumber)comm.Rank() * nGroups / comm.Size());
		MPI_Comm_split(comm.Comm(), group, comm.Rank(), &_groupComm);
		_group = make_unique<Communicator>(_groupComm);
		MPI_Comm_split(comm.Comm(), _group->IsRoot() ? 0 : MPI_UNDEFINED, comm.Rank(), &_rootsComm);
		if (_rootsComm != MPI_COMM_NULL)
			_roots = make_unique<Communicator>(_rootsComm);
		_nGroups = nGroups;
		GlobalNumber n = A.GlobalRows();
		if (comm.IsRoot())
			Utils::Log() << "\tCoarse solver: MUMPS on " << nGroups << " of " << comm.Size() << " processes (" << n << " rows)" << endl;
		_gathered = make_unique<GatheredOnRoot>(A, *_group, [&](const Eigen::Map<const GlobalColumnsMatrix>& rows, GlobalNumber firstRow)
		{
			Factorize(rows, firstRow, n, *_roots);
		});
	}
#endif

	// b: the rows this process gives to MUMPS (_firstRow on). Collective on MUMPS's processes.
	Vector SolveRowsGivenToMUMPS(const Eigen::Ref<const Vector>& b)
	{
		BigNumber n = b.rows();
		copy(b.data(), b.data() + n, _rhs.begin());
		_id.job = 3;
		{
			OpenBLASOnOneThread openBLASOnOneThread;
			Run("the solve");
		}
		if (!_solutionMap)
		{
			vector<GlobalNumber> ghosts;
			for (MUMPS_INT p = 0; p < _nSolution; p++)
			{
				GlobalNumber row = _solutionRows[p] - 1;
				if (row < _firstRow || row >= _firstRow + n)
					ghosts.push_back(row);
			}
			_solutionMap = make_unique<IndexMap>(IndexMap(*_comm, n), std::move(ghosts));
			_solutionPositions.resize(_nSolution);
			for (MUMPS_INT p = 0; p < _nSolution; p++)
				_solutionPositions[p] = _solutionMap->Local(_solutionRows[p] - 1);
		}
		Vector x = Vector::Zero(_solutionMap->NLocal());
		for (MUMPS_INT p = 0; p < _nSolution; p++)
			x[_solutionPositions[p]] = _solution[p];
		_solutionMap->AddGhostsToOwners(x.data() + n, x.data(), 1);
		return x.head(n);
	}

	// The matrix of size n, of which the process has the rows [firstRow, firstRow + rows.rows()) (global columns), on the
	// processes of comm. Collective.
	template <class Matrix>
	void Factorize(const Matrix& rows, GlobalNumber firstRow, GlobalNumber n, const Communicator& comm)
	{
		if (n > numeric_limits<MUMPS_INT>::max())
			Utils::FatalError("MUMPS: " + to_string(n) + " rows, beyond its indices (MUMPS_INT, " + to_string(8 * sizeof(MUMPS_INT)) + " bits).");
		OpenBLASOnOneThread openBLASOnOneThread;
		Terminate();
		_comm = &comm;
		_firstRow = firstRow;
		_irn.clear();
		_jcn.clear();
		_a.clear();
		for (BigNumber i = 0; i < rows.rows(); i++)
		{
			for (typename Matrix::InnerIterator it(rows, i); it; ++it)
			{
				if (!SPD || it.col() <= firstRow + i)
				{
					_irn.push_back((MUMPS_INT)(firstRow + i + 1));
					_jcn.push_back((MUMPS_INT)(it.col() + 1));
					_a.push_back(it.value());
				}
			}
		}
		BigNumber nRows = rows.rows();
		_rhsRows.resize(max<BigNumber>(1, nRows));
		iota(_rhsRows.begin(), _rhsRows.end(), (MUMPS_INT)(firstRow + 1));
		_rhs.resize(max<BigNumber>(1, nRows));

		_id = {};
		_id.comm_fortran = comm.FortranHandle();
		_id.par = 1; // the host process factorizes too
		_id.sym = SPD ? 1 : 0;
		_id.job = -1;
		Run("the initialization");
		_initialized = true;
		_id.icntl[0] = -1; _id.icntl[1] = -1; _id.icntl[2] = -1; _id.icntl[3] = 0; // silent
		// ICNTL(16): MUMPS on one OpenMP thread. Its BLAS calls from several threads, each threaded again by the BLAS (e.g.
		// BLIS, which starts its threads at each call), oversubscribed the cores: 100x slower solves (PERFORMANCE.md)
		_id.icntl[15] = 1;
		_id.icntl[17] = 3;  // ICNTL(18): the entries given by each process
		_id.icntl[19] = 10; // ICNTL(20): the right-hand side given by each process
		_id.icntl[20] = 1;  // ICNTL(21): the solution left distributed
		_id.n = (MUMPS_INT)n;
		_id.nnz_loc = _a.size();
		_id.irn_loc = _irn.data();
		_id.jcn_loc = _jcn.data();
		_id.a_loc = _a.data();
		_id.job = 4; // analysis and factorization
		for (int attempt = 1; ; attempt++)
		{
			dmumps_c(&_id);
			// INFOG(1) = -9: MUMPS's estimate of its working space too small (e.g. MUMPS 5.7.3 on 3 processes): more space
			// (ICNTL(14), the percentage added to the estimate) and the factorization again, as MUMPS's guide says
			if (_id.infog[0] != -9 || attempt == 5)
				break;
			_id.icntl[13] = max(2 * _id.icntl[13], 40);
			_id.job = 2; // the factorization, on the same analysis
		}
		Check("the factorization");
		this->SetupComputationalWork = _id.rinfog[2] * 1e-6; // RINFOG(3): the flops of the elimination

		_nSolution = _id.info[22]; // INFO(23)
		_solution.resize(max<MUMPS_INT>(1, _nSolution));
		_solutionRows.resize(_solution.size());
		_id.sol_loc = _solution.data();
		_id.isol_loc = _solutionRows.data();
		_id.lsol_loc = _solution.size();
		_id.nrhs = 1;
		_id.nloc_rhs = (MUMPS_INT)nRows;
		_id.lrhs_loc = _rhs.size();
		_id.rhs_loc = _rhs.data();
		_id.irhs_loc = _rhsRows.data();
		_solutionMap.reset();
	}

	// One call of MUMPS (job set). Its errors (INFOG) are the same on all the processes.
	void Run(const string& what)
	{
		dmumps_c(&_id);
		Check(what);
	}

	void Check(const string& what) const
	{
		if (_id.infog[0] < 0)
			Utils::FatalError("MUMPS: " + what + " failed with INFOG(1) = " + to_string(_id.infog[0]) + ", INFOG(2) = " + to_string(_id.infog[1]) + " (see MUMPS's user guide).");
	}

	// Releases the instance of MUMPS (collective), unless MPI is finalized (e.g. at the exit of a Python program: the
	// memory goes with the process)
	void Terminate()
	{
		if (_initialized && !Communicator::Finalized())
		{
			_id.job = -2;
			dmumps_c(&_id);
		}
		_initialized = false;
	}

	// Releases MUMPS and the groups (collective)
	void Release()
	{
		Terminate();
		_gathered.reset();
		_roots.reset();
		_group.reset();
		_nGroups = 0;
#ifdef MPI_ENABLED
		if (!Communicator::Finalized())
		{
			if (_rootsComm != MPI_COMM_NULL)
				MPI_Comm_free(&_rootsComm);
			if (_groupComm != MPI_COMM_NULL)
				MPI_Comm_free(&_groupComm);
		}
#endif
	}
};

#else

// Compiled without MUMPS
class MUMPSSolver : public Solver
{
public:
	const bool SPD;
	int MaxRowsPerProcess;

	MUMPSSolver(bool spd, int maxRowsPerProcess) : Solver(), SPD(spd), MaxRowsPerProcess(maxRowsPerProcess)
	{
		Utils::FatalError("fhhos4 is compiled without MUMPS: reconfigure it with -DENABLE_MUMPS=ON (or ENABLE_MPI=ON), or choose another coarse solver.");
	}

	void Serialize(ostream& os) const override {}
	Vector Solve(const Vector& b) override { return b; }
};

#endif
