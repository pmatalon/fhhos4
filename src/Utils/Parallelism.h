#pragma once
#include <cassert>
#include <cstdlib>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef __linux__
#include <sched.h>
#include <fstream>
#include <set>
#include <string>
#endif
#include "NonZeroCoefficients.h"
using namespace std;

// The parallel loops are OpenMP loops:
//
//     #pragma omp parallel for
//     for (Element<Dim>* e : mesh->Elements)
//         ...
//
// Without OpenMP (ENABLE_OPENMP=OFF), the pragmas are ignored and the loops are executed sequentially.
// A parallel loop nested in another one is executed sequentially by the calling thread (OpenMP default).
namespace Parallelism
{
	// The alignment of the objects that different threads write at the same time (ThreadLocal's values, the chunks of
	// SparseMatrixOps::BuildByRows()), so that they don't share a cache line: a thread writing in a line invalidates it
	// in the other cores, which then fetch it again at their next access (false sharing). Two lines of 64 bytes (x86-64,
	// most ARM): the adjacent-line prefetchers fetch lines by pairs; one line of 128 bytes on Apple's M and IBM's POWER.
	// The standard's std::hardware_destructive_interference_size (C++17) isn't used: 64 with GCC on x86-64 (one line),
	// and its value follows the compiler's tuning flags (GCC warns when a header uses it, -Winterference-size).
	inline constexpr size_t AlignmentAgainstFalseSharing = 128;

	// Number of physical cores among the CPUs the calling thread may run on (its affinity: e.g. those of the job, of the
	// MPI process), each core counted once whatever its number of hardware threads (hyper-threading): the number of
	// distinct sets of CPUs sharing a core (thread_siblings_list, in /sys on Linux, whatever the numbering of the cores
	// and packages). 0 if unknown: on other systems, if /sys can't be read, or beyond 1024 CPUs (CPU_SETSIZE).
	inline int PhysicalCores()
	{
#ifdef __linux__
		static const int cores = []()
		{
			cpu_set_t cpus;
			if (sched_getaffinity(0, sizeof(cpus), &cpus) != 0)
				return 0;
			set<string> siblingSets;
			for (int cpu = 0; cpu < CPU_SETSIZE; cpu++)
			{
				if (!CPU_ISSET(cpu, &cpus))
					continue;
				ifstream file("/sys/devices/system/cpu/cpu" + to_string(cpu) + "/topology/thread_siblings_list");
				string siblings;
				if (!getline(file, siblings) || siblings.empty())
					return 0;
				siblingSets.insert(siblings);
			}
			return (int)siblingSets.size();
		}();
		return cores;
#else
		return 0;
#endif
	}

	// The automatic number of threads of the solvers, from the OpenMP setting openMPThreads (omp_get_max_threads():
	// OMP_NUM_THREADS if set, otherwise the number of CPUs of the affinity): at most one thread per physical core,
	// without hyper-threading, unless the user set OpenMP's number of threads (OMP_NUM_THREADS) or its binding
	// (OMP_PROC_BIND, OMP_PLACES: the calling thread is then pinned to its place, whose CPUs aren't the process's).
	// The hyperthreads slow the solvers down (memory-bound), whereas they speed up the assembly (compute-bound):
	// PERFORMANCE.md.
	// sharingProcesses: the processes (MPI) that run on the same CPUs (see SharingProcesses()), among which the cores are
	// divided.
	inline int WithoutHyperThreads(int openMPThreads, int sharingProcesses)
	{
#ifdef _OPENMP
		if (getenv("OMP_NUM_THREADS") || omp_get_proc_bind() != omp_proc_bind_false)
			return openMPThreads;
#endif
		int cores = PhysicalCores();
		if (cores > 0 && sharingProcesses > 1)
			cores = max(1, cores / sharingProcesses);
		return cores > 0 ? min(openMPThreads, cores) : openMPThreads;
	}

	// The number of processes of the program (MPI) that run on the same CPUs as this one: those of the node whose
	// affinity is the same (all of them if mpiexec doesn't bind the processes to cores; 1 if it binds them to distinct
	// cores). Set by the MPI initialization of the program (MPIEnvironment); 1 by default.
	inline int& SharingProcesses()
	{
		static int n = 1;
		return n;
	}

	inline int WithoutHyperThreads(int openMPThreads)
	{
		return WithoutHyperThreads(openMPThreads, SharingProcesses());
	}

	// The number of threads given to SetNThreads() (0: automatic)
	inline int& RequestedNThreads()
	{
		static int nThreads = 0;
		return nThreads;
	}

	// Sets the number of threads of the parallel loops (and of Eigen's internal parallelism).
	// 0: back to the automatic default, the OpenMP default (OMP_NUM_THREADS if set, all the logical CPUs otherwise), and
	// in the solvers (SolverThreads) at most one thread per physical core.
	inline void SetNThreads(int nThreads)
	{
		RequestedNThreads() = nThreads;
#ifdef _OPENMP
		static const int defaultNThreads = omp_get_max_threads(); // initialized at the first call, before any change
		omp_set_num_threads(nThreads > 0 ? nThreads : defaultNThreads);
#endif
	}

	// The number of threads of the solvers given by the program's -solver-threads (0: none given)
	inline int& RequestedSolverNThreads()
	{
		static int nThreads = 0;
		return nThreads;
	}

	// While in scope (or until End()): the number of threads of the solvers, RequestedSolverNThreads() if given, otherwise
	// WithoutHyperThreads() unless a number of threads was given to SetNThreads() (-threads), which then applies to the
	// solvers too
	class SolverThreads
	{
	private:
		int _savedNThreads = 0;
	public:
		SolverThreads()
		{
#ifdef _OPENMP
			int nThreads = omp_get_max_threads();
			int solverNThreads = RequestedSolverNThreads() > 0 ? RequestedSolverNThreads()
			                     : RequestedNThreads() > 0 ? nThreads : WithoutHyperThreads(nThreads);
			if (solverNThreads != nThreads)
			{
				_savedNThreads = nThreads;
				omp_set_num_threads(solverNThreads);
			}
#endif
		}

		// Back to the number of threads before
		void End()
		{
#ifdef _OPENMP
			if (_savedNThreads > 0)
				omp_set_num_threads(_savedNThreads);
#endif
			_savedNThreads = 0;
		}

		~SolverThreads()
		{
			End();
		}

		SolverThreads(const SolverThreads&) = delete;
		SolverThreads& operator=(const SolverThreads&) = delete;
	};

	// Number of threads that would execute a parallel loop started by the calling thread
	inline int NThreads()
	{
#ifdef _OPENMP
		if (omp_get_active_level() >= omp_get_max_active_levels()) // nested: executed by the calling thread only
			return 1;
		return omp_get_max_threads();
#else
		return 1;
#endif
	}

	// Number of the calling thread in the current parallel loop (0 outside a parallel loop)
	inline int ThreadNumber()
	{
#ifdef _OPENMP
		return omp_get_thread_num();
#else
		return 0;
#endif
	}

	// Number of threads of the current parallel region (1 outside a parallel region)
	inline int TeamSize()
	{
#ifdef _OPENMP
		return omp_get_num_threads();
#else
		return 1;
#endif
	}

	// Iterations [begin, end) of the chunk c when n iterations are split into nChunks contiguous chunks, in order
	inline pair<BigNumber, BigNumber> Chunk(BigNumber n, BigNumber c, BigNumber nChunks)
	{
		// n * c in 64 bits: in 32-bit indices, it overflows on many chunks (3.6M rows on 768 chunks)
		return { (BigNumber)((int64_t)n * c / nChunks), (BigNumber)((int64_t)n * (c + 1) / nChunks) };
	}

	// Iterations [begin, end) of the calling thread when n iterations are split into contiguous chunks, one per thread of
	// the current parallel region, in thread order ([0, n) outside a parallel region)
	inline pair<BigNumber, BigNumber> ThreadChunk(BigNumber n)
	{
		return Chunk(n, ThreadNumber(), TeamSize());
	}

	// Max number of iterations processed by one thread in a parallel loop of n iterations (static schedule)
	inline BigNumber ChunkSize(BigNumber n)
	{
		BigNumber nThreads = NThreads();
		return (n + nThreads - 1) / nThreads;
	}
}

// The allocator of UninitializedVector: the elements that resize() adds are default-initialized, i.e. not written for
// a trivial type (std::allocator writes zeros), the other constructions as std::allocator's
template <class T>
struct UninitializedAllocator : std::allocator<T>
{
	template <class U>
	struct rebind { using other = UninitializedAllocator<U>; };

	UninitializedAllocator() = default;
	template <class U>
	UninitializedAllocator(const UninitializedAllocator<U>&) noexcept {}

	template <class U>
	void construct(U* p) noexcept(std::is_nothrow_default_constructible_v<U>) { ::new ((void*)p) U; }
	template <class U, class... Args>
	void construct(U* p, Args&&... args) { ::new ((void*)p) U(std::forward<Args>(args)...); }
};

// A vector whose resize() leaves the new elements (of a trivial type) unwritten, for the large arrays computed by a
// parallel loop: their memory is first written by the threads together. A large allocation is fresh memory (glibc maps
// the blocks above 32 MB afresh each time), whose first write costs a page fault per 4 KB: ~4.5 times faster on 8
// threads than on the calling thread alone, as a vector<T>(n) or assign(n, value) does it (PERFORMANCE.md).
template <class T>
using UninitializedVector = vector<T, UninitializedAllocator<T>>;

// v: n values value, written in parallel
template <class T>
void ParallelAssign(UninitializedVector<T>& v, size_t n, T value)
{
	v.resize(n);
	#pragma omp parallel for if (n > 20000)
	for (size_t i = 0; i < n; i++)
		v[i] = value;
}

// One value of T per thread, to accumulate results in a parallel loop without synchronization:
//
//     ThreadLocal<vector<Element<Dim>*>> selected;
//     #pragma omp parallel for schedule(static)
//     for (Element<Dim>* e : mesh->Elements)
//         if (...)
//             selected.Local().push_back(e);
//     for (vector<Element<Dim>*>& list : selected) // in thread order
//         ...
//
// With schedule(static), each thread processes one contiguous chunk of iterations, and the chunks follow the
// thread order: the results, taken in thread order, follow the iteration order.
// Must be constructed outside the parallel loop.
template <class T>
class ThreadLocal
{
private:
	// Each value on cache lines of its own: the threads write their values (e.g. the end of a vector at each push_back)
	struct alignas(Parallelism::AlignmentAgainstFalseSharing) Padded
	{
		T Value;
	};
	vector<Padded> _values;
public:
	// Each value is constructed with the arguments args, by its thread, in parallel: the threads' values (e.g. arrays of
	// the size of a matrix) are written together, not one after the other by the calling thread, and first by the thread
	// that uses them (their pages on its NUMA node)
	template <class... Args>
	explicit ThreadLocal(const Args&... args)
	{
		int nThreads = Parallelism::NThreads();
		_values.resize(nThreads);
		if constexpr (sizeof...(Args) > 0)
		{
			#pragma omp parallel for schedule(static, 1) num_threads(nThreads)
			for (int i = 0; i < nThreads; i++)
				_values[i].Value = T(args...);
		}
	}

	ThreadLocal(const ThreadLocal&) = delete;
	ThreadLocal& operator=(const ThreadLocal&) = delete;

	// Value of the calling thread
	T& Local()
	{
		int threadNumber = Parallelism::ThreadNumber();
		assert(threadNumber < (int)_values.size());
		return _values[threadNumber].Value;
	}

	// Value of the thread number thread
	T& operator[](int thread)
	{
		return _values[thread].Value;
	}

	// The values, in thread order
	struct Iterator
	{
		typename vector<Padded>::iterator Position;
		T& operator*() const { return Position->Value; }
		Iterator& operator++() { ++Position; return *this; }
		bool operator!=(const Iterator& other) const { return Position != other.Position; }
	};
	Iterator begin() { return Iterator{ _values.begin() }; }
	Iterator end()   { return Iterator{ _values.end() }; }
};

// Non-zero coefficients of a sparse matrix, added in a parallel loop:
//
//     ThreadLocalCoeffs coeffs(mesh->Elements.size(), nnzPerElement);
//     #pragma omp parallel for
//     for (Element<Dim>* e : mesh->Elements)
//         coeffs.Local().Add(i, j, value);
//     coeffs.Fill(M);
class ThreadLocalCoeffs : public ThreadLocal<NonZeroCoefficients>
{
public:
	// nIterations, nnzPerIteration: to reserve the memory of each thread
	ThreadLocalCoeffs(BigNumber nIterations = 0, BigNumber nnzPerIteration = 0) :
		ThreadLocal<NonZeroCoefficients>(Parallelism::ChunkSize(nIterations) * nnzPerIteration)
	{}

	// Concatenation of the coefficients of all threads, in thread order
	NonZeroCoefficients Merge()
	{
		BigNumber size = 0;
		for (NonZeroCoefficients& coeffs : *this)
			size += coeffs.Size();
		NonZeroCoefficients global(size);
		for (NonZeroCoefficients& coeffs : *this)
			global.Add(coeffs);
		return global;
	}

	void Fill(SparseMatrix& m)
	{
		Merge().Fill(m);
	}
};
