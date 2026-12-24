#pragma once
// Temporary wall-clock profiling of code regions, per multigrid level (no sampling profiler in WSL2).
// Not part of the build: include it in the files to instrument, then revert them, e.g.
//
//     #include "../../../../scripts/perf/Prof.h"   // path relative to the instrumented file
//     ProfLevel = this->Number;                     // level to which the next timings are attributed
//     PROF_START(build);
//     mesh.Build();
//     PROF_STOP(build, "mesh.Build");
//
// The times are accumulated per region and level, and printed at exit, sorted by total (wall-clock seconds), with the
// minor page faults of the region (first writes of fresh memory): those of the process ("faults") and of the calling
// thread ("master"). In a parallel loop, the calling thread takes its share of the faults (1/threads); beyond it, the
// region writes fresh memory sequentially (e.g. a vector<T>(n) zero-filled by the calling thread).
// PROF_STOP_AT(id, name, level): PROF_STOP with the level set first; ProfScope{"name"}: a region until the end of the
// scope.
// Only time regions executed by one thread at a time (not inside a parallel loop).
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <sys/resource.h>

inline int ProfLevel = 0;

inline std::map<std::string, std::map<int, double>>& ProfRegistry()
{
	// Never destroyed: read by the atexit handler, which runs after the destruction of the function-local statics
	static auto* registry = new std::map<std::string, std::map<int, double>>();
	return *registry;
}

// Minor page faults of the process (first touches of fresh memory), per region
inline long ProfFaults() { rusage u; getrusage(RUSAGE_SELF, &u); return u.ru_minflt; }
inline long ProfThreadFaults() { rusage u; getrusage(RUSAGE_THREAD, &u); return u.ru_minflt; }
inline std::map<std::string, long>& ProfThreadFaultRegistry()
{
	static auto* registry = new std::map<std::string, long>();
	return *registry;
}
inline std::map<std::string, long>& ProfFaultRegistry()
{
	static auto* registry = new std::map<std::string, long>();
	return *registry;
}
struct ProfStartPoint { std::chrono::steady_clock::time_point T; long F; long FT = ProfThreadFaults(); };

inline void ProfAdd(const std::string& name, ProfStartPoint start)
{
	ProfRegistry()[name][ProfLevel] += std::chrono::duration<double>(std::chrono::steady_clock::now() - start.T).count();
	ProfFaultRegistry()[name] += ProfFaults() - start.F;
	ProfThreadFaultRegistry()[name] += ProfThreadFaults() - start.FT;
}

#define PROF_START(id) ProfStartPoint _prof_start_##id{ std::chrono::steady_clock::now(), ProfFaults() }
#define PROF_STOP(id, name) ProfAdd(name, _prof_start_##id)
#define PROF_STOP_AT(id, name, lvl) do { ProfLevel = (lvl); PROF_STOP(id, name); } while (0)

inline void ProfPrint()
{
	// On several processes (MPICH's PMI_RANK), rank 0's alone: the tables of all would interleave in the output
	if (const char* rank = std::getenv("PMI_RANK"); rank && std::string(rank) != "0")
		return;
	int nLevels = 0;
	std::vector<std::pair<std::string, double>> totals;
	for (auto& [name, perLevel] : ProfRegistry())
	{
		double total = 0;
		for (auto& [level, seconds] : perLevel)
		{
			total += seconds;
			nLevels = std::max(nLevels, level + 1);
		}
		totals.push_back({ name, total });
	}
	std::sort(totals.begin(), totals.end(), [](auto& a, auto& b) { return a.second > b.second; });

	std::cout << "---- PROFILE (wall-clock seconds) ----" << std::endl;
	std::cout << std::left << std::setw(48) << "region" << std::right << std::setw(9) << "total" << std::setw(10) << "faults" << std::setw(10) << "master";
	for (int l = 0; l < nLevels; l++)
		std::cout << std::setw(8) << ("L" + std::to_string(l));
	std::cout << std::endl;
	for (auto& [name, total] : totals)
	{
		std::cout << std::left << std::setw(48) << name << std::right << std::fixed << std::setprecision(3) << std::setw(9) << total << std::setw(10) << ProfFaultRegistry()[name] << std::setw(10) << ProfThreadFaultRegistry()[name];
		auto& perLevel = ProfRegistry()[name];
		for (int l = 0; l < nLevels; l++)
			std::cout << std::setw(8) << (perLevel.count(l) ? perLevel[l] : 0.0);
		std::cout << std::endl;
	}
}

inline int _profPrintAtExit = (std::atexit([] { ProfPrint(); }), 0);

// RAII: adds the time from its construction to its destruction (after the destructors of the later locals)
struct ProfScope
{
	std::string Name;
	ProfStartPoint Start{ std::chrono::steady_clock::now(), ProfFaults() };
	~ProfScope() { ProfAdd(Name, Start); }
};

// The NUMA node of the pages of arrays (move_pages() without moving: a query), to find the arrays that a parallel loop
// reads from another node than its thread's:
//     PROF_NUMA("A values", A.valuePtr(), A.nonZeros() * sizeof(double)); // registers the array (once per name and address)
//     ProfNumaReport();                                                    // prints the registered arrays, then forgets them
// Each line: the array, its MB, its pages per node, then, for 16 slices of equal size (those of the static split of
// its rows among 16 threads; 2 per thread on 8, half a thread's on 32), the node holding most of the slice's pages and
// their share (%): "1:98", 98% on node 1; "-": no page written. Then the node of each OpenMP thread (where it runs at
// the report). Arrays under FHHOS4_NUMA_MIN_MB (default 4) are skipped; rank 0 only (MPICH's PMI_RANK).
#include <cerrno>
#include <cstdint>
#include <sstream>
#include <sys/syscall.h>
#include <unistd.h>
#include <omp.h>

struct ProfNumaArray { std::string Name; const void* Data; size_t Bytes; };
inline std::vector<ProfNumaArray>& ProfNumaArrays()
{
	static auto* arrays = new std::vector<ProfNumaArray>();
	return *arrays;
}

inline void ProfNumaRegister(const std::string& name, const void* data, size_t bytes)
{
	static const double minMB = std::getenv("FHHOS4_NUMA_MIN_MB") ? std::atof(std::getenv("FHHOS4_NUMA_MIN_MB")) : 4;
	if (!data || bytes < minMB * 1e6)
		return;
	for (const ProfNumaArray& a : ProfNumaArrays())
		if (a.Name == name && a.Data == data)
			return;
	ProfNumaArrays().push_back({ name, data, bytes });
}
#define PROF_NUMA(name, data, bytes) ProfNumaRegister(name, data, bytes)

inline void ProfNumaReport()
{
	if (const char* rank = std::getenv("PMI_RANK"); rank && std::string(rank) != "0")
		return ProfNumaArrays().clear();
	const uintptr_t page = (uintptr_t)sysconf(_SC_PAGESIZE);
	const int slices = 16;
	std::cout << "---- NUMA (pages per node; per 1/" << slices << " of each array: majority node:%) ----" << std::endl;
	for (const ProfNumaArray& a : ProfNumaArrays())
	{
		uintptr_t first = (uintptr_t)a.Data & ~(page - 1);
		size_t n = ((uintptr_t)a.Data + a.Bytes - first + page - 1) / page;
		std::vector<void*> pages(n);
		std::vector<int> status(n, -ENOENT);
		for (size_t p = 0; p < n; p++)
			pages[p] = (void*)(first + p * page);
		if (syscall(SYS_move_pages, 0, (unsigned long)n, pages.data(), nullptr, status.data(), 0) != 0)
		{
			std::cout << a.Name << ": move_pages failed (errno " << errno << ")" << std::endl;
			continue;
		}
		std::map<int, size_t> total;
		for (int s : status)
			total[s < 0 ? -1 : s]++;
		std::ostringstream line;
		line << std::left << std::setw(44) << a.Name << std::right << std::setw(8) << std::fixed << std::setprecision(1) << a.Bytes / 1e6 << " MB ";
		for (auto& [node, count] : total)
			line << (node < 0 ? std::string("absent") : "n" + std::to_string(node)) << "=" << count << " ";
		line << "|";
		for (int k = 0; k < slices; k++)
		{
			std::map<int, size_t> count;
			size_t begin = n * k / slices, end = n * (k + 1) / slices, written = 0;
			for (size_t p = begin; p < end; p++)
				if (status[p] >= 0)
				{
					count[status[p]]++;
					written++;
				}
			if (written == 0)
			{
				line << " -";
				continue;
			}
			auto best = std::max_element(count.begin(), count.end(), [](auto& x, auto& y) { return x.second < y.second; });
			line << " " << best->first << ":" << (100 * best->second / (end - begin));
		}
		std::cout << line.str() << std::endl;
	}
	std::vector<int> threadNode(omp_get_max_threads(), -1);
	#pragma omp parallel
	{
		unsigned cpu = 0, node = 0;
		if (syscall(SYS_getcpu, &cpu, &node, nullptr) == 0)
			threadNode[omp_get_thread_num()] = (int)node;
	}
	std::cout << "threads' nodes:";
	for (int node : threadNode)
		std::cout << " " << node;
	std::cout << std::endl;
	ProfNumaArrays().clear();
}
