#pragma once
#include <array>
#include <chrono>
#include <vector>

// The wall time of the phases of the setup and of the solve on each multigrid level (SetupTimes, SolveTimes below),
// printed by the library at Verbosity 3 (library/Solver.cpp). Accumulated by the thread that runs the phases (they are
// timed outside the parallel loops). A phase's time excludes the phases nested inside it (in a cycle, the coarser
// levels'); the time outside any phase is on no level.
template <int NPhases>
struct PhaseTimes
{
	std::chrono::steady_clock::time_point Start = std::chrono::steady_clock::now();
	std::vector<std::array<double, NPhases>> Seconds; // per level
	std::vector<long> Visits; // per level: the cycles on it (the solve; on the coarsest level, its solves)
	int RunningPhase = -1; // and its level; -1: none
	int RunningLevel = -1;
	std::chrono::steady_clock::time_point RunningSince;

	void Reset()
	{
		*this = PhaseTimes();
	}

	double SecondsSinceStart() const
	{
		return std::chrono::duration<double>(std::chrono::steady_clock::now() - Start).count();
	}

	void CountVisit(int level)
	{
		if (level >= (int)Visits.size())
			Visits.resize(level + 1);
		Visits[level]++;
	}

	// Adds the time of the running phase, then runs phase on level (-1: none)
	void SwitchTo(int phase, int level)
	{
		auto now = std::chrono::steady_clock::now();
		if (RunningPhase >= 0)
		{
			if (RunningLevel >= (int)Seconds.size())
				Seconds.resize(RunningLevel + 1);
			Seconds[RunningLevel][RunningPhase] += std::chrono::duration<double>(now - RunningSince).count();
		}
		RunningPhase = phase;
		RunningLevel = level;
		RunningSince = now;
	}

	// A phase on a level from its construction or Switch() to Stop() or its destruction, then the enclosing phase again
	class Scope
	{
	private:
		PhaseTimes& _times;
		int _level;
		int _enclosingPhase;
		int _enclosingLevel;
		bool _running = true;
	public:
		Scope(PhaseTimes& times, int phase, int level)
			: _times(times), _level(level), _enclosingPhase(times.RunningPhase), _enclosingLevel(times.RunningLevel)
		{
			_times.SwitchTo(phase, level);
		}

		Scope(const Scope&) = delete;

		void Switch(int phase)
		{
			_times.SwitchTo(phase, _level);
			_running = true;
		}

		void Stop()
		{
			if (_running)
				_times.SwitchTo(_enclosingPhase, _enclosingLevel);
			_running = false;
		}

		~Scope()
		{
			Stop();
		}
	};
};

// The setup. A level's phases build it and its transfer to the coarser level (the coarser operator included); the input
// checks and the static condensation are the finest level's, the factorization the coarsest's.
namespace SetupTimes
{
	enum Phase { InputChecks, Condensation, Aggregation, Prolongations, Restrictions, CoarseOperators, CycleMatrices, Smoothers, CoarseSolver, NPhases };

	inline constexpr const char* Names[NPhases] = { "Checks of the inputs", "Static condensation", "Aggregation", "Prolongations", "Restrictions",
	                                                "Coarse operators", "Cycle matrices (float, block CSR)", "Smoothers", "Factorization (coarsest level)" };

	inline thread_local PhaseTimes<NPhases> Current;

	struct Scope : PhaseTimes<NPhases>::Scope
	{
		Scope(Phase phase, int level)
			: PhaseTimes<NPhases>::Scope(Current, phase, level)
		{}
	};
}

// The solve. Smoothing: with the residuals the smoothers compute in their passes; Residuals: those computed apart, and the
// products by A. Krylov: the Krylov method's own work (outside the cycles), on the finest level. RestOfCycles: the
// vectors set to zero, the conversions of precision, the compatibility conditions.
namespace SolveTimes
{
	enum Phase { Smoothing, Residuals, Restrictions, Prolongations, KCycleKrylov, CoarseSolve, Krylov, RestOfCycles, NPhases };

	inline constexpr const char* Names[NPhases] = { "Smoothing", "Residuals", "Restrictions", "Prolongations", "Krylov iterations of the K-cycle",
	                                                "Coarse solve", "Krylov method", "Rest of the cycles" };

	inline thread_local PhaseTimes<NPhases> Current;

	struct Scope : PhaseTimes<NPhases>::Scope
	{
		Scope(Phase phase, int level)
			: PhaseTimes<NPhases>::Scope(Current, phase, level)
		{}
	};
}
