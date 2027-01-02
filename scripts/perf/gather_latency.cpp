// The latency of the gathers to the process 0 on many processes (PERFORMANCE.md, 2026-12-31: the setup's first gather
// takes ~1.3 ms per process outside rank 0's node; hypothesis: the first message of each process to rank 0 opens their
// connection). Times, on rank 0 and the maximum over the processes: the first MPI_Gatherv of ROWS doubles per process
// against the next ones, the first MPI_Scatterv, the gather and scatter of each visit of the coarse levels on the
// process 0 (-redistribute-coarse-levels 1: the mean over VISITS), a reduction, then MPI_Comm_split_type by node and a
// gather in each node (the groups of the coarse solve on fewer processes). With bynodes, instead, the gathers in two hops
// of the switch (GatherOnRootByNodes, since 2027-01-01) on fresh connections: within each node onto its first process,
// then from those to rank 0; the first against the next ones, and the gather and scatter of each visit.
// Build: mpicxx -O2 gather_latency.cpp -o gather_latency. Run: mpiexec -n <P> ./gather_latency [ROWS, default 30] [bynodes]
#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

int main(int argc, char** argv)
{
	MPI_Init(&argc, &argv);
	int rank;
	int size;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &size);
	const int rows = argc > 1 ? atoi(argv[1]) : 30;
	const bool byNodes = argc > 2 && std::string(argv[2]) == "bynodes";
	const int visits = 100;
	std::vector<double> local(rows, rank);
	std::vector<double> all(rank == 0 ? static_cast<size_t>(rows) * size : 1);
	std::vector<int> counts(size, rows);
	std::vector<int> displacements(size);
	for (int p = 0; p < size; p++)
		displacements[p] = p * rows;

	// f on every process after a barrier, divided by repetitions; rank 0 prints its time and the maximum
	auto time = [&](const char* what, int repetitions, auto f)
	{
		MPI_Barrier(MPI_COMM_WORLD);
		double start = MPI_Wtime();
		for (int i = 0; i < repetitions; i++)
			f();
		double elapsed = (MPI_Wtime() - start) / repetitions;
		double maximum;
		MPI_Reduce(&elapsed, &maximum, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
		if (rank == 0)
			printf("%-36s rank 0 %10.6f s, max %10.6f s\n", what, elapsed, maximum);
	};
	auto gather = [&]() { MPI_Gatherv(local.data(), rows, MPI_DOUBLE, all.data(), counts.data(), displacements.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD); };
	auto scatter = [&]() { MPI_Scatterv(all.data(), counts.data(), displacements.data(), MPI_DOUBLE, local.data(), rows, MPI_DOUBLE, 0, MPI_COMM_WORLD); };

	if (rank == 0)
		printf("%d processes, %d rows per process%s\n", size, rows, byNodes ? ", in two hops" : "");
	if (!byNodes)
	{
		time("gather, the first", 1, gather);
		time("gather, the second", 1, gather);
		time("gather, the third", 1, gather);
		time("scatter, the first", 1, scatter);
		time("scatter, the second", 1, scatter);
		time("gather + scatter, per visit", visits, [&]() { gather(); scatter(); });
		double sum = 0;
		double one = 1;
		time("allreduce of one double", 1, [&]() { MPI_Allreduce(&one, &sum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD); });
	}

	MPI_Comm node;
	time("split by node", 1, [&]() { MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node); });
	int nodeSize;
	MPI_Comm_size(node, &nodeSize);
	std::vector<int> nodeCounts(nodeSize, rows);
	std::vector<int> nodeDisplacements(nodeSize);
	for (int p = 0; p < nodeSize; p++)
		nodeDisplacements[p] = p * rows;
	std::vector<double> nodeAll(static_cast<size_t>(rows) * nodeSize);
	auto nodeGather = [&]() { MPI_Gatherv(local.data(), rows, MPI_DOUBLE, nodeAll.data(), nodeCounts.data(), nodeDisplacements.data(), MPI_DOUBLE, 0, node); };
	time("gather in each node, the first", 1, nodeGather);
	time("gather in each node, the second", 1, nodeGather);
	if (byNodes)
	{
		// The second hop: the first process of each node (rank 0 the first of its node, and of them) to rank 0, the
		// values of its node
		int nodeRank;
		MPI_Comm_rank(node, &nodeRank);
		MPI_Comm roots = MPI_COMM_NULL;
		time("split: the nodes' first processes", 1, [&]() { MPI_Comm_split(MPI_COMM_WORLD, nodeRank == 0 ? 0 : MPI_UNDEFINED, rank, &roots); });
		int nodeValues = rows * nodeSize;
		int nRoots = 1;
		if (nodeRank == 0)
			MPI_Comm_size(roots, &nRoots);
		std::vector<int> rootCounts(nRoots);
		std::vector<int> rootDisplacements(nRoots);
		if (nodeRank == 0)
			MPI_Gather(&nodeValues, 1, MPI_INT, rootCounts.data(), 1, MPI_INT, 0, roots);
		for (int r = 1; r < nRoots; r++)
			rootDisplacements[r] = rootDisplacements[r - 1] + rootCounts[r - 1];
		auto rootsGather = [&]() { if (nodeRank == 0) MPI_Gatherv(nodeAll.data(), nodeValues, MPI_DOUBLE, all.data(), rootCounts.data(), rootDisplacements.data(), MPI_DOUBLE, 0, roots); };
		auto rootsScatter = [&]() { if (nodeRank == 0) MPI_Scatterv(all.data(), rootCounts.data(), rootDisplacements.data(), MPI_DOUBLE, nodeAll.data(), nodeValues, MPI_DOUBLE, 0, roots); };
		auto nodeScatter = [&]() { MPI_Scatterv(nodeAll.data(), nodeCounts.data(), nodeDisplacements.data(), MPI_DOUBLE, local.data(), rows, MPI_DOUBLE, 0, node); };
		if (rank == 0)
			printf("%d nodes\n", nRoots);
		time("second hop, the first", 1, rootsGather);
		time("second hop, the second", 1, rootsGather);
		time("two hops: gather + scatter per visit", visits, [&]() { nodeGather(); rootsGather(); rootsScatter(); nodeScatter(); });
		if (rank == 0) // the values of each process back in rank order, as in one hop
			for (int p = 0; p < size; p++)
				if (all[static_cast<size_t>(p) * rows] != p)
					printf("error: the values of process %d at %d\n", p, p * rows);
		if (nodeRank == 0)
			MPI_Comm_free(&roots);
	}
	MPI_Comm_free(&node);

	MPI_Finalize();
	return 0;
}
