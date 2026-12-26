#pragma once
#include <limits>
#include "../Solver.h"
using namespace std;

// The rows of a distributed matrix gathered on the root of a group of consecutive processes, in the global numbering
// (the rows of GlobalColumns(), MUMPS's input) and in rank order, so that they don't depend on the order in which the
// messages arrive; factorized there; each right-hand side gathered there, solved, and the solution scattered to the
// owners of its rows. Every step is collective.
// - All the processes in one group: the coarse solve of the reproducible modes on several processes (ADR-0024), in
//   place of MUMPS, whose solutions vary from run to run there: the whole matrix on the process 0, factorized there by
//   the solver's own code, the one of one process (Eigen's). A serial step, which doesn't scale to many processes
//   (ADR-0021: MUMPS by default).
// - Several groups: MUMPS on their roots only (MUMPSSolver), fewer processes than the matrix's.
class GatheredOnRoot
{
private:
	const Communicator& _group;
	vector<int> _rows; // of each process of the group, on its root

public:
	// group: consecutive processes of A's communicator, this one among them. On the root of group, factorizeRows(rows,
	// firstRow): the rows [firstRow, firstRow + rows.rows()) of A, those of the group, with their global columns. Its
	// errors raised on all the processes of A. Collective on A's communicator.
	template <class FactorizeRows>
	GatheredOnRoot(const DistributedMatrix& A, const Communicator& group, FactorizeRows factorizeRows)
		: _group(group)
	{
		GlobalColumnsMatrix rows = A.GlobalColumns();
		vector<GlobalNumber> rowNonZeros(rows.rows());
		for (BigNumber i = 0; i < rows.rows(); i++)
			rowNonZeros[i] = rows.outerIndexPtr()[i + 1] - rows.outerIndexPtr()[i];
		const GlobalNumber* columns = rows.innerIndexPtr();
		vector<GlobalNumber> allRowNonZeros = _group.GatherV(rowNonZeros, 0, &_rows);
		vector<GlobalNumber> allColumns = _group.GatherV(vector<GlobalNumber>(columns, columns + rows.nonZeros()));
		vector<double> allValues = _group.GatherV(vector<double>(rows.valuePtr(), rows.valuePtr() + rows.nonZeros()));
		GlobalNumber firstRow = A.RowMap->Begin * A.RowBlockSize; // on the root, the first row of the group
		CollectiveCheck(A.Comm(), [&]()
		{
			if (!_group.IsRoot())
				return;
			BigNumber nRows = allRowNonZeros.size();
			vector<GlobalNumber> rowPointers(nRows + 1, 0);
			for (BigNumber i = 0; i < nRows; i++)
				rowPointers[i + 1] = rowPointers[i] + allRowNonZeros[i];
			factorizeRows(Eigen::Map<const GlobalColumnsMatrix>(nRows, A.GlobalRows(), allValues.size(), rowPointers.data(), allColumns.data(), allValues.data()), firstRow);
		});
	}

	// All the processes in one group. factorize(M): M, the whole matrix, on the process 0 only; its errors raised on all
	// the processes.
	template <class Factorize>
	GatheredOnRoot(const DistributedMatrix& A, Factorize factorize)
		: GatheredOnRoot(A, A.Comm(), [&](const Eigen::Map<const GlobalColumnsMatrix>& rows, GlobalNumber)
		{
			GlobalNumber n = rows.rows();
			if (n > numeric_limits<SparseMatrixIndex>::max() || (GlobalNumber)rows.nonZeros() > numeric_limits<SparseMatrixIndex>::max())
				Utils::FatalError("The coarse matrix gathered on the process 0 (" + to_string(n) + " rows, " + to_string(rows.nonZeros()) + " non-zeros) exceeds the index type: compile fhhos4 with -DENABLE_64BIT_INDEX=ON.");
			vector<SparseMatrixIndex> rowPointers(rows.outerIndexPtr(), rows.outerIndexPtr() + n + 1);
			vector<SparseMatrixIndex> columnIndices(rows.innerIndexPtr(), rows.innerIndexPtr() + rows.nonZeros());
			SparseMatrix M = Eigen::Map<const SparseMatrix>(n, n, rows.nonZeros(), rowPointers.data(), columnIndices.data(), rows.valuePtr());
			factorize(M);
		})
	{
	}

	// b: the rows of the process; solve(rows): on the root of the group, the solution on the rows of the group
	template <class Solve>
	Vector SolveWith(const Vector& b, Solve solve) const
	{
		vector<double> all = _group.GatherV(vector<double>(b.data(), b.data() + b.rows()));
		if (_group.IsRoot())
		{
			Vector x = solve(Eigen::Map<const Vector>(all.data(), all.size()));
			all.assign(x.data(), x.data() + x.rows());
		}
		vector<double> local = _group.ScatterV(all, _rows, b.rows());
		return Eigen::Map<const Vector>(local.data(), local.size());
	}
};
