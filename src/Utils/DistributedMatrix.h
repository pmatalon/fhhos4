#pragma once
#include <memory>
#include "BlockSparseMatrix.h"
#include "IndexMap.h"
#include "SparseMatrixOps.h"
using namespace std;

// A sparse matrix distributed by rows over the processes (on several of them; on one, the solvers use the SparseMatrix
// itself). Each process holds the rows of the entities it owns in RowMap (blocks of RowBlockSize rows per entity),
// split into the columns of the entities it owns in ColMap (Diag) and those of its ghosts in ColMap (Offd, the columns
// in the order of the ghosts, by blocks of ColBlockSize). For a square operator (RowMap and ColMap with the same
// ownership), Diag is the square block of the process: the smoothers work on it; it may be stored by blocks apart (block
// CSR, U-AMG's Level::BlockOperator), Diag then empty (Cast()) and the products given the blocks (Multiply()).
// In precision T: double (DistributedMatrix), or float (mixed precision: the matrices of the cycle of U-AMG, see
// Multigrid::MixedPrecision), whose products are in float. The constructions are in double (they return a
// DistributedMatrix), then Cast<float>(), but AssembleFromLocalRows() (stored in T).
template <typename T>
class DistributedMatrixOf;
using DistributedMatrix = DistributedMatrixOf<double>;

template <typename T>
class DistributedMatrixOf
{
public:
	shared_ptr<const IndexMap> RowMap;
	shared_ptr<const IndexMap> ColMap;
	int RowBlockSize = 1;
	int ColBlockSize = 1;
	SparseMatrixOf<T> Diag;
	SparseMatrixOf<T> Offd;

private:
	// The transposes of Diag and Offd, for MultiplyTransposed() (SetupTransposed())
	SparseMatrixOf<T> _diagT;
	SparseMatrixOf<T> _offdT;

public:
	DistributedMatrixOf() {}

	const Communicator& Comm() const { return *RowMap->Comm; }
	BigNumber LocalRows() const { return Diag.rows(); }
	GlobalNumber GlobalRows() const { return RowMap->GlobalSize * RowBlockSize; }
	GlobalNumber GlobalCols() const { return ColMap->GlobalSize * ColBlockSize; }
	BigNumber LocalNonZeros() const { return Diag.nonZeros() + Offd.nonZeros(); }
	GlobalNumber GlobalNonZeros() const { return Comm().Sum((GlobalNumber)LocalNonZeros()); }

	// The matrix in precision U: Diag and Offd rounded, the maps shared (not the transposes: SetupTransposed()); withDiag
	// false: Diag left empty (stored by blocks apart)
	template <typename U>
	DistributedMatrixOf<U> Cast(bool withDiag = true) const
	{
		DistributedMatrixOf<U> M;
		M.RowMap = RowMap;
		M.ColMap = ColMap;
		M.RowBlockSize = RowBlockSize;
		M.ColBlockSize = ColBlockSize;
		if (withDiag)
			M.Diag = SparseMatrixOps::Cast<U>(Diag);
		M.Offd = SparseMatrixOps::Cast<U>(Offd);
		return M;
	}

	//-------------------------------------------------------------------//
	//                          Construction                             //
	//-------------------------------------------------------------------//

	// From the rows of the owned entities of rowMap, whose columns are global (in [0, colOwners.GlobalSize * colBlockSize),
	// sorted in each row): the ghosts of the column map are the entities of the columns not owned. Collective.
	static DistributedMatrix FromGlobalColumns(shared_ptr<const IndexMap> rowMap, const IndexMap& colOwners, const GlobalColumnsMatrix& rows, int rowBlockSize, int colBlockSize)
	{
		assert(rows.rows() == rowMap->NOwned * rowBlockSize);
		vector<GlobalNumber> ghosts = ColumnGhosts(rows, colOwners.Begin * colBlockSize, (colOwners.Begin + colOwners.NOwned) * colBlockSize, colBlockSize);
		auto colMap = make_shared<const IndexMap>(colOwners, std::move(ghosts));
		return FromGlobalColumns(rowMap, colMap, rows, rowBlockSize, colBlockSize);
	}

	// The entities (blocks of colBlockSize columns) of the columns of rows outside [first, end): each one once per thread
	// (sorted and unique in the list of each thread), the lists of the threads concatenated. One parallel pass.
	template <class Matrix>
	static vector<GlobalNumber> ColumnGhosts(const Matrix& rows, GlobalNumber first, GlobalNumber end, int colBlockSize)
	{
		ThreadLocal<vector<GlobalNumber>> ghostsTL;
		#pragma omp parallel
		{
			vector<GlobalNumber>& ghosts = ghostsTL.Local();
			#pragma omp for schedule(static)
			for (BigNumber i = 0; i < (BigNumber)rows.rows(); i++)
			{
				GlobalNumber previous = -1;
				for (typename Matrix::InnerIterator it(rows, i); it; ++it)
				{
					GlobalNumber col = it.col();
					if ((col < first || col >= end) && col / colBlockSize != previous)
					{
						previous = col / colBlockSize;
						ghosts.push_back(previous);
					}
				}
			}
			sort(ghosts.begin(), ghosts.end());
			ghosts.erase(unique(ghosts.begin(), ghosts.end()), ghosts.end());
		}
		vector<GlobalNumber> ghosts;
		for (vector<GlobalNumber>& g : ghostsTL)
			ghosts.insert(ghosts.end(), g.begin(), g.end());
		return ghosts;
	}

	// FromGlobalColumns(), with the column map given (its ghosts must contain the entities of the columns not owned)
	static DistributedMatrix FromGlobalColumns(shared_ptr<const IndexMap> rowMap, shared_ptr<const IndexMap> colMap, const GlobalColumnsMatrix& rows, int rowBlockSize, int colBlockSize)
	{
		DistributedMatrix M;
		M.RowMap = rowMap;
		M.ColMap = colMap;
		M.RowBlockSize = rowBlockSize;
		M.ColBlockSize = colBlockSize;
		int cbs = colBlockSize;
		const IndexMap& cm = *colMap;
		GlobalNumber first = cm.Begin * cbs, end = (cm.Begin + cm.NOwned) * cbs;
		auto local = [&](GlobalNumber col) -> BigNumber // local column: owned, or NOwned * cbs + ghost column
		{
			if (col >= first && col < end)
				return (BigNumber)(col - first);
			BigNumber l = cm.Local(col / cbs);
			if (l < 0)
				Utils::FatalError("DistributedMatrix: a column refers to an entity that is neither owned nor a ghost of the column map.");
			return l * cbs + (BigNumber)(col % cbs);
		};
		BigNumber nOwnedCols = cm.NOwned * cbs;
		M.Diag = SparseMatrixOps::BuildByRows(rows.rows(), nOwnedCols, 1, [&](BigNumber firstRow, BigNumber lastRow, SparseMatrixOps::RowChunk& chunk)
		{
			for (BigNumber i = firstRow; i < lastRow; ++i)
			{
				for (GlobalColumnsMatrix::InnerIterator it(rows, i); it; ++it)
					if (it.col() >= first && it.col() < end)
						chunk.Add((SparseMatrixIndex)(it.col() - first), it.value());
				chunk.EndRow();
			}
		});
		ThreadLocal<vector<pair<SparseMatrixIndex, double>>> rowsTL;
		M.Offd = SparseMatrixOps::BuildByRows(rows.rows(), cm.NGhosts() * cbs, 1, [&](BigNumber firstRow, BigNumber lastRow, SparseMatrixOps::RowChunk& chunk)
		{
			vector<pair<SparseMatrixIndex, double>>& row = rowsTL.Local();
			for (BigNumber i = firstRow; i < lastRow; ++i)
			{
				row.clear();
				for (GlobalColumnsMatrix::InnerIterator it(rows, i); it; ++it)
					if (it.col() < first || it.col() >= end)
						row.push_back({ (SparseMatrixIndex)(local(it.col()) - nOwnedCols), it.value() });
				// Sorted if the ghosts follow the global numbers (the maps of fhhos4)
				auto byColumn = [](const pair<SparseMatrixIndex, double>& x, const pair<SparseMatrixIndex, double>& y) { return x.first < y.first; };
				if (!is_sorted(row.begin(), row.end(), byColumn))
					sort(row.begin(), row.end(), byColumn);
				for (const auto& coeff : row)
					chunk.Add(coeff.first, coeff.second);
				chunk.EndRow();
			}
		});
		return M;
	}

	// From the local matrix of the rows of the owned entities (its first rowMap->NOwned * rowBlockSize rows, the others
	// ignored, e.g. those of ghosts), whose columns are local in colMap (owned, then ghosts): each row split into Diag and
	// Offd in its order, in one pass, in precision T (rounded)
	static DistributedMatrixOf FromLocalColumns(shared_ptr<const IndexMap> rowMap, shared_ptr<const IndexMap> colMap, const SparseMatrix& rows, int rowBlockSize, int colBlockSize)
	{
		assert(rows.rows() >= rowMap->NOwned * rowBlockSize && rows.cols() == colMap->NLocal() * colBlockSize);
		DistributedMatrixOf M;
		M.RowMap = rowMap;
		M.ColMap = colMap;
		M.RowBlockSize = rowBlockSize;
		M.ColBlockSize = colBlockSize;
		BigNumber nRows = rowMap->NOwned * rowBlockSize;
		SparseMatrixIndex nOwnedCols = (SparseMatrixIndex)(colMap->NOwned * colBlockSize);
		M.Diag.resize(nRows, nOwnedCols);
		M.Offd.resize(nRows, rows.cols() - nOwnedCols);
		SparseMatrixIndex* diagOuter = M.Diag.outerIndexPtr();
		SparseMatrixIndex* offdOuter = M.Offd.outerIndexPtr();
		#pragma omp parallel for schedule(dynamic, 1024)
		for (BigNumber i = 0; i < nRows; ++i)
		{
			SparseMatrixIndex nDiag = 0;
			SparseMatrixIndex nOffd = 0;
			for (SparseMatrix::InnerIterator it(rows, i); it; ++it)
				(it.col() < nOwnedCols ? nDiag : nOffd)++;
			diagOuter[i + 1] = nDiag;
			offdOuter[i + 1] = nOffd;
		}
		for (BigNumber i = 0; i < nRows; ++i)
		{
			diagOuter[i + 1] += diagOuter[i];
			offdOuter[i + 1] += offdOuter[i];
		}
		M.Diag.resizeNonZeros(diagOuter[nRows]);
		M.Offd.resizeNonZeros(offdOuter[nRows]);
		#pragma omp parallel for schedule(dynamic, 1024)
		for (BigNumber i = 0; i < nRows; ++i)
		{
			SparseMatrixIndex d = diagOuter[i];
			SparseMatrixIndex o = offdOuter[i];
			for (SparseMatrix::InnerIterator it(rows, i); it; ++it)
			{
				if (it.col() < nOwnedCols)
				{
					M.Diag.innerIndexPtr()[d] = it.col();
					M.Diag.valuePtr()[d++] = (T)it.value();
				}
				else
				{
					M.Offd.innerIndexPtr()[o] = it.col() - nOwnedCols;
					M.Offd.valuePtr()[o++] = (T)it.value();
				}
			}
		}
		return M;
	}

	// The local matrix [Diag Offd]: the columns local in ColMap (owned, then ghosts)
	SparseMatrix LocalColumns() const
	{
		BigNumber nDiag = Diag.cols();
		return SparseMatrixOps::BuildByRows(Diag.rows(), nDiag + Offd.cols(), 1, [&](BigNumber firstRow, BigNumber lastRow, SparseMatrixOps::RowChunk& chunk)
		{
			for (BigNumber i = firstRow; i < lastRow; ++i)
			{
				for (SparseMatrix::InnerIterator it(Diag, i); it; ++it)
					chunk.Add(it.col(), it.value());
				for (SparseMatrix::InnerIterator it(Offd, i); it; ++it)
					chunk.Add(nDiag + it.col(), it.value());
				chunk.EndRow();
			}
		});
	}

	// The rows of the process with global columns
	GlobalColumnsMatrix GlobalColumns() const
	{
		int cbs = ColBlockSize;
		const IndexMap& cm = *ColMap;
		GlobalNumber first = cm.Begin * cbs;
		ThreadLocal<vector<pair<GlobalNumber, double>>> rowsTL;
		return SparseMatrixOps::BuildByRows<double, GlobalNumber>(Diag.rows(), GlobalCols(), 1, [&](BigNumber firstRow, BigNumber lastRow, SparseMatrixOps::RowChunkOf<GlobalNumber>& chunk)
		{
			vector<pair<GlobalNumber, double>>& row = rowsTL.Local();
			for (BigNumber i = firstRow; i < lastRow; ++i)
			{
				row.clear();
				for (SparseMatrix::InnerIterator it(Diag, i); it; ++it)
					row.push_back({ first + it.col(), it.value() });
				for (SparseMatrix::InnerIterator it(Offd, i); it; ++it)
					row.push_back({ cm.Ghosts[it.col() / cbs] * cbs + it.col() % cbs, it.value() });
				sort(row.begin(), row.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
				for (const auto& coeff : row)
					chunk.Add(coeff.first, coeff.second);
				chunk.EndRow();
			}
		});
	}

	//-------------------------------------------------------------------//
	//              Rows exchanged between the processes                 //
	//-------------------------------------------------------------------//

	// The rows of the ghosts of map (the ownership of RowMap), from their owners, with global columns. Collective on the
	// processes of the halo.
	GlobalColumnsMatrix FetchGhostRows(const IndexMap& map) const
	{
		int bs = RowBlockSize;
		assert(Diag.rows() == map.NOwned * bs);
		vector<vector<GlobalNumber>> sendIndices(map.SendRanks.size());
		vector<vector<double>> sendValues(map.SendRanks.size());
		for (size_t k = 0; k < map.SendRanks.size(); k++)
		{
			for (BigNumber s = map.SendStart[k]; s < map.SendStart[k + 1]; s++)
				for (int r = 0; r < bs; r++)
					PackRow(map.SendIndices[s] * bs + r, sendIndices[k], sendValues[k]);
		}
		vector<vector<GlobalNumber>> recvIndices = map.ForwardExchange(sendIndices);
		vector<vector<double>> recvValues = map.ForwardExchange(sendValues);
		vector<Eigen::Triplet<double, GlobalNumber>> triplets;
		for (size_t k = 0; k < map.RecvRanks.size(); k++)
		{
			size_t pi = 0, pv = 0;
			for (BigNumber q = map.RecvStart[k]; q < map.RecvStart[k + 1]; q++)
				for (int r = 0; r < bs; r++)
					UnpackRow(map.RecvIndices[q] * bs + r, recvIndices[k], pi, recvValues[k], pv, triplets);
		}
		GlobalColumnsMatrix ghostRows(map.NGhosts() * bs, GlobalCols());
		ghostRows.setFromTriplets(triplets.begin(), triplets.end());
		return ghostRows;
	}

	// The rows of all the local entities of rowMap (the ownership of RowMap: its owned ones, then its ghosts, whose rows
	// are fetched from their owners), with their columns numbered locally in colMap: the owned rows read in place in Diag
	// and Offd (not copied), through the column in colMap of each of their columns (one search per entity, not per
	// non-zero). For a reader of the rows that needn't a copy (LocalMatrices::Decompose()). Collective (the construction).
	class RowsWithGhostsView
	{
	private:
		const DistributedMatrixOf& _A;
		const IndexMap& _colMap;
		BigNumber _nOwnedCols;
		vector<SparseMatrixIndex> _column; // of each column of Diag, then of Offd (_nOwnedCols + its column), -1 if not local in colMap
		GlobalColumnsMatrix _ghosts;       // the rows of the ghosts of rowMap
	public:
		RowsWithGhostsView(const DistributedMatrixOf& A, const IndexMap& rowMap, const IndexMap& colMap)
			: _A(A), _colMap(colMap), _nOwnedCols(A.ColMap->NOwned * A.ColBlockSize), _column(A.ColMap->NLocal() * A.ColBlockSize),
			  _ghosts(A.FetchGhostRows(rowMap))
		{
			const IndexMap& cm = *A.ColMap;
			int cbs = A.ColBlockSize;
			#pragma omp parallel for
			for (BigNumber e = 0; e < cm.NLocal(); ++e)
			{
				BigNumber c = colMap.Local(cm.Global(e));
				for (int k = 0; k < cbs; ++k)
					_column[e * cbs + k] = c < 0 ? -1 : (SparseMatrixIndex)(c * cbs + k);
			}
		}

		BigNumber Rows() const { return _A.Diag.rows() + _ghosts.rows(); }
		BigNumber Cols() const { return _colMap.NLocal() * _A.ColBlockSize; }

		// f(column in colMap, -1 if not local there, value) for each entry of the row i: an owned row's entries of Diag, then
		// those of Offd
		template <class F>
		void ForEachEntry(BigNumber i, F f) const
		{
			BigNumber nOwnedRows = _A.Diag.rows();
			if (i < nOwnedRows)
			{
				for (typename SparseMatrixOf<T>::InnerIterator it(_A.Diag, i); it; ++it)
					f(_column[it.col()], (double)it.value());
				for (typename SparseMatrixOf<T>::InnerIterator it(_A.Offd, i); it; ++it)
					f(_column[_nOwnedCols + it.col()], (double)it.value());
			}
			else
			{
				int cbs = _A.ColBlockSize;
				for (GlobalColumnsMatrix::InnerIterator it(_ghosts, i - nOwnedRows); it; ++it)
				{
					BigNumber c = _colMap.Local(it.col() / cbs);
					f(c < 0 ? -1 : (SparseMatrixIndex)(c * cbs + it.col() % cbs), it.value());
				}
			}
		}
	};

	// The rows of RowsWithGhostsView in a matrix, the columns not local in colMap dropped, sorted. Each row written in
	// place in the order of its entries (an owned row: Diag's, then Offd's), sorted only if that order isn't increasing in
	// colMap (it is when colMap orders the entities of ColMap alike, e.g. the faces of a level for its operator).
	// Collective.
	SparseMatrix RowsWithGhosts(const IndexMap& rowMap, const IndexMap& colMap) const
	{
		RowsWithGhostsView rows(*this, rowMap, colMap);
		BigNumber nRows = rows.Rows();
		SparseMatrix M(nRows, rows.Cols());
		SparseMatrixIndex* outer = M.outerIndexPtr();
		#pragma omp parallel for schedule(dynamic, 1024)
		for (BigNumber i = 0; i < nRows; ++i)
		{
			SparseMatrixIndex n = 0;
			rows.ForEachEntry(i, [&n](SparseMatrixIndex c, double) { n += c >= 0; });
			outer[i + 1] = n;
		}
		for (BigNumber i = 0; i < nRows; ++i)
			outer[i + 1] += outer[i];
		M.resizeNonZeros(outer[nRows]);
		ThreadLocal<vector<pair<SparseMatrixIndex, double>>> rowsTL;
		#pragma omp parallel for schedule(dynamic, 1024)
		for (BigNumber i = 0; i < nRows; ++i)
		{
			SparseMatrixIndex* cols = M.innerIndexPtr();
			double* values = M.valuePtr();
			SparseMatrixIndex q = outer[i];
			rows.ForEachEntry(i, [&](SparseMatrixIndex c, double v)
			{
				if (c >= 0)
				{
					cols[q] = c;
					values[q++] = v;
				}
			});
			if (!is_sorted(cols + outer[i], cols + outer[i + 1]))
			{
				vector<pair<SparseMatrixIndex, double>>& row = rowsTL.Local();
				row.clear();
				for (SparseMatrixIndex p = outer[i]; p < outer[i + 1]; p++)
					row.push_back({ cols[p], values[p] });
				sort(row.begin(), row.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
				for (size_t p = 0; p < row.size(); p++)
				{
					cols[outer[i] + p] = row[p].first;
					values[outer[i] + p] = row[p].second;
				}
			}
		}
		return M;
	}

	// A row of a local matrix (AssembleFromLocalRows()): its columns, sorted, and its values (null if not asked for)
	struct LocalRow
	{
		const SparseMatrixIndex* Cols;
		const double* Values;
		SparseMatrixIndex Size;
	};

	// The rows of a local matrix from FirstRow, as AssembleFromLocalRows() reads them
	struct MatrixRows
	{
		const SparseMatrix& Matrix;
		BigNumber FirstRow = 0;

		LocalRow Row(BigNumber i) const
		{
			SparseMatrixIndex begin = Matrix.outerIndexPtr()[FirstRow + i];
			SparseMatrixIndex end = Matrix.outerIndexPtr()[FirstRow + i + 1];
			return { Matrix.innerIndexPtr() + begin, Matrix.valuePtr() + begin, end - begin };
		}

		LocalRow Columns(BigNumber i) const { return Row(i); }
	};

	// The operator assembled by the processes from the rows of their local entities in map (owned, then ghosts), with
	// columns local in map: a square operator on the entities of map, distributed by rows. The rows of the ghosts are
	// sent to their owners, which add them to theirs; the blocks Diag and Offd built in one pass on the rows. Collective.
	// The sums in double, the operator stored in T.
	static DistributedMatrixOf AssembleFromLocalRows(shared_ptr<const IndexMap> map, const SparseMatrix& localRows, int blockSize)
	{
		assert(localRows.rows() == map->NLocal() * blockSize && localRows.cols() == map->NLocal() * blockSize);
		return AssembleFromLocalRows(map, MatrixRows{ localRows }, MatrixRows{ localRows, map->NOwned * blockSize }, blockSize);
	}

	// The same, the local rows given one at a time: those of the owned entities of map by ownedRows, those of its ghosts by
	// ghostRows (numbered from 0), both with Row(i) (LocalRow) and Columns(i) (its values may be null), thread-safe, the
	// LocalRow valid until the thread's next call. ownedRows.Row(i) is called once per row, after the exchange: the rows
	// may be computed there (e.g. those of the condensed matrix, see DistributedStaticCondensation), not stored apart.
	template <class OwnedRows, class GhostRows>
	static DistributedMatrixOf AssembleFromLocalRows(shared_ptr<const IndexMap> map, const OwnedRows& ownedRows, const GhostRows& ghostRows, int blockSize)
	{
		const IndexMap& m = *map;
		int bs = blockSize;
		BigNumber nOwnedRows = m.NOwned * bs, nOwnedCols = m.NOwned * bs;
		auto globalColumn = [&m, bs](SparseMatrixIndex c) { return m.Global(c / bs) * bs + c % bs; };

		// The rows of the ghosts to their owners, with global columns
		vector<vector<GlobalNumber>> sendIndices(m.RecvRanks.size());
		vector<vector<double>> sendValues(m.RecvRanks.size());
		for (size_t k = 0; k < m.RecvRanks.size(); k++)
		{
			for (BigNumber q = m.RecvStart[k]; q < m.RecvStart[k + 1]; q++)
				for (int r = 0; r < bs; r++)
				{
					LocalRow row = ghostRows.Row(m.RecvIndices[q] * bs + r);
					sendIndices[k].push_back(row.Size);
					for (SparseMatrixIndex p = 0; p < row.Size; p++)
						sendIndices[k].push_back(globalColumn(row.Cols[p]));
					sendValues[k].insert(sendValues[k].end(), row.Values, row.Values + row.Size);
				}
		}
		vector<vector<GlobalNumber>> recvIndices = m.ReverseExchange(sendIndices);
		vector<vector<double>> recvValues = m.ReverseExchange(sendValues);
		struct ReceivedRow { size_t Buffer; size_t Indices; size_t Values; SparseMatrixIndex Length; };
		vector<vector<ReceivedRow>> received(nOwnedRows);
		for (size_t k = 0; k < m.SendRanks.size(); k++)
		{
			size_t pi = 0, pv = 0;
			for (BigNumber s = m.SendStart[k]; s < m.SendStart[k + 1]; s++)
				for (int r = 0; r < bs; r++)
				{
					SparseMatrixIndex n = (SparseMatrixIndex)recvIndices[k][pi];
					received[m.SendIndices[s] * bs + r].push_back({ k, pi + 1, pv, n });
					pi += 1 + n;
					pv += n;
				}
		}

		// The sizes of the rows of Diag and Offd (the distinct columns of the local and received entries of each row, the
		// owned ones in Diag), and the ghosts of map in the owned rows
		GlobalNumber firstOwnedCol = m.Begin * bs;
		GlobalNumber endOwnedCol = (m.Begin + m.NOwned) * bs;
		vector<char> ghostUsed(m.NGhosts(), 0);
		DistributedMatrixOf M;
		M.Diag.resize(nOwnedRows, nOwnedCols);
		SparseMatrixIndex* diagOuter = M.Diag.outerIndexPtr();
		UninitializedVector<SparseMatrixIndex> offdSizes(nOwnedRows); // written by the parallel loop below
		ThreadLocal<vector<GlobalNumber>> columnsTL;
		#pragma omp parallel for schedule(dynamic, 1024)
		for (BigNumber i = 0; i < nOwnedRows; ++i)
		{
			LocalRow row = ownedRows.Columns(i);
			SparseMatrixIndex nDiag = 0;
			for (SparseMatrixIndex p = 0; p < row.Size; p++)
			{
				if (row.Cols[p] < nOwnedCols)
					nDiag++;
				else
					ghostUsed[row.Cols[p] / bs - m.NOwned] = 1;
			}
			SparseMatrixIndex nOffd = row.Size - nDiag;
			if (!received[i].empty())
			{
				vector<GlobalNumber>& columns = columnsTL.Local();
				columns.clear();
				for (SparseMatrixIndex p = 0; p < row.Size; p++)
					columns.push_back(globalColumn(row.Cols[p]));
				for (const ReceivedRow& rr : received[i])
					columns.insert(columns.end(), recvIndices[rr.Buffer].begin() + rr.Indices, recvIndices[rr.Buffer].begin() + rr.Indices + rr.Length);
				sort(columns.begin(), columns.end());
				columns.erase(unique(columns.begin(), columns.end()), columns.end());
				nDiag = (SparseMatrixIndex)count_if(columns.begin(), columns.end(), [&](GlobalNumber c) { return c >= firstOwnedCol && c < endOwnedCol; });
				nOffd = (SparseMatrixIndex)columns.size() - nDiag;
			}
			diagOuter[i + 1] = nDiag;
			offdSizes[i] = nOffd;
		}

		// The column map: the ghosts of map in the owned rows, and the entities of other processes in the received rows
		vector<GlobalNumber> ghosts;
		for (BigNumber g = 0; g < m.NGhosts(); g++)
			if (ghostUsed[g])
				ghosts.push_back(m.Ghosts[g]);
		for (size_t k = 0; k < recvIndices.size(); k++)
		{
			size_t pi = 0;
			while (pi < recvIndices[k].size())
			{
				GlobalNumber n = recvIndices[k][pi++];
				for (GlobalNumber q = 0; q < n; q++, pi++)
				{
					GlobalNumber c = recvIndices[k][pi];
					if (c < firstOwnedCol || c >= endOwnedCol)
						ghosts.push_back(c / bs);
				}
			}
		}
		auto owners = make_shared<const IndexMap>(m.WithoutGhosts());
		auto colMap = make_shared<const IndexMap>(m, std::move(ghosts)); // sorted (collective)
		const IndexMap& cm = *colMap;
		// The local columns of map and the global ones in the numbering of the blocks: Diag (< nOwnedCols) or Offd
		// (nOwnedCols + its column)
		vector<BigNumber> ghostPosition(m.NGhosts(), -1);
		for (BigNumber g = 0; g < m.NGhosts(); g++)
			if (ghostUsed[g])
				ghostPosition[g] = cm.Local(m.Ghosts[g]) - cm.NOwned;
		auto fromLocal = [&](SparseMatrixIndex c) -> SparseMatrixIndex
		{
			return c < nOwnedCols ? c : (SparseMatrixIndex)(nOwnedCols + ghostPosition[c / bs - m.NOwned] * bs + c % bs);
		};
		auto fromGlobal = [&](GlobalNumber c) -> SparseMatrixIndex
		{
			if (c >= firstOwnedCol && c < endOwnedCol)
				return (SparseMatrixIndex)(c - firstOwnedCol);
			return (SparseMatrixIndex)(nOwnedCols + (cm.Local(c / bs) - cm.NOwned) * bs + c % bs);
		};

		// The rows: the local ones plus the received ones, sorted (the duplicates summed), split. A row that receives none
		// and whose columns increase in the numbering of the blocks is already that: written as it is (most rows), Diag and
		// Offd in place.
		M.RowMap = owners;
		M.ColMap = colMap;
		M.RowBlockSize = bs;
		M.ColBlockSize = bs;
		M.Offd.resize(nOwnedRows, cm.NGhosts() * bs);
		SparseMatrixIndex* offdOuter = M.Offd.outerIndexPtr();
		for (BigNumber i = 0; i < nOwnedRows; ++i)
		{
			diagOuter[i + 1] += diagOuter[i];
			offdOuter[i + 1] = offdOuter[i] + offdSizes[i];
		}
		M.Diag.resizeNonZeros(diagOuter[nOwnedRows]);
		M.Offd.resizeNonZeros(offdOuter[nOwnedRows]);
		ThreadLocal<vector<pair<SparseMatrixIndex, double>>> rowsTL;
		#pragma omp parallel for schedule(dynamic, 1024)
		for (BigNumber i = 0; i < nOwnedRows; ++i)
		{
			SparseMatrixIndex d = diagOuter[i];
			SparseMatrixIndex o = offdOuter[i];
			auto add = [&](SparseMatrixIndex col, double v)
			{
				if (col < nOwnedCols)
				{
					M.Diag.innerIndexPtr()[d] = col;
					M.Diag.valuePtr()[d++] = (T)v;
				}
				else
				{
					M.Offd.innerIndexPtr()[o] = (SparseMatrixIndex)(col - nOwnedCols);
					M.Offd.valuePtr()[o++] = (T)v;
				}
			};
			LocalRow row = ownedRows.Row(i);
			bool increasing = received[i].empty();
			for (SparseMatrixIndex p = 1; increasing && p < row.Size; p++)
				increasing = fromLocal(row.Cols[p]) > fromLocal(row.Cols[p - 1]);
			if (increasing)
			{
				for (SparseMatrixIndex p = 0; p < row.Size; p++)
					add(fromLocal(row.Cols[p]), row.Values[p]);
				continue;
			}
			// The entries of the row in the numbering of the blocks, sorted, then each column's summed in their order
			vector<pair<SparseMatrixIndex, double>>& entries = rowsTL.Local();
			entries.clear();
			for (SparseMatrixIndex p = 0; p < row.Size; p++)
				entries.push_back({ fromLocal(row.Cols[p]), row.Values[p] });
			for (const ReceivedRow& rr : received[i])
				for (SparseMatrixIndex q = 0; q < rr.Length; q++)
					entries.push_back({ fromGlobal(recvIndices[rr.Buffer][rr.Indices + q]), recvValues[rr.Buffer][rr.Values + q] });
			auto byColumn = [](const pair<SparseMatrixIndex, double>& x, const pair<SparseMatrixIndex, double>& y) { return x.first < y.first; };
			if (!is_sorted(entries.begin(), entries.end(), byColumn))
				stable_sort(entries.begin(), entries.end(), byColumn);
			for (size_t p = 0; p < entries.size(); )
			{
				SparseMatrixIndex col = entries[p].first;
				double v = entries[p].second;
				for (p++; p < entries.size() && entries[p].first == col; p++)
					v += entries[p].second;
				add(col, v);
			}
		}
		return M;
	}

	// RenumberColumns() in place, for a permutation of the blocks of columns (none dropped): the rows that its new numbers
	// leave unsorted sorted
	template <class NewBlock>
	static void PermuteColumns(SparseMatrix& M, NewBlock newBlock, int blockSize)
	{
		assert(M.isCompressed());
		const SparseMatrixIndex* outer = M.outerIndexPtr();
		SparseMatrixIndex* cols = M.innerIndexPtr();
		double* values = M.valuePtr();
		ThreadLocal<vector<pair<SparseMatrixIndex, double>>> rowsTL;
		#pragma omp parallel for schedule(dynamic, 1024)
		for (BigNumber i = 0; i < (BigNumber)M.rows(); ++i)
		{
			for (SparseMatrixIndex p = outer[i]; p < outer[i + 1]; p++)
			{
				BigNumber block = newBlock(cols[p] / blockSize);
				assert(block >= 0 && (block + 1) * blockSize <= M.cols());
				cols[p] = (SparseMatrixIndex)(block * blockSize + cols[p] % blockSize);
			}
			if (!is_sorted(cols + outer[i], cols + outer[i + 1]))
			{
				vector<pair<SparseMatrixIndex, double>>& row = rowsTL.Local();
				row.clear();
				for (SparseMatrixIndex p = outer[i]; p < outer[i + 1]; p++)
					row.push_back({ cols[p], values[p] });
				sort(row.begin(), row.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
				for (size_t p = 0; p < row.size(); p++)
				{
					cols[outer[i] + p] = row[p].first;
					values[outer[i] + p] = row[p].second;
				}
			}
		}
	}

	// M with its columns renumbered by blocks of blockSize: the column c * blockSize + k becomes newBlock(c) * blockSize + k,
	// nCols columns, and is dropped if newBlock(c) < 0; the rows sorted
	template <class Matrix, class NewBlock>
	static SparseMatrix RenumberColumns(const Matrix& M, NewBlock newBlock, BigNumber nCols, int blockSize)
	{
		ThreadLocal<vector<pair<SparseMatrixIndex, double>>> rowsTL;
		return SparseMatrixOps::BuildByRows(M.rows(), nCols, 1, [&](BigNumber firstRow, BigNumber lastRow, SparseMatrixOps::RowChunk& chunk)
		{
			vector<pair<SparseMatrixIndex, double>>& row = rowsTL.Local();
			for (BigNumber i = firstRow; i < lastRow; ++i)
			{
				row.clear();
				for (typename Matrix::InnerIterator it(M, i); it; ++it)
				{
					BigNumber block = newBlock(it.col() / blockSize);
					if (block >= 0)
						row.push_back({ (SparseMatrixIndex)(block * blockSize + it.col() % blockSize), it.value() });
				}
				auto byColumn = [](const pair<SparseMatrixIndex, double>& x, const pair<SparseMatrixIndex, double>& y) { return x.first < y.first; };
				if (!is_sorted(row.begin(), row.end(), byColumn))
					sort(row.begin(), row.end(), byColumn);
				for (const auto& coeff : row)
					chunk.Add(coeff.first, coeff.second);
				chunk.EndRow();
			}
		});
	}

private:
	// The row i appended to indices (its length, then its global columns: Diag's, then Offd's) and values
	void PackRow(BigNumber i, vector<GlobalNumber>& indices, vector<double>& values) const
	{
		const IndexMap& cm = *ColMap;
		int cbs = ColBlockSize;
		size_t length = indices.size();
		indices.push_back(0);
		for (typename SparseMatrixOf<T>::InnerIterator it(Diag, i); it; ++it)
		{
			indices.push_back(cm.Begin * cbs + it.col());
			values.push_back(it.value());
		}
		for (typename SparseMatrixOf<T>::InnerIterator it(Offd, i); it; ++it)
		{
			indices.push_back(cm.Ghosts[it.col() / cbs] * cbs + it.col() % cbs);
			values.push_back(it.value());
		}
		indices[length] = (GlobalNumber)(indices.size() - length - 1);
	}

	// The next row of indices and values (from positions pi and pv), as triplets of the row i
	static void UnpackRow(BigNumber i, const vector<GlobalNumber>& indices, size_t& pi, const vector<double>& values, size_t& pv, vector<Eigen::Triplet<double, GlobalNumber>>& triplets)
	{
		GlobalNumber n = indices[pi++];
		for (GlobalNumber q = 0; q < n; q++)
			triplets.emplace_back(i, indices[pi++], values[pv++]);
	}

public:
	//-------------------------------------------------------------------//
	//                            Products                             //
	//-------------------------------------------------------------------//

	// The values of the ghosts of ColMap for the owned values x (halo exchange). Collective on the halo.
	VectorOf<T> GhostValues(const VectorOf<T>& x) const
	{
		assert(x.rows() == ColMap->NOwned * ColBlockSize);
		return GhostValues(x.data());
	}

	// Same, x of size ColMap->NOwned * ColBlockSize
	VectorOf<T> GhostValues(const T* x) const
	{
		VectorOf<T> ghosts(ColMap->NGhosts() * ColBlockSize);
		ColMap->UpdateGhosts(x, ghosts.data(), ColBlockSize);
		return ghosts;
	}

	// A x (x: the owned values of the column entities), with Diag stored by blocks in diagBlocks if not null (Diag then
	// not read). Collective on the halo.
	VectorOf<T> Multiply(const VectorOf<T>& x, const BlockSparseMatrix<T>* diagBlocks) const
	{
		VectorOf<T> y;
		Multiply(x, diagBlocks, y);
		return y;
	}

	// The same in y, whose storage is reused if it has the size (the vectors of the cycle: no fresh memory)
	void Multiply(const VectorOf<T>& x, const BlockSparseMatrix<T>* diagBlocks, VectorOf<T>& y) const
	{
		VectorOf<T> ghosts = GhostValues(x);
		if (diagBlocks)
		{
			y.resize(diagBlocks->Rows());
			diagBlocks->Multiply(x.data(), y.data());
		}
		else
			y.noalias() = Diag * x;
		if (Offd.cols() > 0)
			y.noalias() += Offd * ghosts;
	}

	VectorOf<T> operator*(const VectorOf<T>& x) const
	{
		return Multiply(x, nullptr);
	}

	// y += A x: Diag x, then Offd x_ghosts, added to y in that order (the rounding differs from y += Multiply(x)).
	// Collective on the halo.
	void MultiplyAdd(const VectorOf<T>& x, VectorOf<T>& y) const
	{
		VectorOf<T> ghosts = GhostValues(x);
		y.noalias() += Diag * x;
		if (Offd.cols() > 0)
			y.noalias() += Offd * ghosts;
	}

	// For MultiplyTransposed()
	void SetupTransposed()
	{
		_diagT = SparseMatrixOps::Transpose(Diag);
		_offdT = SparseMatrixOps::Transpose(Offd);
	}

	// y = A^T x (x: the owned rows; y: the owned values of the column entities): the contributions to the ghost columns
	// are added to their owners. SetupTransposed() first. Collective on the halo.
	VectorOf<T> MultiplyTransposed(const VectorOf<T>& x) const
	{
		VectorOf<T> y;
		MultiplyTransposed(x, y);
		return y;
	}

	// The same in y, whose storage is reused if it has the size
	void MultiplyTransposed(const VectorOf<T>& x, VectorOf<T>& y) const
	{
		assert(_diagT.rows() == Diag.cols() && _offdT.rows() == Offd.cols());
		y.noalias() = _diagT * x;
		VectorOf<T> ghosts = _offdT * x;
		ColMap->AddGhostsToOwners(ghosts.data(), y.data(), ColBlockSize);
	}
};
