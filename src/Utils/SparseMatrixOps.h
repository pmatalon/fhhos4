#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>
#include "Types.h"
#include "Parallelism.h"
using namespace std;

// Operations on row-major sparse matrices, computed in parallel by rows (Eigen's sparse products are sequential).
// Each row is computed independently of the others, so the results do not depend on the number of threads.
namespace SparseMatrixOps
{
	// Non-zeros of consecutive rows of a matrix under construction, its indices of type Index. On cache lines of its own:
	// the neighbouring chunks are filled by other threads.
	template <typename Index = SparseMatrixIndex>
	struct alignas(Parallelism::AlignmentAgainstFalseSharing) RowChunkOf
	{
		vector<Index> RowEnds; // end of each row in Cols and Values
		vector<Index> Cols;
		vector<double> Values;

		void Add(Index col, double value)
		{
			Cols.push_back(col);
			Values.push_back(value);
		}

		void EndRow()
		{
			RowEnds.push_back(Cols.size());
		}
	};
	using RowChunk = RowChunkOf<>;

	// Builds the nRows x nCols matrix whose rows are computed by computeRows(firstRow, lastRow, chunk), which must add to
	// the chunk the non-zeros of the rows firstRow, ..., lastRow - 1, in this order, sorted by column, and call
	// chunk.EndRow() after each row. The rows are split into chunks processed in parallel. The chunk boundaries are
	// multiples of rowBlockSize, so that computeRows can process whole blocks of rows. The values stored in precision T
	// (float: rounded). The indices of type Index: GlobalNumber for global columns (GlobalColumnsMatrix).
	template <typename T = double, typename Index = SparseMatrixIndex, class ComputeRows>
	Eigen::SparseMatrix<T, Eigen::RowMajor, Index> BuildByRows(BigNumber nRows, GlobalNumber nCols, int rowBlockSize, ComputeRows computeRows)
	{
		assert(nRows % rowBlockSize == 0);
		BigNumber nBlocks = nRows / rowBlockSize;
		BigNumber nChunks = min(nBlocks, (BigNumber)(8 * Parallelism::NThreads())); // several chunks per thread, for load balancing
		vector<RowChunkOf<Index>> chunks(nChunks);
		auto chunkFirstRow = [&](BigNumber c) { return Parallelism::Chunk(nBlocks, c, nChunks).first * rowBlockSize; };

		#pragma omp parallel for schedule(dynamic)
		for (BigNumber c = 0; c < nChunks; ++c)
		{
			chunks[c].RowEnds.reserve(chunkFirstRow(c + 1) - chunkFirstRow(c));
			computeRows(chunkFirstRow(c), chunkFirstRow(c + 1), chunks[c]);
			assert((BigNumber)chunks[c].RowEnds.size() == chunkFirstRow(c + 1) - chunkFirstRow(c));
		}

		// Concatenation of the chunks
		vector<Index> chunkOffsets(nChunks + 1, 0);
		for (BigNumber c = 0; c < nChunks; ++c)
			chunkOffsets[c + 1] = chunkOffsets[c] + chunks[c].Cols.size();

		// Copied by the static split of the chunks: each thread first writes (on its NUMA node) a contiguous range of rows,
		// the range that the static loops over the rows (the smoothers, MultiplyInto()) give it
		Eigen::SparseMatrix<T, Eigen::RowMajor, Index> M(nRows, nCols);
		M.resizeNonZeros(chunkOffsets[nChunks]);
		#pragma omp parallel for schedule(static)
		for (BigNumber c = 0; c < nChunks; ++c)
		{
			const RowChunkOf<Index>& chunk = chunks[c];
			BigNumber firstRow = chunkFirstRow(c);
			for (BigNumber r = 0; r < chunk.RowEnds.size(); ++r)
				M.outerIndexPtr()[firstRow + r + 1] = chunkOffsets[c] + chunk.RowEnds[r];
			copy(chunk.Cols.begin(), chunk.Cols.end(), M.innerIndexPtr() + chunkOffsets[c]);
			copy(chunk.Values.begin(), chunk.Values.end(), M.valuePtr() + chunkOffsets[c]);
		}
		M.outerIndexPtr()[0] = 0;
		return M;
	}

	// A * B, with the same result as Eigen's product: each coefficient is summed in the order of the non-zeros of the
	// row of A, the explicit zeros are kept, and the rows are sorted by column.
	inline SparseMatrix Multiply(const SparseMatrix& A, const SparseMatrix& B)
	{
		assert(A.cols() == B.rows());
		// For each thread: position of each column in the row being computed (-1 if absent), and that row
		ThreadLocal<vector<SparseMatrixIndex>> positions((size_t)B.cols(), (SparseMatrixIndex)-1);
		ThreadLocal<vector<pair<SparseMatrixIndex, double>>> rows;

		return BuildByRows(A.rows(), B.cols(), 1, [&](BigNumber firstRow, BigNumber lastRow, RowChunk& chunk)
		{
			vector<SparseMatrixIndex>& pos = positions.Local();
			vector<pair<SparseMatrixIndex, double>>& row = rows.Local();
			for (BigNumber i = firstRow; i < lastRow; ++i)
			{
				// A single coefficient 1 in the row of A (e.g. an injection in a prolongation): the row of B, exactly
				SparseMatrix::InnerIterator a0(A, i);
				bool singleOne = false;
				if (a0 && a0.value() == 1.0)
				{
					SparseMatrix::InnerIterator a1 = a0;
					++a1;
					singleOne = !a1;
				}
				if (singleOne)
				{
					for (SparseMatrix::InnerIterator b(B, a0.col()); b; ++b)
						chunk.Add(b.col(), b.value() * 1.0);
					chunk.EndRow();
					continue;
				}
				row.clear();
				for (SparseMatrix::InnerIterator a(A, i); a; ++a)
				{
					for (SparseMatrix::InnerIterator b(B, a.col()); b; ++b)
					{
						SparseMatrixIndex& p = pos[b.col()];
						if (p < 0)
						{
							p = row.size();
							row.push_back({ b.col(), b.value() * a.value() });
						}
						else
							row[p].second += b.value() * a.value();
					}
				}
				sort(row.begin(), row.end(), [](const pair<SparseMatrixIndex, double>& x, const pair<SparseMatrixIndex, double>& y) { return x.first < y.first; });
				for (const pair<SparseMatrixIndex, double>& coeff : row)
				{
					chunk.Add(coeff.first, coeff.second);
					pos[coeff.first] = -1;
				}
				chunk.EndRow();
			}
		});
	}

	// The transpose of the coefficients (i, j) of A for which keep(i, j), in the order of Transpose(). In parallel: each
	// thread counts, then copies, the coefficients of a contiguous range of rows of A; the positions of the columns'
	// coefficients by chunk are computed in parallel over the columns (sequential: a sum over the columns only).
	template <class RowMajorSparseMatrix, class Keep>
	SparseMatrixOf<typename RowMajorSparseMatrix::Scalar> TransposeIf(const RowMajorSparseMatrix& A, Keep keep)
	{
		static_assert(RowMajorSparseMatrix::IsRowMajor, "TransposeIf() iterates over the rows of A");
		using Result = SparseMatrixOf<typename RowMajorSparseMatrix::Scalar>;
		BigNumber nRows = A.rows(), nCols = A.cols();
		int nChunks = (int)min((BigNumber)Parallelism::NThreads(), max(nRows, (BigNumber)1));
		// count[c][j]: number of coefficients of column j in the rows of chunk c, then the position of the first of them
		vector<vector<SparseMatrixIndex>> count(nChunks);
		#pragma omp parallel for schedule(static, 1)
		for (int c = 0; c < nChunks; ++c)
		{
			count[c].assign(nCols, 0);
			auto [begin, end] = Parallelism::Chunk(nRows, c, nChunks);
			for (BigNumber i = begin; i < end; ++i)
				for (typename RowMajorSparseMatrix::InnerIterator it(A, i); it; ++it)
					if (keep(i, it.col()))
						count[c][it.col()]++;
		}
		Result T(nCols, nRows);
		SparseMatrixIndex* outer = T.outerIndexPtr();
		// The position of the first coefficient of each chunk in its column, from the start of the column, and the size of
		// the column; then the columns' starts, and the positions from them
		#pragma omp parallel for
		for (BigNumber j = 0; j < nCols; ++j)
		{
			SparseMatrixIndex position = 0;
			for (int c = 0; c < nChunks; ++c)
			{
				SparseMatrixIndex n = count[c][j];
				count[c][j] = position;
				position += n;
			}
			outer[j + 1] = position;
		}
		outer[0] = 0;
		for (BigNumber j = 0; j < nCols; ++j)
			outer[j + 1] += outer[j];
		#pragma omp parallel for
		for (BigNumber j = 0; j < nCols; ++j)
			for (int c = 0; c < nChunks; ++c)
				count[c][j] += outer[j];
		T.resizeNonZeros(outer[nCols]);
		// First written by the static split of the rows of the transpose (on the NUMA nodes of the threads that read them
		// there, e.g. a restriction in MultiplyInto()), which the scatter below doesn't follow
		#pragma omp parallel for schedule(static)
		for (BigNumber j = 0; j < nCols; ++j)
		{
			fill(T.innerIndexPtr() + outer[j], T.innerIndexPtr() + outer[j + 1], 0);
			fill(T.valuePtr() + outer[j], T.valuePtr() + outer[j + 1], 0);
		}
		#pragma omp parallel for schedule(static, 1)
		for (int c = 0; c < nChunks; ++c)
		{
			auto [begin, end] = Parallelism::Chunk(nRows, c, nChunks);
			for (BigNumber i = begin; i < end; ++i)
			{
				for (typename RowMajorSparseMatrix::InnerIterator it(A, i); it; ++it)
				{
					if (!keep(i, it.col()))
						continue;
					SparseMatrixIndex p = count[c][it.col()]++;
					T.innerIndexPtr()[p] = i;
					T.valuePtr()[p] = it.value();
				}
			}
		}
		return T;
	}

	// A^T, with the same result as Eigen's: the coefficients of each row of A^T in the order of the rows of A, the explicit
	// zeros kept. In parallel (TransposeIf()).
	// A: a SparseMatrix (of any scalar type), or a map of row-major arrays (e.g. those of a column-major matrix, i.e. of
	// its transpose).
	template <class RowMajorSparseMatrix>
	SparseMatrixOf<typename RowMajorSparseMatrix::Scalar> Transpose(const RowMajorSparseMatrix& A)
	{
		static_assert(RowMajorSparseMatrix::IsRowMajor, "Transpose() iterates over the rows of A");
		if (Parallelism::NThreads() <= 1 || A.rows() <= 1 || A.nonZeros() < 20000)
			return SparseMatrixOf<typename RowMajorSparseMatrix::Scalar>(A.transpose());
		return TransposeIf(A, [](BigNumber, SparseMatrixIndex) { return true; });
	}

	// Sum of the a_ij*x_j over the positions [begin, end) of the arrays of a row-major matrix, as Eigen's sparse
	// matrix-vector product computes it (PERFORMANCE.md, "Exactness facts"), in Sum (double: in double whatever T)
	template <typename T, typename Sum = double>
	Sum RowProduct(const T* val, const SparseMatrixIndex* col, const T* x, SparseMatrixIndex begin, SparseMatrixIndex end)
	{
		Sum sumEven = 0;
		Sum sumOdd = 0;
		SparseMatrixIndex p = begin;
		for (; p + 1 < end; p += 2)
		{
			sumEven += (Sum)val[p] * x[col[p]];
			sumOdd += (Sum)val[p + 1] * x[col[p + 1]];
		}
		if (p < end)
			sumEven += (Sum)val[p] * x[col[p]];
		return sumEven + sumOdd;
	}

	// y = A x, or y += A x (add): Eigen's y.noalias() = A * x (y += A * x), bit for bit (up to the sign of a zero), but its
	// rows split statically among the threads, as the smoothers' loops over the rows (Eigen's split is dynamic): each
	// thread reads the rows of A, and writes the coefficients of y, that it first wrote, on its NUMA node
	template <typename T>
	void MultiplyInto(const SparseMatrixOf<T>& A, const VectorOf<T>& x, VectorOf<T>& y, bool add = false)
	{
		if (!A.isCompressed())
		{
			if (add)
				y.noalias() += A * x;
			else
				y.noalias() = A * x;
			return;
		}
		BigNumber n = A.rows();
		if (!add)
			y.resize(n);
		const SparseMatrixIndex* outer = A.outerIndexPtr();
		const SparseMatrixIndex* col = A.innerIndexPtr();
		const T* val = A.valuePtr();
		const T* xp = x.data();
		T* yp = y.data();
		#pragma omp parallel for schedule(static) if (A.nonZeros() > 20000)
		for (BigNumber i = 0; i < n; i++)
		{
			T sum = RowProduct<T, T>(val, col, xp, outer[i], outer[i + 1]);
			yp[i] = (add ? yp[i] : T(0)) + sum; // Eigen: y = 0, then y += 1 * sum
		}
	}

	// Symmetric matrix whose lower triangular part (diagonal included) is that of A: same matrix as
	// SparseMatrix(A.selfadjointView<Eigen::Lower>()), with the rows sorted by column.
	inline SparseMatrix FullFromLower(const SparseMatrix& A)
	{
		assert(A.rows() == A.cols());
		SparseMatrix At = Transpose(A); // row i of At: column i of A, whose part under the diagonal gives the part of row i above it
		return BuildByRows(A.rows(), A.cols(), 1, [&](BigNumber firstRow, BigNumber lastRow, RowChunk& chunk)
		{
			for (BigNumber i = firstRow; i < lastRow; ++i)
			{
				for (SparseMatrix::InnerIterator it(A, i); it; ++it)
				{
					if (it.col() <= (SparseMatrixIndex)i)
						chunk.Add(it.col(), it.value());
				}
				for (SparseMatrix::InnerIterator it(At, i); it; ++it)
				{
					if (it.col() > (SparseMatrixIndex)i)
						chunk.Add(it.col(), it.value());
				}
				chunk.EndRow();
			}
		});
	}

	// Matrix whose i-th block of rows (blocks of blockSize rows) is that of A if fromA[i], that of B otherwise.
	// The coefficients of absolute value <= dropTolerance are dropped.
	inline SparseMatrix SelectRows(const vector<bool>& fromA, const SparseMatrix& A, const SparseMatrix& B, int blockSize, double dropTolerance)
	{
		assert(A.rows() == B.rows() && A.cols() == B.cols() && (BigNumber)fromA.size() * blockSize == (BigNumber)A.rows());
		return BuildByRows(A.rows(), A.cols(), blockSize, [&](BigNumber firstRow, BigNumber lastRow, RowChunk& chunk)
		{
			for (BigNumber i = firstRow; i < lastRow; ++i)
			{
				const SparseMatrix& M = fromA[i / blockSize] ? A : B;
				for (SparseMatrix::InnerIterator it(M, i); it; ++it)
				{
					if (abs(it.value()) > dropTolerance)
						chunk.Add(it.col(), it.value());
				}
				chunk.EndRow();
			}
		});
	}

	// A in precision U (e.g. the matrices of the levels of U-AMG in single precision): its structure copied, its values
	// rounded, in parallel (Eigen's cast() inserts the non-zeros one by one)
	template <typename U, typename T>
	SparseMatrixOf<U> Cast(const SparseMatrixOf<T>& A)
	{
		if (!A.isCompressed())
			return A.template cast<U>();
		SparseMatrixOf<U> M(A.rows(), A.cols());
		M.resizeNonZeros(A.nonZeros());
		copy(A.outerIndexPtr(), A.outerIndexPtr() + A.outerSize() + 1, M.outerIndexPtr());
		const SparseMatrixIndex* inner = A.innerIndexPtr();
		const T* values = A.valuePtr();
		SparseMatrixIndex* MInner = M.innerIndexPtr();
		U* MValues = M.valuePtr();
		BigNumber nnz = A.nonZeros();
		#pragma omp parallel for if (nnz > 20000)
		for (BigNumber p = 0; p < nnz; p++)
		{
			MInner[p] = inner[p];
			MValues[p] = (U)values[p];
		}
		return M;
	}

	// The position of each block in an order (order[I]: the block at the position I), its inverse
	inline vector<BigNumber> Positions(const vector<BigNumber>& order)
	{
		vector<BigNumber> position(order.size());
		#pragma omp parallel for if (order.size() > 20000)
		for (BigNumber I = 0; I < (BigNumber)order.size(); I++)
			position[order[I]] = I;
		return position;
	}

	// A in precision U, permuted in one copy: if rowOrder is not null, its block row I (of rowBlockSize rows) is the block
	// row rowOrder[I] of A, and, if columnOrder is not null, its block column J (of columnBlockSize columns) the block
	// column columnOrder[J] of A, the columns of each row sorted. In parallel, by rows.
	template <typename U, typename T>
	SparseMatrixOf<U> Permuted(const SparseMatrixOf<T>& A, const vector<BigNumber>* rowOrder, int rowBlockSize, const vector<BigNumber>* columnOrder, int columnBlockSize)
	{
		assert(!rowOrder || (BigNumber)rowOrder->size() * rowBlockSize == (BigNumber)A.rows());
		assert(!columnOrder || (BigNumber)columnOrder->size() * columnBlockSize == (BigNumber)A.cols());
		BigNumber n = A.rows();
		vector<BigNumber> columnPosition = columnOrder ? Positions(*columnOrder) : vector<BigNumber>();
		auto sourceRow = [&](BigNumber i) { return rowOrder ? (*rowOrder)[i / rowBlockSize] * rowBlockSize + i % rowBlockSize : i; };
		const SparseMatrixIndex* outer = A.outerIndexPtr();
		const SparseMatrixIndex* rowNonZeros = A.innerNonZeroPtr(); // null if A is compressed
		SparseMatrixOf<U> M(n, A.cols());
		SparseMatrixIndex* MOuter = M.outerIndexPtr();
		MOuter[0] = 0;
		for (BigNumber i = 0; i < n; i++)
		{
			BigNumber source = sourceRow(i);
			MOuter[i + 1] = MOuter[i] + (rowNonZeros ? rowNonZeros[source] : outer[source + 1] - outer[source]);
		}
		M.resizeNonZeros(MOuter[n]);
		#pragma omp parallel if (A.nonZeros() > 20000)
		{
			vector<pair<SparseMatrixIndex, U>> row;
			#pragma omp for
			for (BigNumber i = 0; i < n; i++)
			{
				row.clear();
				for (typename SparseMatrixOf<T>::InnerIterator it(A, sourceRow(i)); it; ++it)
				{
					SparseMatrixIndex j = it.col();
					if (columnOrder)
						j = (SparseMatrixIndex)(columnPosition[j / columnBlockSize] * columnBlockSize + j % columnBlockSize);
					row.push_back({ j, (U)it.value() });
				}
				if (columnOrder)
					sort(row.begin(), row.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
				for (size_t k = 0; k < row.size(); k++)
				{
					M.innerIndexPtr()[MOuter[i] + k] = row[k].first;
					M.valuePtr()[MOuter[i] + k] = row[k].second;
				}
			}
		}
		return M;
	}
}
