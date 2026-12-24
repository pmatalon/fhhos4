#pragma once
#include "../../Utils/BlockSparseMatrix.h"
#include "../../Utils/Types.h"
#include "../../Utils/Parallelism.h"
using namespace std;

enum class DiagBlockSolveMethod : unsigned
{
	// The LU factorizations (with full pivoting) of the blocks are computed in the setup: each solve is a real (triangular) solve.
	LU,
	// The inverses of the blocks are computed in the setup (by their LU factorizations: the solves of the identity, also
	// for a singular block): each solve is then a small matrix-vector product. Faster (up to ~20% on the whole smoothing),
	// but less accurate if the blocks are ill-conditioned.
	Inverse
};

// Solves the linear systems D_i x_i = b_i, where the D_i are the diagonal blocks of a matrix.
// Used in the block smoothers, where it is done for each block row at each iteration: Solve() does not allocate memory.
class BlockDiagonalSolver
{
public:
	// The method of the block smoothers (Gauss-Seidel, SOR, Jacobi; Chebyshev always the inverses): their rounding doesn't
	// limit the accuracy of the solution, the smoothers being a part of the preconditioner
	inline static DiagBlockSolveMethod SmootherMethod = DiagBlockSolveMethod::Inverse;
	// The method of the other uses: the block Jacobi smoothing of the prolongations of U-AMG (in the setup, whose
	// rounding enters the coarse operators)
	inline static DiagBlockSolveMethod DefaultMethod = DiagBlockSolveMethod::LU;

private:
	int _blockSize = 0;
	DiagBlockSolveMethod _method = DiagBlockSolveMethod::LU;
	// blockSize x (nBlocks * blockSize): the i-th block is the inverse of D_i (Inverse),
	// or its LU factors, as stored by Eigen::FullPivLU (LU). In double, or in single precision (a matrix in single
	// precision: the solves of float vectors).
	DenseMatrix _blocks;
	Eigen::MatrixXf _singleBlocks;
	// LU: row and column permutations (P and Q such that D_i = P^-1 L U Q^-1), and rank of each block
	vector<int> _permP;
	vector<int> _permQ;
	vector<int> _rank;
public:
	// With 'blocks', only the diagonal blocks i such that (*blocks)[i] are factorized (the others can't be solved).
	// A in precision T: the factorizations in double, stored in T (float: for the solves of float vectors).
	template <typename T>
	void Setup(const SparseMatrixOf<T>& A, int blockSize, DiagBlockSolveMethod method = DefaultMethod, const vector<bool>* blocks = nullptr)
	{
		SetupFromBlocks<T>(A.rows() / blockSize, blockSize, method, blocks, [&](BigNumber i)
		{
			Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> DiT = A.block(i * blockSize, i * blockSize, blockSize, blockSize);
			return DenseMatrix(DiT.template cast<double>());
		});
	}

	// The same from a matrix stored by blocks of blockSize (all of them)
	template <typename T>
	void Setup(const BlockSparseMatrix<T>& A, int blockSize, DiagBlockSolveMethod method = DefaultMethod)
	{
		assert(A.BlockSize == blockSize);
		SetupFromBlocks<T>(A.NBlocks(), blockSize, method, nullptr, [&](BigNumber i) { return A.DiagonalBlock(i); });
	}

private:
	// diagonalBlock(i): the diagonal block i, in double
	template <typename T, class DiagonalBlock>
	void SetupFromBlocks(BigNumber nb, int blockSize, DiagBlockSolveMethod method, const vector<bool>* blocks, DiagonalBlock diagonalBlock)
	{
		_blockSize = blockSize;
		_method = method;
		Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>& blocksT = BlocksIn<T>();
		blocksT.resize(blockSize, nb * blockSize);
		if (_method == DiagBlockSolveMethod::LU)
		{
			_permP = vector<int>(nb * blockSize);
			_permQ = vector<int>(nb * blockSize);
			_rank = vector<int>(nb);
		}

		#pragma omp parallel for
		for (BigNumber i = 0; i < nb; ++i)
		{
			if (blocks && !(*blocks)[i])
				continue;
			Factorize<T>(i, diagonalBlock(i));
		}
	}

	template <typename T>
	void Factorize(BigNumber i, const DenseMatrix& Di)
	{
		Eigen::FullPivLU<DenseMatrix> lu(Di);
		auto block = BlocksIn<T>().middleCols(i * _blockSize, _blockSize);
		if (_method == DiagBlockSolveMethod::Inverse)
			block = DenseMatrix(lu.inverse()).template cast<T>();
		else
		{
			block = lu.matrixLU().template cast<T>();
			for (int k = 0; k < _blockSize; k++)
			{
				_permP[i * _blockSize + k] = lu.permutationP().indices()(k);
				_permQ[i * _blockSize + k] = lu.permutationQ().indices()(k);
			}
			_rank[i] = lu.nonzeroPivots();
		}
	}

public:
	DiagBlockSolveMethod Method() const
	{
		return _method;
	}

	// A copy of other (e.g. the setup of the pre-smoother in the post-smoother), each block written by the thread that
	// the static split of the blocks gives it, as the smoothers' loops over the block rows: on its NUMA node, where the
	// copy assignment would write all of them from the calling thread
	void CopyFrom(const BlockDiagonalSolver& other)
	{
		_blockSize = other._blockSize;
		_method = other._method;
		_permP = other._permP;
		_permQ = other._permQ;
		_rank = other._rank;
		CopyBlocks(other._blocks, _blocks);
		CopyBlocks(other._singleBlocks, _singleBlocks);
	}

private:
	template <class Matrix>
	void CopyBlocks(const Matrix& from, Matrix& to)
	{
		to.resize(from.rows(), from.cols());
		BigNumber nb = _blockSize > 0 ? from.cols() / _blockSize : 0;
		#pragma omp parallel for schedule(static) if (from.size() > 20000)
		for (BigNumber i = 0; i < nb; ++i)
			to.middleCols(i * _blockSize, _blockSize) = from.middleCols(i * _blockSize, _blockSize);
	}

public:

	// After a setup in precision T: the blocks i of 'blocks' factorized again, D_i being diagonalBlock(i) (in double)
	template <typename T, class DiagonalBlock>
	void Refactorize(const vector<BigNumber>& blocks, DiagonalBlock diagonalBlock)
	{
		#pragma omp parallel for
		for (BigNumber q = 0; q < (BigNumber)blocks.size(); q++)
			Factorize<T>(blocks[q], diagonalBlock(blocks[q]));
	}

	// z = D_i^-1 r by the inverse of the block i (DiagBlockSolveMethod::Inverse) stored in precision T, summed in double in
	// the order of the columns of the inverse; B: the block size if it is known at compile time, 0 otherwise. r: in T, or
	// in double (sums not rounded yet).
	template <typename T, int B, typename R>
	inline void ApplyInverse(BigNumber i, const R* r, double* z) const
	{
		const int bs = B > 0 ? B : _blockSize;
		const T* inverse = Block<T>(i);
		for (int k = 0; k < bs; k++)
			z[k] = 0;
		for (int l = 0; l < bs; l++)
		{
			double r_l = r[l];
			const T* column = inverse + l * bs;
			for (int k = 0; k < bs; k++)
				z[k] += (double)column[k] * r_l;
		}
	}

	// x = D_i^{-1} b (b can have several columns), in the precision of b and x (that of the matrix of the setup).
	// b is used as work space: its content is destroyed. x must not alias b.
	template <class RhsT, class DestT>
	void Solve(BigNumber i, Eigen::MatrixBase<RhsT>& b, Eigen::MatrixBase<DestT>& x) const
	{
		if constexpr (std::is_same_v<typename RhsT::Scalar, float>)
			Solve(_singleBlocks, i, b, x);
		else
			Solve(_blocks, i, b, x);
	}

	// The stored block i in precision T (column-major): its inverse (DiagBlockSolveMethod::Inverse) or its LU factors
	template <typename T>
	const T* Block(BigNumber i) const
	{
		if constexpr (std::is_same_v<T, float>)
			return _singleBlocks.data() + i * _blockSize * _blockSize;
		else
			return _blocks.data() + i * _blockSize * _blockSize;
	}

private:
	template <typename T>
	Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>& BlocksIn()
	{
		if constexpr (std::is_same_v<T, float>)
			return _singleBlocks;
		else
			return _blocks;
	}

	template <class Blocks, class RhsT, class DestT>
	void Solve(const Blocks& blocks, BigNumber i, Eigen::MatrixBase<RhsT>& b, Eigen::MatrixBase<DestT>& x) const
	{
		auto Di = blocks.middleCols(i * _blockSize, _blockSize);
		if (_method == DiagBlockSolveMethod::Inverse)
			x.derived().noalias() = Di * b;
		else
			SolveLU(Di, &_permP[i * _blockSize], &_permQ[i * _blockSize], _rank[i], b, x);
	}

public:

	// x = D^{-1} b, from the LU factors of D stored as by Eigen::FullPivLU (matrixLU(), the indices of permutationP()
	// and permutationQ(), nonzeroPivots()). b is used as work space: its content is destroyed. x must not alias b.
	template <class LU, class RhsT, class DestT>
	static void SolveLU(const LU& Di, const int* P, const int* Q, int rank, Eigen::MatrixBase<RhsT>& b, Eigen::MatrixBase<DestT>& x)
	{
		int blockSize = Di.rows();
		// Same steps as Eigen::FullPivLU::solve(), without its temporaries
		// x = P b
		for (int k = 0; k < blockSize; k++)
			x.row(P[k]) = b.row(k);
		// x = L^-1 x
		Di.template triangularView<Eigen::UnitLower>().solveInPlace(x);
		// x = U^-1 x (non-singular part)
		Di.topLeftCorner(rank, rank).template triangularView<Eigen::Upper>().solveInPlace(x.topRows(rank));
		// x = Q x (via b)
		for (int k = 0; k < rank; k++)
			b.row(Q[k]) = x.row(k);
		for (int k = rank; k < blockSize; k++)
			b.row(Q[k]).setZero();
		x = b;
	}
};
