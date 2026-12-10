#pragma once
#include <memory>
#include "StaticCondensation.h"
#include "../Utils/DistributedMatrix.h"
using namespace std;

// The static condensation of a hybrid system distributed by rows over the processes (see StaticCondensation): each
// process owns cells and faces; A_TT and A_TF are the rows of its cells, the columns of A_TF numbered in Faces (its
// faces, then the other faces of its cells: the ghosts); A_FF the rows of its faces, in full (both triangles), with the
// same columns. Non-symmetric system: A_FT on the rows of all the faces of Faces (owned, then ghosts) and the columns of
// the cells of the process (DistributedMatrix::RowsWithGhosts()). Each process condenses its cells
// (StaticCondensation); the contributions of a cell to the faces of other processes (their rows of A, their right-hand
// side) are added to their owners'.
class DistributedStaticCondensation
{
private:
	shared_ptr<const IndexMap> _faces;
	int _faceBlockSize;
	SparseMatrix _A_FT; // empty if the system is symmetric
	StaticCondensation _local; // the cells of the process, on the rows of all its local faces (A_FT = A_TF^T if symmetric)

public:
	// A_FT: empty if the system is symmetric
	DistributedStaticCondensation(const SparseMatrix& A_TT, const SparseMatrix& A_TF, SparseMatrix A_FT, shared_ptr<const IndexMap> faces, int cellBlockSize, int faceBlockSize)
		: _faces(faces), _faceBlockSize(faceBlockSize), _A_FT(std::move(A_FT)), _local(A_TT, A_TF, _A_FT.rows() > 0 ? &_A_FT : nullptr, cellBlockSize)
	{
		assert(A_TF.cols() == faces->NLocal() * faceBlockSize);
	}

	// A_FT on the local faces (empty if the system is symmetric), for the setup of U-AMG
	const SparseMatrix& A_FT() const
	{
		return _A_FT;
	}

	DistributedStaticCondensation(const DistributedStaticCondensation&) = delete;
	DistributedStaticCondensation& operator=(const DistributedStaticCondensation&) = delete;

	// A = A_FF - A_FT A_TT^{-1} A_TF, distributed by rows (the rows of the faces of each process), from the rows of A_FF of
	// the faces of the process, in full. Collective.
	DistributedMatrix CondensedMatrix(const SparseMatrix& A_FF) const
	{
		const IndexMap& faces = *_faces;
		BigNumber nLocal = faces.NLocal() * _faceBlockSize;
		assert(A_FF.rows() == faces.NOwned * _faceBlockSize && A_FF.cols() == nLocal);
		// A_FF - A_FT W on all the local faces (A_FF: 0 on the ghost faces), with the contributions of the cells of the
		// process only: the condensation of the cells of the process in the pattern of A_FF
		// (StaticCondensation::CondensedMatrix()), whose rows of the ghosts are empty: only these are completed. The rows of
		// the ghosts computed first, sent; those of the owned faces computed by the assembly, written in place in its
		// blocks (not stored apart: fewer fresh bytes).
		SparseMatrix ghostRows = _local.CondensedMatrixRows(A_FF, false, faces.NOwned * _faceBlockSize, nLocal);
		StaticCondensation::ProductRows products(_local, A_FF, false, -1);
		OwnedRows ownedRows(products, faces.NOwned * _faceBlockSize);
		return DistributedMatrix::AssembleFromLocalRows(_faces, ownedRows, DistributedMatrix::MatrixRows{ ghostRows }, _faceBlockSize);
	}

private:
	// The rows of the owned faces for DistributedMatrix::AssembleFromLocalRows(), computed in the buffers of the thread:
	// Columns(i) for all the rows (their sizes kept), then Row(i)
	class OwnedRows
	{
	private:
		struct Buffers
		{
			StaticCondensation::ProductRows::Work Work;
			vector<SparseMatrixIndex> Cols;
			vector<double> Values;

			Buffers() = default;
			explicit Buffers(BigNumber nCols) : Work(nCols) {}
		};
		const StaticCondensation::ProductRows& _products;
		mutable vector<SparseMatrixIndex> _sizes;
		mutable ThreadLocal<Buffers> _buffers;

	public:
		OwnedRows(const StaticCondensation::ProductRows& products, BigNumber nRows)
			: _products(products), _sizes((size_t)nRows), _buffers(products.Cols())
		{}

		DistributedMatrix::LocalRow Columns(BigNumber i) const
		{
			Buffers& b = _buffers.Local();
			_products.Columns(i, b.Cols, b.Work);
			_sizes[i] = (SparseMatrixIndex)b.Cols.size();
			return { b.Cols.data(), nullptr, _sizes[i] };
		}

		DistributedMatrix::LocalRow Row(BigNumber i) const
		{
			Buffers& b = _buffers.Local();
			b.Cols.resize(_sizes[i]);
			b.Values.resize(_sizes[i]);
			_products.Compute(i, _sizes[i], b.Cols.data(), b.Values.data(), b.Work);
			return { b.Cols.data(), b.Values.data(), _sizes[i] };
		}
	};

public:

	// A_TT^{-1} b_T (the cells of the process)
	Vector SolveCells(const Vector& b_T) const
	{
		return _local.SolveCells(b_T);
	}

	// b = b_F - A_FT A_TT^{-1} b_T (the faces of the process), from invA_TT_b_T = A_TT^{-1} b_T. Collective.
	Vector CondensedRHS(const Vector& b_F, const Vector& invA_TT_b_T) const
	{
		const IndexMap& faces = *_faces;
		BigNumber nOwned = faces.NOwned * _faceBlockSize;
		Vector extendedB_F = Vector::Zero(faces.NLocal() * _faceBlockSize);
		extendedB_F.head(nOwned) = b_F;
		Vector b = _local.CondensedRHS(extendedB_F, invA_TT_b_T);
		Vector owned = b.head(nOwned);
		faces.AddGhostsToOwners(b.data() + nOwned, owned.data(), _faceBlockSize);
		return owned;
	}

	// x_T = A_TT^{-1} b_T - A_TT^{-1} A_TF x_F (the cells of the process), from invA_TT_b_T = A_TT^{-1} b_T and x_F on the
	// faces of the process. Collective.
	Vector CellUnknowns(const Vector& invA_TT_b_T, const Vector& x_F) const
	{
		return _local.CellUnknowns(invA_TT_b_T, _faces->WithGhosts(x_F, _faceBlockSize));
	}
};
