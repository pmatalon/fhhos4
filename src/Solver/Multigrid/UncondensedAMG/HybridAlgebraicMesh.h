#pragma once
#include <set>
#include "../../../Utils/Utils.h"
#include "../AggregAMG/AlgebraicMesh.h"
using namespace std;

struct HybridAlgebraicFace;
struct HybridElementAggregate;
struct HybridAlgebraicElement
{
	BigNumber Number;
	mutex Mutex;
	vector<HybridAlgebraicFace*> Faces;
	vector<double> FaceTraces; // trace of the block A_T_F(this element, Faces[i]), from which the couplings are computed
	vector<double> FaceToElementTraces; // non-symmetric matrix: trace of the block A_F_T(Faces[i], this element)
	vector<pair<HybridAlgebraicElement*, double>> Neighbours;
	vector<HybridAlgebraicElement*> StrongNeighbours; // sorted by descending strength (the strongest neighbour is first)
	HybridElementAggregate* CoarseElement = nullptr;
	int NElementsIAmStrongNeighbourOf = 0;

	double FaceTrace(const HybridAlgebraicFace* face) const
	{
		return FaceTraces[LocalFaceNumber(face)];
	}

	int LocalFaceNumber(const HybridAlgebraicFace* face) const
	{
		for (int i = 0; i < Faces.size(); ++i)
		{
			if (face == Faces[i])
				return i;
		}
		assert(false);
		return 0;
	}
};

struct HybridElementAggregate;
struct HybridFaceAggregate;
struct HybridAlgebraicFace
{
	BigNumber Number;
	vector<HybridAlgebraicElement*> Elements;
	bool IsRemovedOnCoarseMesh = false;
	vector<HybridElementAggregate*> CoarseElements;
	HybridFaceAggregate* CoarseFace = nullptr;
	mutex Mutex;
};

struct HybridElementAggregate
{
	BigNumber Number;
	vector<HybridAlgebraicElement*> FineElements;
	vector<HybridAlgebraicFace*> FineFaces;
	vector<HybridAlgebraicFace*> RemovedFineFaces;
	map<HybridElementAggregate*, vector<HybridAlgebraicFace*>> Neighbours;
	vector<HybridFaceAggregate*> CoarseFaces;

	HybridElementAggregate(BigNumber number)
		: Number(number)
	{}

	int LocalFineElementNumber(HybridAlgebraicElement* fe) const
	{
		for (int i = 0; i < FineElements.size(); ++i)
		{
			if (fe == FineElements[i])
				return i;
		}
		assert(false);
		return -1;
	}

	int LocalFineFaceNumber(HybridAlgebraicFace* ff) const
	{
		for (int i = 0; i < FineFaces.size(); ++i)
		{
			if (ff == FineFaces[i])
				return i;
		}
		assert(false);
		return -1;
	}

	int LocalRemovedFineFaceNumber(HybridAlgebraicFace* ff) const
	{
		for (int i = 0; i < RemovedFineFaces.size(); ++i)
		{
			if (ff == RemovedFineFaces[i])
				return i;
		}
		assert(false);
		return -1;
	}

	int LocalCoarseFaceNumber(HybridFaceAggregate* cf) const
	{
		for (int i = 0; i < CoarseFaces.size(); ++i)
		{
			if (cf == CoarseFaces[i])
				return i;
		}
		assert(false);
		return -1;
	}
};

struct HybridFaceAggregate
{
	BigNumber Number;
	vector<HybridAlgebraicFace*> FineFaces;
	
	HybridFaceAggregate(BigNumber number, vector<HybridAlgebraicFace*> faces)
		: Number(number), FineFaces(faces)
	{}
};

class HybridAlgebraicMesh
{
private:
	int _cellBlockSize;
	int _faceBlockSize;
	double _strongCouplingThreshold;

public:
	const SparseMatrix* A_T_T;
	const SparseMatrix* A_T_F;
	const SparseMatrix* A_F_F;
	// Non-symmetric matrix (Symmetric false): the block A_F_T (faces x cells), from which, with A_T_F, the couplings are
	// computed (Build()). Null if the matrix is symmetric (A_F_T = A_T_F^T).
	const SparseMatrix* A_F_T = nullptr;
	// Symmetric matrix: the blocks of A_T_T are factorized by Cholesky (they can be given by their lower triangular
	// part), by LU otherwise
	bool Symmetric = true;
	// The faces of a single element: removed (false), or collapsed into one coarse face per aggregate (see
	// CoarseningPass::CollapseBoundaryFaces)
	bool CollapseBoundaryFaces = false;

	vector<HybridAlgebraicElement> Elements;
	vector<HybridAlgebraicFace> Faces;
	vector<HybridElementAggregate> CoarseElements;
	vector<HybridFaceAggregate> CoarseFaces;

public:
	HybridAlgebraicMesh(const SparseMatrix* A_T_T, const SparseMatrix* A_T_F, const SparseMatrix* A_F_F, int cellBlockSize, int faceBlockSize, double strongCouplingThreshold)
	{
		assert(A_T_T->rows() > 0 && A_T_F->rows() > 0);
		assert(A_T_T->rows() == A_T_F->rows());

		this->A_T_T = A_T_T;
		this->A_T_F = A_T_F;
		this->A_F_F = A_F_F;

		if (!A_T_F->IsRowMajor)
			assert("A_T_F must be row-major");

		this->_cellBlockSize = cellBlockSize;
		this->_faceBlockSize = faceBlockSize;
		this->_strongCouplingThreshold = strongCouplingThreshold;
	}

	// Builds the elements and the faces, their adjacency and the couplings between neighbouring elements (used by the coarsening)
	void Build()
	{
		BuildElementFaces(true);

		//-------------------------//
		// Filling faces' elements //
		//-------------------------//

		ColMajorSparseMatrix A_T_F_ColMajor = *this->A_T_F;

		#pragma omp parallel for
		for (BigNumber faceNumber = 0; faceNumber < Faces.size(); ++faceNumber)
		{
			HybridAlgebraicFace& face = Faces[faceNumber];

			// ColMajor --> the following line iterates over the non-zeros of the faceNumber-th col.
			for (ColMajorSparseMatrix::InnerIterator it(A_T_F_ColMajor, faceNumber*_faceBlockSize); it; ++it)
			{
				assert(it.col() / _faceBlockSize == faceNumber);
				BigNumber elemNumber = it.row() / _cellBlockSize;
				HybridAlgebraicElement* elem = &Elements[elemNumber];
				if (find(face.Elements.begin(), face.Elements.end(), elem) == face.Elements.end())
					face.Elements.push_back(elem);
			}
		}

		//--------------------//
		// Element neighbours //
		//--------------------//

		#pragma omp parallel for
		for (BigNumber elemNumber = 0; elemNumber < Elements.size(); ++elemNumber)
		{
			HybridAlgebraicElement& elem = Elements[elemNumber];
			for (int i = 0; i < elem.Faces.size(); ++i)
			{
				HybridAlgebraicFace* face = elem.Faces[i];
				for (HybridAlgebraicElement* neighbour : face->Elements)
				{
					if (neighbour->Number != elem.Number)
					{
						// Non-symmetric matrix: from the averages of the traces of the blocks A_T_F(e, face) and A_F_T(face, e)
						// of each element (equal for a symmetric matrix). Measured on HArDCore3D's convection-diffusion: better
						// than the couplings of the rows of the matrix (from A_T_F(elem, face) and A_F_T(face, neighbour), as
						// Notay's strong couplings), which cost 20% more iterations in the diffusion-dominated case at k = 0.
						double coupling;
						if (A_F_T)
						{
							int j = neighbour->LocalFaceNumber(face);
							coupling = this->CouplingValue(0.5 * (elem.FaceTraces[i] + elem.FaceToElementTraces[i]), 0.5 * (neighbour->FaceTraces[j] + neighbour->FaceToElementTraces[j]));
						}
						else
							coupling = this->CouplingValue(elem.FaceTraces[i], neighbour->FaceTrace(face));
						// A neighbour sharing several faces with elem (polygonal meshes built with -polymesh-fcs n) is
						// listed once, with the sum of the couplings through these faces
						auto it = find_if(elem.Neighbours.begin(), elem.Neighbours.end(), [neighbour](const pair<HybridAlgebraicElement*, double>& n) { return n.first == neighbour; });
						if (it == elem.Neighbours.end())
							elem.Neighbours.push_back({ neighbour, coupling });
						else
							it->second += coupling;
					}
				}
			}

			sort(elem.Neighbours.begin(), elem.Neighbours.end(),
				[](const pair<HybridAlgebraicElement*, double>& n1, const pair<HybridAlgebraicElement*, double>& n2)
				{
					return n1.second < n2.second; // Sort by ascending coupling
				});

			for (auto it = elem.Neighbours.begin(); it != elem.Neighbours.end(); ++it)
			{
				HybridAlgebraicElement* neighbour = it->first;
				double coupling = it->second;
				if (IsStronglyCoupled(elem, coupling))
				{
					elem.StrongNeighbours.push_back(neighbour);
					neighbour->Mutex.lock();
					neighbour->NElementsIAmStrongNeighbourOf++;
					neighbour->Mutex.unlock();
				}
				else
					break;
			}
		}
	}

	// Builds the elements and the faces, and the faces of the elements: all the reconstruction (Theta()) needs.
	// With computeFaceTraces, also the traces of the blocks of A_T_F (and A_F_T), from which Build() computes the
	// couplings.
	void BuildElementFaces(bool computeFaceTraces = false)
	{
		const SparseMatrix& A_T_F = *this->A_T_F;

		BigNumber nElements = A_T_F.rows() / _cellBlockSize;
		this->Elements = vector<HybridAlgebraicElement>(nElements);

		BigNumber nFaces = A_T_F.cols() / _faceBlockSize;
		this->Faces = vector<HybridAlgebraicFace>(nFaces);

		//cout << nElements << " elements, " << nFaces << " faces found" << endl;

		#pragma omp parallel for
		for (BigNumber faceNumber = 0; faceNumber < Faces.size(); ++faceNumber)
			Faces[faceNumber].Number = faceNumber;

		//-------------------------//
		// Filling elements' faces //
		//-------------------------//

		ColMajorSparseMatrix A_F_T_ColMajor; // non-symmetric matrix: the columns of the elements in A_F_T
		if (computeFaceTraces && A_F_T)
			A_F_T_ColMajor = *A_F_T;

		#pragma omp parallel for
		for (BigNumber elemNumber = 0; elemNumber < Elements.size(); ++elemNumber)
		{
			HybridAlgebraicElement& elem = Elements[elemNumber];
			elem.Number = elemNumber;

			for (int k = 0; k < _cellBlockSize; k++)
			{
				// RowMajor --> the following line iterates over the non-zeros of the elemNumber-th row.
				for (SparseMatrix::InnerIterator it(A_T_F, elemNumber*_cellBlockSize + k); it; ++it)
				{
					BigNumber faceNumber = it.col() / _faceBlockSize;
					HybridAlgebraicFace* face = &Faces[faceNumber];
					auto faceIt = find(elem.Faces.begin(), elem.Faces.end(), face);
					BigNumber localFaceNumber = faceIt - elem.Faces.begin();
					if (faceIt == elem.Faces.end())
					{
						elem.Faces.push_back(face);
						if (computeFaceTraces)
							elem.FaceTraces.push_back(0);
					}
					// Diagonal coefficient (k, k) of the block: they come in the order of the rows,
					// so the trace is summed in the same order as DenseMatrix::trace()
					if (computeFaceTraces && it.col() - faceNumber*_faceBlockSize == k)
						elem.FaceTraces[localFaceNumber] += it.value();
				}
			}

			if (elem.Faces.empty())
				Utils::Error("Element " + to_string(elemNumber) + " has no face (no non-zero coefficient in row " + to_string(elemNumber) + " of A_TF)");

			// Non-symmetric matrix: the traces of the blocks A_F_T(face, elem), from the columns of elem
			if (computeFaceTraces && A_F_T)
			{
				elem.FaceToElementTraces = vector<double>(elem.Faces.size(), 0);
				for (int k = 0; k < _cellBlockSize; k++)
				{
					// ColMajor --> the following line iterates over the non-zeros of the column elemNumber*_cellBlockSize + k
					for (ColMajorSparseMatrix::InnerIterator it(A_F_T_ColMajor, elemNumber*_cellBlockSize + k); it; ++it)
					{
						BigNumber faceNumber = it.row() / _faceBlockSize;
						if (it.row() - faceNumber*_faceBlockSize == k)
						{
							auto faceIt = find(elem.Faces.begin(), elem.Faces.end(), &Faces[faceNumber]);
							if (faceIt != elem.Faces.end())
								elem.FaceToElementTraces[faceIt - elem.Faces.begin()] += it.value();
						}
					}
				}
			}
		}
	}

	void Coarsen(H_CoarsStgy elemCoarseningStgy, FaceCoarseningStrategy faceCoarseningStgy, bool& coarsestPossibleMeshReached)
	{
		coarsestPossibleMeshReached = false;

		if (elemCoarseningStgy == H_CoarsStgy::DoublePairwiseAggregation || elemCoarseningStgy == H_CoarsStgy::MultiplePairwiseAggregation)
		{
			Utils::Log() << "\tElement pairwise aggregation" << endl;
			PairwiseAggregation<HybridAlgebraicElement, HybridElementAggregate> aggregProcess;
			CoarseElements = aggregProcess.Perform(Elements, coarsestPossibleMeshReached);
		}
		else if (elemCoarseningStgy == H_CoarsStgy::AgglomerationCoarseningByFaceNeighbours || elemCoarseningStgy == H_CoarsStgy::MultipleAgglomerationCoarseningByFaceNeighbours)
		{
			Utils::Log() << "\tElement agglomeration" << endl;
			AllNeighbourAggregation<HybridAlgebraicElement, HybridElementAggregate> aggregProcess;
			CoarseElements = aggregProcess.Perform(Elements, coarsestPossibleMeshReached);
		}
		else
			Utils::FatalError("Unmanaged element coarsening strategy");

		if (coarsestPossibleMeshReached)
			return;
		
		// Removal of faces shared by elements in the same aggregate, and of the faces of a single element unless
		// CollapseBoundaryFaces (see CoarseningPass::CollapseInterfaces()).
		// Determination of the faces of the aggregates.
		#pragma omp parallel for
		for (BigNumber coarseElemNumber = 0; coarseElemNumber < CoarseElements.size(); ++coarseElemNumber)
		{
			HybridElementAggregate& coarseElem = CoarseElements[coarseElemNumber];
			for (int i = 0; i < coarseElem.FineElements.size(); i++)
			{
				HybridAlgebraicElement* elem1 = coarseElem.FineElements[i];
				for (HybridAlgebraicFace* face : elem1->Faces)
				{
					if (face->Elements.size() == 1 && !CollapseBoundaryFaces)
					{
						face->IsRemovedOnCoarseMesh = true;
						coarseElem.RemovedFineFaces.push_back(face);
						face->CoarseElements.push_back(&coarseElem);
						continue;
					}
					for (int j = i + 1; j < coarseElem.FineElements.size(); j++)
					{
						HybridAlgebraicElement* elem2 = coarseElem.FineElements[j];
						if (find(elem2->Faces.begin(), elem2->Faces.end(), face) != elem2->Faces.end())
						{
							// This face is shared by elem1 and elem2, so we remove it on the coarse grid
							face->IsRemovedOnCoarseMesh = true;
							coarseElem.RemovedFineFaces.push_back(face);
							face->CoarseElements.push_back(&coarseElem);
							break;
						}
					}

					if (!face->IsRemovedOnCoarseMesh)
					{
						// If it is not an inner face, then it's a face of the aggregate
						face->Mutex.lock();
						face->CoarseElements.push_back(&coarseElem);
						face->Mutex.unlock();
						coarseElem.FineFaces.push_back(face);
					}
				}
			}
		}

		// Computation of the aggregates' neighbours
		#pragma omp parallel for
		for (BigNumber coarseElemNumber = 0; coarseElemNumber < CoarseElements.size(); ++coarseElemNumber)
		{
			HybridElementAggregate* coarseElem = &CoarseElements[coarseElemNumber];
			set<HybridElementAggregate*> neighbours;
			for (HybridAlgebraicFace* face : coarseElem->FineFaces)
			{
				for (HybridElementAggregate* neighbour : face->CoarseElements)
				{
					if (neighbour != coarseElem)
					{
						auto it = coarseElem->Neighbours.find(neighbour);
						if (it == coarseElem->Neighbours.end())
							coarseElem->Neighbours.insert({ neighbour, {face} });
						else
							it->second.push_back(face);
					}
				}
			}
		}

		// Face aggregation by collapsing multiple interfaces
		this->CoarseFaces.reserve(Faces.size()); // must reserve sufficient space
		if (faceCoarseningStgy == FaceCoarseningStrategy::InterfaceCollapsing ||
			faceCoarseningStgy == FaceCoarseningStrategy::InterfaceCollapsingAndTryAggregInteriorToInterfaces)
		{
			Utils::Log() << "\tInterface collapsing" << endl;

			// Collapse faces interfacing two element aggregates.
			for (HybridElementAggregate& coarseElem : CoarseElements)
			{
				for (auto it = coarseElem.Neighbours.begin(); it != coarseElem.Neighbours.end(); it++)
				{
					HybridElementAggregate* neighbour = it->first;
					vector<HybridAlgebraicFace*> fineFaces = it->second;
					if (!fineFaces.front()->CoarseFace)
					{
						CoarseFaces.emplace_back(CoarseFaces.size(), fineFaces);
						HybridFaceAggregate* coarseFace = &CoarseFaces.back(); // if CoarseFaces is reallocated, all the pointers already taken are invalid
						for (HybridAlgebraicFace* fineFace : fineFaces)
							fineFace->CoarseFace = coarseFace;
						coarseElem.CoarseFaces.push_back(coarseFace);
						neighbour->CoarseFaces.push_back(coarseFace);
					}
				}
				// With CollapseBoundaryFaces, the boundary of the aggregate in the system (its faces of a single element, e.g.
				// Neumann faces), collapsed into one coarse face of the aggregate alone, after its interfaces (see
				// CoarseningPass::CollapseInterfaces())
				vector<HybridAlgebraicFace*> boundaryFaces;
				for (HybridAlgebraicFace* face : coarseElem.FineFaces)
					if (face->Elements.size() == 1)
						boundaryFaces.push_back(face);
				if (!boundaryFaces.empty())
				{
					CoarseFaces.emplace_back(CoarseFaces.size(), boundaryFaces);
					HybridFaceAggregate* coarseFace = &CoarseFaces.back();
					for (HybridAlgebraicFace* fineFace : boundaryFaces)
						fineFace->CoarseFace = coarseFace;
					coarseElem.CoarseFaces.push_back(coarseFace);
				}
			}
		}

		if (faceCoarseningStgy == FaceCoarseningStrategy::InterfaceCollapsingAndTryAggregInteriorToInterfaces)
		{
			Utils::Log() << "\tInterior faces agglomeration" << endl;

			// Agglomerate removed faces
			for (HybridAlgebraicFace& face : Faces)
			{
				if (!face.IsRemovedOnCoarseMesh)
					continue;

				assert(!face.CoarseFace);

				HybridAlgebraicFace* strongestNeighbour = StrongestNeighbour(face);
				if (strongestNeighbour)
				{
					face.CoarseFace = strongestNeighbour->CoarseFace;
					strongestNeighbour->CoarseFace->FineFaces.push_back(&face);
				}
				else
				{
					//cout << "Face " << face.Number << " does not have any strong neighbour" << endl;
					/*for (SparseMatrix::InnerIterator it(*A_F_F, face.Number); it; ++it)
						cout << "(" << it.row() << ", " << it.col() << ") " << it.value() << endl;
					coarsestPossibleMeshReached = true;
					return;*/
				}
			}
		}

		//cout << CoarseElements.size() << " coarse elements, " << CoarseFaces.size() << " coarse faces" << endl;
		if (CoarseFaces.empty())
			coarsestPossibleMeshReached = true;
	}

	// - A_{TT}^{-1} * A_{TF}: the reconstruction of the cells from the faces, which undoes the static condensation (from the
	// equations of the cells)
	SparseMatrix Theta()
	{
		BigNumber nBlocks = A_T_T->rows() / _cellBlockSize;
		ThreadLocalCoeffs coeffs(nBlocks, _cellBlockSize * _faceBlockSize * 4);
		#pragma omp parallel for
		for (BigNumber i = 0; i < nBlocks; ++i)
		{
			DenseMatrix blockA_T_T = A_T_T->block(i * _cellBlockSize, i * _cellBlockSize, _cellBlockSize, _cellBlockSize);
			auto addBlocks = [&](const auto& solverA_T_T)
			{
				for (HybridAlgebraicFace* f : this->Elements[i].Faces)
				{
					DenseMatrix blockA_T_F = A_T_F->block(i * _cellBlockSize, f->Number * _faceBlockSize, _cellBlockSize, _faceBlockSize);
					coeffs.Local().Add(i * _cellBlockSize, f->Number * _faceBlockSize, -solverA_T_T.solve(blockA_T_F));
				}
			};
			if (Symmetric)
				addBlocks(blockA_T_T.llt());
			else
				addBlocks(blockA_T_T.partialPivLu());
		}
		SparseMatrix theta(A_T_F->rows(), A_T_F->cols());
		coeffs.Fill(theta);
		return theta;
	}

private:
	static bool CompareNElementsIAmStrongNeighbourOf(HybridAlgebraicElement* e1, HybridAlgebraicElement* e2)
	{
		return e1->NElementsIAmStrongNeighbourOf < e2->NElementsIAmStrongNeighbourOf; // Sort by ascending number
	}

	bool IsStronglyCoupled(const HybridAlgebraicElement& e, double coupling)
	{
		return IsStronglyCoupled(coupling, e.Neighbours[0].second, _strongCouplingThreshold);
	}

public:
	// Strong coupling, relative to the strongest coupling of the element (the most negative)
	static bool IsStronglyCoupled(double coupling, double strongestCoupling, double strongCouplingThreshold)
	{
		return coupling < 0 && coupling < strongCouplingThreshold * strongestCoupling;
	}

	// Coupling of an element e1 with its neighbour e2 through a face f, from the traces of the blocks A_T_F(e1, f) and A_T_F(e2, f)
	static double CouplingValue(double e1FaceTrace, double e2FaceTrace)
	{
		double coupling = e1FaceTrace;

		double e1Kappa = abs(coupling);
		double e2Kappa = abs(e2FaceTrace);

		double minKappa = min(e1Kappa, e2Kappa);
		double maxKappa = max(e1Kappa, e2Kappa);
		if (maxKappa == 0) // zero blocks (e.g. a face whose DoFs are all fixed, the zeros stored): no coupling, not 0/0
			return 0;

		return coupling * (minKappa / maxKappa);
	}
private:

	/*double DiffusionCoeff(const HybridAlgebraicElement& e)
	{
		DenseMatrix elemBlock = A_T_T->block(e.Number*_cellBlockSize, e.Number*_cellBlockSize, _cellBlockSize, _cellBlockSize);
		double kappa = elemBlock(0, 0);
		return kappa;
	}*/

	HybridAlgebraicFace* StrongestNeighbour(const HybridAlgebraicFace& f, vector<const HybridAlgebraicFace*> tabooList = {})
	{
		HybridAlgebraicFace* strongestNeighbour = nullptr;
		double strongestNegativeCoupling = 0;
		int smallestAggregateSize = 1000000;
		for (HybridAlgebraicElement* e : f.Elements)
		{
			for (HybridAlgebraicFace* n : e->Faces)
			{
				if (n == &f)
					continue;

				if (find(tabooList.begin(), tabooList.end(), n) != tabooList.end())
					continue;

				double coupling = this->CouplingValue(f, *n);
				if (coupling < strongestNegativeCoupling)
				{
					if (!n->CoarseFace)
					{
						tabooList.push_back(&f);
						n = StrongestNeighbour(*n, tabooList);
						if (!n)
							continue;
						assert(n->CoarseFace);
					}

					assert(n->CoarseFace);
					int aggregateSize = n->CoarseFace->FineFaces.size();
					if (aggregateSize < smallestAggregateSize)
					{
						strongestNegativeCoupling = coupling;
						strongestNeighbour = n;
						smallestAggregateSize = aggregateSize;
					}
				}
			}
		}
		return strongestNeighbour;
	}

	double CouplingValue(const HybridAlgebraicFace& f1, const HybridAlgebraicFace& f2)
	{
		DenseMatrix couplingBlock = A_F_F->block(f1.Number*_faceBlockSize, f2.Number*_faceBlockSize, _faceBlockSize, _faceBlockSize);
		double coupling = couplingBlock.trace();
		return coupling;
	}
};