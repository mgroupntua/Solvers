using System;
using System.Collections.Generic;
using System.Diagnostics;
using MGroup.LinearAlgebra.Matrices;
using MGroup.LinearAlgebra.Matrices.Builders;
using MGroup.MSolve.Discretization;
using MGroup.MSolve.Discretization.Providers;
using MGroup.Solvers.Commons;
using MGroup.Solvers.DofOrdering;

//TODO: Instead of storing the raw CSR arrays, use a reusable DOK or CsrIndexer class. That class should provide methods to 
//      assemble the values part of the global matrix more efficiently than the general purpose DOK. The general purpose DOK 
//      should only be used to assemble the first global matrix and whenever the dof ordering changes. Now it is used everytime 
//      and the indexing arrays are discarded.
namespace MGroup.Solvers.Assemblers
{
    /// <summary>
    /// Builds the global matrix of the linear system that will be solved. This matrix is square and stored in CSR format, but
    /// both triangles are explicitly stored. This format is suitable for matrix/vector multiplications, therefore it can be 
    /// combined with many iterative solvers. 
    /// Authors: Serafeim Bakalakos
    /// </summary>
    public class CsrMatrixAssembler : ISubdomainMatrixAssembler<CsrMatrix>
    {
        private const string name = "CsrAssembler"; // for error messages
		private readonly bool isMatrixSymmetric;
		//private ConstrainedMatricesAssembler constrainedAssembler = new ConstrainedMatricesAssembler();

		private bool isIndexerCached = false;
        private int[] cachedColIndices, cachedRowOffsets;

		public CsrMatrixAssembler(bool isMatrixSymmetric)
		{
			this.isMatrixSymmetric = isMatrixSymmetric;
		}

		/// <summary>
		/// Governs how non-structural zeros will be handled.
		/// If negative, then no entries will be dropped. If zero, then stored entries that are exactly 0 will be dropped.
		/// If positive, then entries Aij with |Aij| &lt; <see cref="DropEntryTolerance"/> * max|Aij| will be dropped (A is the assembled matrix).
		/// </summary>
		public double DropEntryTolerance { get; set; } = -1;

		/// <summary>
		/// Sorting the columns of each row in the CSR storage format helps multiple other sparse matrix algorithms. 
		/// It may also increase performance of the matrix-vector multiplications. 
		/// It is recommended to set it to true, especially for iterative linear system solvers.
		/// </summary>
		public bool SortColsOfEachRow { get; set; } = true;

		public CsrMatrix CreateEmptyMatrix(ISubdomainFreeDofOrdering dofOrdering) =>
			CsrMatrix.CreateFromArrays(dofOrdering.NumFreeDofs, dofOrdering.NumFreeDofs, Array.Empty<double>(), Array.Empty<int>(), new int[dofOrdering.NumFreeDofs + 1], true);

		public CsrMatrix BuildGlobalMatrix(ISubdomainFreeDofOrdering dofOrdering, IEnumerable<IElementType> elements, 
            IElementMatrixProvider matrixProvider)
        {
			int numFreeDofs = dofOrdering.NumFreeDofs;
            var subdomainMatrix = DokRowMajor.CreateEmpty(numFreeDofs, numFreeDofs);

			// Assemble element matrices
			if (isMatrixSymmetric)
			{
				foreach (IElementType element in elements)
				{
					(int[] elementDofIndices, int[] subdomainDofIndices) = dofOrdering.MapFreeDofsElementToSubdomain(element);
					IMatrix elementMatrix = matrixProvider.Matrix(element);
					subdomainMatrix.AddSubmatrixSymmetric(elementMatrix, elementDofIndices, subdomainDofIndices);
				}
			}
			else
			{
				foreach (IElementType element in elements)
				{
					(int[] elementDofIndices, int[] subdomainDofIndices) = dofOrdering.MapFreeDofsElementToSubdomain(element);
					IMatrix elementMatrix = matrixProvider.Matrix(element);
					subdomainMatrix.AddSubmatrix(elementMatrix, elementDofIndices, subdomainDofIndices, elementDofIndices, subdomainDofIndices);
				}
			}

			// Possibly drop negligible entries
			if (DropEntryTolerance >= 0)
			{
				double tol = 0.0;
				if (DropEntryTolerance > 0)
				{
					tol = DropEntryTolerance * subdomainMatrix.ReduceMaxAbs();
				}

				subdomainMatrix.DropEntriesBelowMagnitude(tol, canDropDiagonalEntries: false);
			}

			// Convert to CSR
			(double[] values, int[] colIndices, int[] rowOffsets) = subdomainMatrix.BuildCsrArrays(SortColsOfEachRow);
            if (!isIndexerCached)
            {
                cachedColIndices = colIndices;
                cachedRowOffsets = rowOffsets;
                isIndexerCached = true;
            }
            else
            {
                Debug.Assert(Utilities.AreEqual(cachedColIndices, colIndices));
                Debug.Assert(Utilities.AreEqual(cachedRowOffsets, rowOffsets));
            }
			return CsrMatrix.CreateFromArrays(numFreeDofs, numFreeDofs, values, cachedColIndices, cachedRowOffsets, false);
        }

        //public (CsrMatrix matrixFreeFree, IMatrixView matrixFreeConstr, IMatrixView matrixConstrFree,
        //    IMatrixView matrixConstrConstr) BuildGlobalSubmatrices(
        //    ISubdomainFreeDofOrdering freeDofOrdering, ISubdomainConstrainedDofOrdering constrainedDofOrdering,
        //    IEnumerable<IElement> elements, IElementMatrixProvider matrixProvider)
        //{
        //    int numFreeDofs = freeDofOrdering.NumFreeDofs;
        //    var subdomainMatrix = DokRowMajor.CreateEmpty(numFreeDofs, numFreeDofs);

        //    //TODO: also reuse the indexers of the constrained matrices.
        //    constrainedAssembler.InitializeNewMatrices(freeDofOrdering.NumFreeDofs, constrainedDofOrdering.NumConstrainedDofs);

        //    // Process the stiffness of each element
        //    foreach (IElement element in elements)
        //    {
        //        (int[] elementDofsFree, int[] subdomainDofsFree) = freeDofOrdering.MapFreeDofsElementToSubdomain(element);
        //        (int[] elementDofsConstrained, int[] subdomainDofsConstrained) =
        //            constrainedDofOrdering.MapConstrainedDofsElementToSubdomain(element);

        //        IMatrix elementMatrix = matrixProvider.Matrix(element);
        //        subdomainMatrix.AddSubmatrixSymmetric(elementMatrix, elementDofsFree, subdomainDofsFree);
        //        constrainedAssembler.AddElementMatrix(elementMatrix, elementDofsFree, subdomainDofsFree,
        //            elementDofsConstrained, subdomainDofsConstrained);
        //    }

        //    // Create and cache the CSR arrays for the free dofs.
        //    (double[] values, int[] colIndices, int[] rowOffsets) = subdomainMatrix.BuildCsrArrays(sortColsOfEachRow);
        //    if (!isIndexerCached)
        //    {
        //        cachedColIndices = colIndices;
        //        cachedRowOffsets = rowOffsets;
        //        isIndexerCached = true;
        //    }
        //    else
        //    {
        //        Debug.Assert(Utilities.AreEqual(cachedColIndices, colIndices));
        //        Debug.Assert(Utilities.AreEqual(cachedRowOffsets, rowOffsets));
        //    }

        //    // Create the free and constrained matrices. 
        //    subdomainMatrix = null; // Let the DOK be garbaged collected early, in case there isn't sufficient memory.
        //    var matrixFreeFree = 
        //        CsrMatrix.CreateFromArrays(numFreeDofs, numFreeDofs, values, cachedColIndices, cachedRowOffsets, false);
        //    (CsrMatrix matrixConstrFree, CsrMatrix matrixConstrConstr) = constrainedAssembler.BuildMatrices();
        //    return (matrixFreeFree, matrixConstrFree, matrixConstrFree.TransposeToCSC(false), matrixConstrConstr);
        //}

		public ISubdomainMatrixAssembler<CsrMatrix> Clone()
		{
			var clone = new CsrMatrixAssembler(isMatrixSymmetric);
			clone.DropEntryTolerance = this.DropEntryTolerance;
			clone.SortColsOfEachRow = this.SortColsOfEachRow;
			return clone;
		}

		public void HandleDofOrderingWasModified()
        {
            //TODO: perhaps the indexer should be disposed altogether. Then again it could be in use by other matrices.
            cachedColIndices = null;
            cachedRowOffsets = null;
            isIndexerCached = false;
        }
    }
}
