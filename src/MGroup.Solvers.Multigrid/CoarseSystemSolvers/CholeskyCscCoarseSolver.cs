namespace MGroup.Solvers.Multigrid.CoarseSystemSolvers
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Text;

	using MGroup.LinearAlgebra.Commons;
	using MGroup.LinearAlgebra.Exceptions;
	using MGroup.LinearAlgebra.Implementations;
	using MGroup.LinearAlgebra.Matrices;
	using MGroup.LinearAlgebra.Reordering;
	using MGroup.LinearAlgebra.Triangulation;
	using MGroup.LinearAlgebra.Vectors;

	public class CholeskyCscCoarseSolver : ICoarseSystemSolver
	{
		private readonly IImplementationProvider provider;
		private readonly IReorderingAlgorithm reorderingAlgorithm;

		private ICholeskySymmetricCsc? factorization;
		private Permutation? permutation;
		private Permutation? permutationInverse;
		private Vector? rhsPermuted;
		private Vector? solutionPermuted;

		public CholeskyCscCoarseSolver(IImplementationProvider provider, IReorderingAlgorithm? reorderingAlgorithm = null, double? factorizationTolerance = null)
		{
			this.provider = provider;
			
			if (reorderingAlgorithm is not null)
			{
				this.reorderingAlgorithm = reorderingAlgorithm;
			}
			else
			{
				this.reorderingAlgorithm = new AmdSymmetricOrdering(provider);
			}

			if (factorizationTolerance is not null)
			{
				throw new NotImplementedException();
			}
		}

		~CholeskyCscCoarseSolver()
		{
			ReleaseResources();
		}

		public void Clear()
		{
			ReleaseResources();
			permutation = null;
			permutationInverse = null;
			rhsPermuted = null;
			solutionPermuted = null;
		}

		public void Dispose()
		{
			ReleaseResources();
			GC.SuppressFinalize(this);
		}

		public void Initialize(IReadOnlyMatrix coarseMatrix)
		{
			if (coarseMatrix is CsrMatrix csrMatrix)
			{
				SymmetricCscMatrix symCscMatrix = Conversions.CsrToSymmetricCsc(csrMatrix);

				// Reordering
				permutation = reorderingAlgorithm.FindPermutation(symCscMatrix.NumRows, symCscMatrix.RawRowIndices, symCscMatrix.RawColOffsets);
				permutationInverse = permutation.Invert();
				SymmetricCscMatrix reorderedMatrix = symCscMatrix.PermuteRowsAndCols(permutation);

				// Factorization
				factorization = provider.CreateCholeskyTriangulation(); //TODO: there must be a way to control the factorization tolerance
				factorization.Factorize(reorderedMatrix);

				// Work arrays/vectors
				rhsPermuted = Vector.CreateZero(coarseMatrix.NumRows);
				solutionPermuted = Vector.CreateZero(coarseMatrix.NumColumns);
			}
			else
			{
				throw new InvalidSparsityPatternException("The coarse linear system matrix must be in CSR format.");
			}
		}

		public void Solve(Vector rhs, Vector solution)
		{
			Debug.Assert((factorization != null) && (permutation != null) && (permutationInverse != null) && (rhsPermuted != null) && (solutionPermuted != null));
			permutation.PermuteVectorIntoResult(rhs, rhsPermuted);
			factorization.SolveLinearSystem(rhsPermuted, solutionPermuted);
			permutationInverse.PermuteVectorIntoResult(solutionPermuted, solution);
		}

		private void ReleaseResources()
		{
			if (factorization != null)
			{
				factorization.Dispose();
				factorization = null;
			}
		}
	}
}
