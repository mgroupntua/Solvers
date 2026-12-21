namespace MGroup.Solvers.Multigrid.Geometric.Prolongations
{
	using System;
	using System.Collections.Generic;
	using System.Text;

	using MGroup.LinearAlgebra.Matrices.Builders;
	using MGroup.Solvers.Multigrid.Geometric.Grids;

	public class Prolongation1DStrategy : IGeometricProlongationStrategy
	{
		private readonly int numDofsPerNode;
		private double tolerance;

		public Prolongation1DStrategy(int numDofsPerNode, double tolerance = 1E-12)
		{
			if (numDofsPerNode < 1) throw new ArgumentException("There must be at least 1 dof per node.");
			if (tolerance <= 0) throw new ArgumentException("Tolerance must be positive");

			this.numDofsPerNode = numDofsPerNode;
			this.tolerance = tolerance;
		}

		public DokRowMajor CreateProlongationMatrix(IUniformGrid fineGrid, IUniformGrid coarseGrid)
		{
			if (fineGrid.Dimension != 1 || coarseGrid.Dimension != 1)
			{
				throw new ArgumentException("The fine and coarse grids must be 1D");
			}

			return CreateProlongationMatrix(fineGrid.NumNodesPerAxis[0], coarseGrid.NumNodesPerAxis[0]);
		}

		public DokRowMajor CreateProlongationMatrix(int numNodesFinePerAxis, int numNodesCoarsePerAxis)
		{
			DokRowMajor P = CreateProlongationMatrixScalar(numNodesFinePerAxis, numNodesCoarsePerAxis);
			if (numDofsPerNode > 1)
			{
				return P.KroneckerProductThisTimesIdentity(numDofsPerNode);
			}
			else
			{
				return P;
			}
		}

		private DokRowMajor CreateProlongationMatrixScalar(int numNodesFinePerAxis, int numNodesCoarsePerAxis)
		{
			var nf = numNodesFinePerAxis;
			var nc = numNodesCoarsePerAxis;
			ProlongationUtilities.CheckGrids1D(nf, nc);

			// Initialize
			var dxf = 1.0 / (nf - 1); // length of fine element, scaled so that domain length = 1
			var dxc = 1.0 / (nc - 1); // length of caorse element, scaled so that domain length = 1
			var prolongation = DokRowMajor.CreateEmpty(nf, nc);

			// Go over each node
			for (var i = 0; i < nf; i++)
			{
				// i = index of fine node. I = index of coarse node.
				var x = i * dxf; // global coordinate (scaled) of fine node

				// The coarse element that contains x has coarse nodes I1, I2. These are the coarse-grid neighbors of the fine node. If the fine node coincides with a coarse node, then the coarse element will be chosen so that the fine node coincides with the left neighbor
				var I1 = (int)Math.Floor(x / dxc);
				if (I1 >= nc)
				{
					// If the fine node lies on the right boundary, then choose the coarse element so that the fine node coincides with the right neighbor. Otherwise we will go outside the domain.
					I1 = nc - 2;
				}

				var I2 = I1 + 1;

				// Find the local coordinate xi (ξ) inside the coarse element.
				var x1 = I1 * dxc; // global coordinate (scaled) of left neighbor
				var xi = (x - x1) / dxc; // xi = 0 if x coincides with I1. xi = 1 if x coincides with I2.

				// Loop over the neighbors
				for (var I = I1; I <= I2; I++)
				{
					double w;
					if (I == I1)
					{
						w = 1 - xi; // Weight for I1 neighbor = shape function
					}
					else
					{
						w = xi; // Weight for I2 neighbor = shape function
					}

					// Store the weight in the prolongation matrix
					if (w > tolerance)
					{
						prolongation[i, I] = w;
					}
					else if (w < -tolerance)
					{
						throw new Exception($"Negative weight at P[{i},{I}]");
					}
					// else do nothing: Do not store zeros (fine node coincides with coarse node)
				}
			}

			return prolongation;
		}
	}
}
