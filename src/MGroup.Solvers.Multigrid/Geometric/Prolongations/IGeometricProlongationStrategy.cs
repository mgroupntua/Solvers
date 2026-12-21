namespace MGroup.Solvers.Multigrid.Geometric.Prolongations
{
	using System;
	using System.Collections.Generic;
	using System.Text;

	using MGroup.LinearAlgebra.Matrices.Builders;
	using MGroup.Solvers.Multigrid.Geometric.Grids;

	public interface IGeometricProlongationStrategy
	{
		DokRowMajor CreateProlongationMatrix(IUniformGrid fineGrid, IUniformGrid coarseGrid);
	}
}
