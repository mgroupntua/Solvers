namespace MGroup.Solvers.Multigrid.Geometric.OperatorHierarchy
{
	using System;
	using System.Collections.Generic;
	using System.Runtime.CompilerServices;
	using System.Text;

	using MGroup.LinearAlgebra.Matrices;
	using MGroup.LinearAlgebra.Matrices.Builders;
	using MGroup.Solvers.Multigrid.Algorithms;
	using MGroup.Solvers.Multigrid.GalerkinProducts;
	using MGroup.Solvers.Multigrid.Geometric.Grids;
	using MGroup.Solvers.Multigrid.Geometric.Prolongations;
	using MGroup.Solvers.Multigrid.Logging;
	using MGroup.Solvers.Multigrid.Restriction;

	public class GmgOperatorHierarchyGalerkin : IMultigridOperatorHierarchy
	{
		private readonly IGridHierarchy gridHierarchy;
		private readonly IGeometricProlongationStrategy prolongationStrategy;
		private readonly IRestrictionStrategy restrictionStrategy;
		private readonly GalerkinProductCsr galerkinProductStrategy = new GalerkinProductCsr(dropNumericalZeros: true);
		private readonly IFreeDofProvider freeDofProvider;

		// Necessary
		private readonly List<CsrMatrix> prolongationsPerLevel = new();
		private readonly List<CsrMatrix> restrictionsPerLevel = new();
		private readonly List<CsrMatrix> systemMatricesPerLevel = new();

		// Optional
		private readonly List<int[]> freeDofMapPerLevel = new();

		public GmgOperatorHierarchyGalerkin(IGridHierarchy gridHierarchy, IFreeDofProvider freeDofProvider, IGeometricProlongationStrategy prolongationStrategy, IRestrictionStrategy restrictionStrategy)
		{
			this.gridHierarchy = gridHierarchy;
			this.prolongationStrategy = prolongationStrategy;
			this.restrictionStrategy = restrictionStrategy;
			this.freeDofProvider = freeDofProvider;
		}

		public int NumLevels => gridHierarchy.NumLevels;

		public void BuildOperators(CsrMatrix finestLevelSystemMatrix, IMultigridSolverLogger logger)
		{
			Clear();
			var hierarchyLog = new MultigridOperatorHierarchyLog();
			LoggerTimer timer = logger.CreateTimer();

			systemMatricesPerLevel.Add(finestLevelSystemMatrix);
			hierarchyLog.LogSystemMatrix(finestLevelSystemMatrix);

			timer.StartTask("Indentify free dofs at level 0");
			freeDofMapPerLevel.Add(freeDofProvider.FindFreeDofs());
			timer.EndCurrentTask();

			for (int lvl = 0; lvl < gridHierarchy.NumLevels - 1; lvl++)
			{
				// Prolongation matrix without taking into account the constrained dofs
				IUniformGrid fineGrid = gridHierarchy.GetGridAtLevel(lvl);
				IUniformGrid coarseGrid = gridHierarchy.GetGridAtLevel(lvl + 1);
				DokRowMajor prolongationReference = prolongationStrategy.CreateProlongationMatrix(fineGrid, coarseGrid);

				// Keep only the free dofs for the fine and coarse grid
				timer.StartTask($"Indentify free dofs at level {lvl+1}");
				int[] freeDofsFine = freeDofMapPerLevel[lvl];
				int[] freeDofsCoarse = FindFreeDofsCoarse(prolongationReference, freeDofsFine);
				freeDofMapPerLevel.Add(freeDofsCoarse);
				timer.EndCurrentTask();

				timer.StartTask($"Calculate prolongation matrix at level {lvl}");
				DokRowMajor prolongationFreeDok = prolongationReference.GetSubmatrix(freeDofsFine, freeDofsCoarse);
				CsrMatrix P = prolongationFreeDok.BuildCsrMatrix(true);
				prolongationsPerLevel.Add(P);
				timer.EndCurrentTask();
				hierarchyLog.LogProlongation(P);

				// Restriction matrix
				timer.StartTask($"Calculate restriction matrix at level {lvl}");
				CsrMatrix R = restrictionStrategy.CalcRestrictionMatrix(prolongationsPerLevel[lvl]);
				restrictionsPerLevel.Add(R);
				timer.EndCurrentTask();
				hierarchyLog.LogRestriction(R);

				// System matrix (with Galerkin product)
				timer.StartTask($"Calculate system matrix at level {lvl+1}");
				CsrMatrix Af = systemMatricesPerLevel[lvl];
				CsrMatrix Ac = galerkinProductStrategy.CalcProduct(R, Af, P);
				systemMatricesPerLevel.Add(Ac);
				timer.EndCurrentTask();
				hierarchyLog.LogSystemMatrix(Ac);
			}

			logger.LogOperatorHierarchy(hierarchyLog);
		}

		public void Clear()
		{
			prolongationsPerLevel.Clear();
			restrictionsPerLevel.Clear();
			systemMatricesPerLevel.Clear();
			freeDofMapPerLevel.Clear();
		}

		public CsrMatrix GetProlongation(int level)
		{
			CheckFineLevel(level);
			return prolongationsPerLevel[level];
		}

		public CsrMatrix GetRestriction(int level)
		{
			CheckFineLevel(level);
			return restrictionsPerLevel[level];
		}

		public CsrMatrix GetSystemMatrix(int level) => systemMatricesPerLevel[level];

		[MethodImpl(MethodImplOptions.AggressiveInlining)]
		private void CheckFineLevel(int level)
		{
			if (level >= NumLevels - 1) throw new ArgumentException("This data is stored only for levels corresponding to fine-grids");
		}

		private int[] FindFreeDofsCoarse(DokRowMajor prolongation, int[] freeDofsFine)
		{
			DokRowMajor_SubmatrixView prolongationFreeAll = prolongation.ViewSubmatrix(freeDofsFine);
			int[] nnzOfColumns = prolongationFreeAll.CountNonZerosOfColumns();
			int numColumns = prolongation.NumColumns;
			var freeDofsCoarse = new List<int>(numColumns);
			for (int col = 0; col < numColumns; col++)
			{
				if (nnzOfColumns[col] > 0)
				{
					freeDofsCoarse.Add(col);
				}
			}
			return freeDofsCoarse.ToArray();
		}
	}
}
