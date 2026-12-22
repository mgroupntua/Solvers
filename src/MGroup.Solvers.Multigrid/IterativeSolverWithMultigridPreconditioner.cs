namespace MGroup.Solvers.Multigrid
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Text;

	using MGroup.LinearAlgebra.Iterative;
	using MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient;
	using MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient.Logging;
	using MGroup.LinearAlgebra.Matrices;
	using MGroup.MSolve.DataStructures;
	using MGroup.MSolve.Solution;
	using MGroup.MSolve.Solution.AlgebraicModel;
	using MGroup.MSolve.Solution.LinearSystem;
	using MGroup.Solvers.LinearSystem;
	using MGroup.Solvers.Logging;
	using MGroup.Solvers.Multigrid.Algorithms;
	using MGroup.Solvers.Multigrid.Logging;

	public class IterativeSolverWithMultigridPreconditioner : ISolver
	{
		private readonly GlobalAlgebraicModel<CsrMatrix> algebraicModel;
		private readonly IMultigridAlgorithm multigrid;
		private readonly PcgAlgorithm pcg;
		private readonly ResidualNormLogger pcgLogger;
		private readonly MultigridPreconditioner preconditioner;
		private MultigridSolverLogger solverLogger;

		private bool isInitialized = false;
		private bool systemMatrixHasChanged = true;

		public IterativeSolverWithMultigridPreconditioner(GlobalAlgebraicModel<CsrMatrix> algebraicModel, IMultigridAlgorithm multigrid, PcgAlgorithm.Factory pcgBuilder)
		{
			this.algebraicModel = algebraicModel;
			this.multigrid = multigrid;
			this.preconditioner = new MultigridPreconditioner(multigrid);

			// Use specif convergence and logging in PCG
			pcgBuilder.Convergence = new PureResidualConvergence();
			pcgBuilder.Logger = new ResidualNormLogger();
			this.pcg = pcgBuilder.Build();

			Name = "PCG solver with " + multigrid.Name + " preconditioner";
			solverLogger = new MultigridSolverLogger(Name);

			pcgLogger = (ResidualNormLogger)(pcg.Logger);

			LinearSystem = algebraicModel.LinearSystem;
			LinearSystem.Observers.Add(this);
		}

		public IAlgebraicModel AlgebraicModel => algebraicModel;

		IGlobalLinearSystem ISolver.LinearSystem => LinearSystem;

		public ISolverLogger Logger => solverLogger;

		public GlobalLinearSystem<CsrMatrix> LinearSystem { get; set; }

		public string Name { get; }

		public void HandleMatrixWillBeSet()
		{
			systemMatrixHasChanged = true;
		}

		public void Initialize()
		{
			throw new NotImplementedException("This method is not called by all analyzers. At least not by Linear or Static");
		}

		public void PreventFromOverwrittingSystemMatrices() { }

		public void Solve()
		{
			if (!isInitialized)
			{
				multigrid.Initialize();
				isInitialized = true;
			}

			if (systemMatrixHasChanged)
			{
				multigrid.PrepareForNewLinearSystemMatrix(LinearSystem.Matrix);
			}

			var watch = new Stopwatch();
			watch.Start();

			IReadOnlyMatrix finestMatrix = LinearSystem.Matrix;
			IterativeStatistics stats = pcg.Solve(finestMatrix, preconditioner, LinearSystem.RhsVector, LinearSystem.Solution, true);

			watch.Stop();
			solverLogger.LogIterativeAlgorithm(stats.NumIterationsRequired, stats.ResidualNormRatioEstimation);
			solverLogger.LogTaskDuration("Execution of cycles", watch.ElapsedMilliseconds);
			solverLogger.LogResidualHistory(new ResidualNormHistory(pcgLogger.ResidualNorms, isInitialResidualStored: true));

			if (!stats.HasConverged)
			{
				throw new IterativeSolverNotConvergedException(Name + " did not converge to a solution. PCG algorithm run for"
					+ $" {stats.NumIterationsRequired} iterations and the residual norm ratio was"
					+ $" {stats.ResidualNormRatioEstimation}");
			}
		}
	}
}
