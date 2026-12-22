namespace MGroup.Solvers.Multigrid.Tests.Utilities
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient;
	using MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient.Logging;
	using MGroup.LinearAlgebra.Vectors;
	using MGroup.MSolve.Discretization.Entities;
	using MGroup.MSolve.Solution;
	using MGroup.Solvers.Iterative;
	using MGroup.Solvers.Logging;

	public static class PrintUtilities
	{
		public static void PrintResidualHistory(ISolver solver)
		{
			var logger = (SolverLogger)(solver.Logger);
			ResidualNormHistory residualHistory = logger.GetResidualHistory(analysisStep: 0);
			Console.WriteLine("");
			Console.WriteLine("*****");
			Console.WriteLine("Linear system size = " + solver.LinearSystem.Solution.Length);
			int numCycles;
			if (residualHistory.IsInitialResidualStored)
			{
				numCycles = residualHistory.GetAllResiduals().Length - 1;
				Console.WriteLine($"Converged after {numCycles} cycles");
				Console.WriteLine("Residual norm history (including norm(rhs)):");
			}
			else
			{
				numCycles = residualHistory.GetAllResiduals().Length;
				Console.WriteLine($"Converged after {numCycles} cycles");
				Console.WriteLine("Residual norm history (without norm(rhs)):");
			}

			double[] residuals = residualHistory.GetAllResiduals();
			for (int i = 0; i < residuals.Length; i++)
			{
				Console.WriteLine(residuals[i]);
			}
		}

		public static void PrintResidualHistory(ISolver solver, PcgAlgorithm pcg)
		{
			var logger = (SolverLogger)(solver.Logger);
			Console.WriteLine("");
			Console.WriteLine("*****");
			Console.WriteLine("Linear system size = " + solver.LinearSystem.Solution.Length);
			Console.WriteLine(pcg.Logger.Report());
		}

		public static void SolveWithDiagonalPcgAndPrint(Model model)
		{
			var pcgBuilder = new PcgAlgorithm.Factory();
			pcgBuilder.ResidualTolerance = 1E-8;
			pcgBuilder.Logger = new ResidualNormRatioLogger();
			PcgAlgorithm pcg = pcgBuilder.Build();

			var solverBuilder = new PcgSolver.Factory();
			solverBuilder.PcgAlgorithm = pcg;
			var algebraicModel = solverBuilder.BuildAlgebraicModel(model);
			PcgSolver solver = solverBuilder.BuildSolver(algebraicModel);

			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, algebraicModel, solver);
			PrintUtilities.PrintResidualHistory(solver, pcg);
		}
	}
}
