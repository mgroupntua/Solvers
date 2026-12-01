namespace MGroup.Solvers.Multigrid.Tests.Utilities
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using CSparse.Factorization;

	using MGroup.Constitutive.Structural;
	using MGroup.LinearAlgebra.Matrices;
	using MGroup.LinearAlgebra.Vectors;
	using MGroup.MSolve.Discretization.Entities;
	using MGroup.MSolve.Solution;
	using MGroup.MSolve.Solution.AlgebraicModel;
	using MGroup.MSolve.Solution.LinearSystem;
	using MGroup.NumericalAnalyzers;
	using MGroup.Solvers.Direct;
	using MGroup.Solvers.LinearSystem;
	using MGroup.Solvers.Multigrid.Tests.LinearAlgebraExtensions.Unchanged;

	using Xunit;

	public static class LinearStaticAnalysisUtilities
	{
		public static void AssertCorrectSolution(IGlobalLinearSystem linearSystem, double tolerance)
		{
			IVector Ax = linearSystem.Matrix.Multiply(linearSystem.Solution);
			IVector residual = linearSystem.RhsVector.Subtract(Ax);
			double norm = residual.Norm2();
			Assert.InRange(norm, 0, tolerance);
		}

		public static void AssertEqualResultsAsDirectSolver(IVector solution, Model model, double normTolerance, double entryWiseTolerance)
		{
			// Reference solution
			IVector refSolution = LinearStaticAnalysisUtilities.RunAnalysisWithReferenceSolver(model);

			// Check solution
			double normRelative = refSolution.Subtract(solution).Norm2() / refSolution.Norm2();
			Assert.InRange(normRelative, 0, normTolerance);

			var comparer = new MatrixComparer(entryWiseTolerance);
			comparer.AssertEqual(refSolution, solution);
		}

		public static void AssertConvergence(ISolver solver, double residualToleranceExpected, int numCyclesExpected)
		{
			int analysisStep = 0;
			int numCycles = solver.Logger.GetNumIterationsOfIterativeAlgorithm(analysisStep);
			double resTol = solver.Logger.GetResidualNormRatioOfIterativeAlgorithm(analysisStep);
			Assert.InRange(numCycles, 0, numCyclesExpected);
			Assert.InRange(resTol, 0, residualToleranceExpected);
		}

		public static IVector RunAnalysis(Model model, IAlgebraicModel algebraicModel, ISolver solver)
		{
			var watch = new Stopwatch();

			// Structural problem provider
			var problem = new ProblemStructural(model, algebraicModel);

			// Linear static analysis
			var childAnalyzer = new LinearAnalyzer(algebraicModel, solver, problem);
			var parentAnalyzer = new StaticAnalyzer(algebraicModel, problem, childAnalyzer);

			// Run the analysis
			watch.Start();
			parentAnalyzer.Initialize();
			watch.Stop();
			Console.WriteLine("Initialization duration (ms): " + watch.ElapsedMilliseconds);

			watch.Restart();
			parentAnalyzer.Solve();
			watch.Stop();
			Console.WriteLine("Solution duration (ms): " + watch.ElapsedMilliseconds);
			Console.WriteLine("Free dofs: " + solver.LinearSystem.RhsVector.Length);

			return algebraicModel.LinearSystem.Solution;
		}

		public static IVector RunAnalysisWithReferenceSolver(Model model)
		{
			(IAlgebraicModel algebraicModel, ISolver solver) = SetupReferenceDirectSolver(model);

			// Structural problem provider
			var problem = new ProblemStructural(model, algebraicModel);

			// Linear static analysis
			var childAnalyzer = new LinearAnalyzer(algebraicModel, solver, problem);
			var parentAnalyzer = new StaticAnalyzer(algebraicModel, problem, childAnalyzer);

			// Run the analysis
			parentAnalyzer.Initialize();
			parentAnalyzer.Solve();

			return algebraicModel.LinearSystem.Solution;
		}

		public static (IAlgebraicModel refAlgModel, ISolver refSolver) SetupReferenceDirectSolver(Model model)
		{
			var solverBuilder = new LdlSkylineSolver.Factory();
			GlobalAlgebraicModel<SkylineMatrix> algebraicModel = solverBuilder.BuildAlgebraicModel(model);
			ISolver solver = solverBuilder.BuildSolver(algebraicModel);
			return (algebraicModel, solver);
		}
	}
}
