namespace MGroup.Solvers.Multigrid.Tests.Algebraic.SmoothAggregation.Solvers
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.Constitutive.Structural;
	using MGroup.LinearAlgebra.Implementations.Managed;
	using MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient;
	using MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient.Logging;
	using MGroup.LinearAlgebra.Matrices;
	using MGroup.LinearAlgebra.Vectors;
	using MGroup.MSolve.Discretization.Dofs;
	using MGroup.MSolve.Discretization.Entities;
	using MGroup.MSolve.Solution;
	using MGroup.MSolve.Solution.AlgebraicModel;
	using MGroup.NumericalAnalyzers;
	using MGroup.Solvers.Direct;
	using MGroup.Solvers.Iterative;
	using MGroup.Solvers.LinearAlgebraExtensions.Iterative.Stationary;
	using MGroup.Solvers.LinearAlgebraExtensions.Iterative.Stationary.CSR;
	using MGroup.Solvers.LinearAlgebraExtensions.Reordering;
	using MGroup.Solvers.LinearSystem;
	using MGroup.Solvers.Logging;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.Aggregates;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.ConnectionStrength;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.NearNullspaceCandidates;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.Smoothing;
	using MGroup.Solvers.Multigrid.CoarseSystemSolvers;
	using MGroup.Solvers.Multigrid.CycleSchedules;
	using MGroup.Solvers.Multigrid.Geometric;
	using MGroup.Solvers.Multigrid.Geometric.Grids;
	using MGroup.Solvers.Multigrid.Geometric.OperatorHierarchy;
	using MGroup.Solvers.Multigrid.Geometric.Prolongations;
	using MGroup.Solvers.Multigrid.Logging;
	using MGroup.Solvers.Multigrid.Restriction;
	using MGroup.Solvers.Multigrid.Smoothing;
	using MGroup.Solvers.Multigrid.Tests.Examples;
	using MGroup.Solvers.Multigrid.Tests.LinearAlgebraExtensions.Unchanged;
	using MGroup.Solvers.Multigrid.Tests.TestOptions;
	using MGroup.Solvers.Multigrid.Tests.Utilities;

	using Xunit;

	public static class PcgSolverWithSaAmgPreconditionerTests
	{
		[Fact]
		private static void TestCantilever2D()
		{
			int numElementsY = 32;
			Model model = Cantilever2DElasticityProblem.CreateModel(numElementsY);
			double[] centroid = Cantilever2DElasticityProblem.Centroid;
			IDofType[] translationDofs = [StructuralDof.TranslationX, StructuralDof.TranslationY];

			// Setup multigrid algorithm
			var mgBuilder = new SaAmgAlgorithm.Builder(numLevelsRequested: 4, maxCycles: 100);
			mgBuilder.StrengthOfConnection = new SymmetricStrengthOfConnection(theta: 0.0);
			mgBuilder.Aggregation = new StandardAggregation();
			mgBuilder.SetNullspaceCandidatesRelaxationAll(new StationaryIterationCandidatesRelaxation(new SgsIterationCsr(), numSteps: 4));
			mgBuilder.NullspaceCandidatesFitting = new BlockCandidatesFitting(orthonormalizationTolerance: 1E-10);
			IJacobiWeightingStrategy weighting = new GershgorinJacobiWeighting(dampingFactor: 4.0 / 3);
			mgBuilder.ProlongationSmoothing = new JacobiProlongationSmoothing(weighting, degree: 1);
			mgBuilder.RestrictionStrategy = new UnscaledTransposeRestriction();
			mgBuilder.SetSmoothers(new StationaryIterationSmoother(new SgsIterationCsr(), numSteps: 1));
			mgBuilder.CoarsestSystemSolver = new CholeskyCscCoarseSolver(mgBuilder.LinearAlgebraProvider, new AmdSymmetricOrdering());
			mgBuilder.CycleSchedule = new VCycleSchedule();
			mgBuilder.DiscardIntermediateHierarchyData = true;

			// Setup PCG
			var pcgBuilder = new PcgAlgorithm.Factory();
			pcgBuilder.ResidualTolerance = 1E-10;

			// Setup multigrid solver
			var solverBuilder = new SaAmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			solverBuilder.ConfigureForElasticity2D(translationDofs, centroid);
			IterativeSolverWithMultigridPreconditioner solver = solverBuilder.BuildPcgMultigridSolver(model, pcgBuilder);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			// Print data
			//PrintUtilities.PrintResidualHistory(solver);
			//((SolverLogger)(solver.Logger)).WriteAggregatesToConsole(); // durations

			// Check correctness
			LinearStaticAnalysisUtilities.AssertCorrectSolution(solver.LinearSystem, 1E-7);

			// Check convergence
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 20);
		}

		[Fact]
		private static void TestCantilever3D()
		{
			int numElementsY = 16;
			Model model = Cantilever3DElasticityProblem.CreateModel(numElementsY);
			double[] centroid = Cantilever3DElasticityProblem.Centroid;
			IDofType[] translationDofs = [StructuralDof.TranslationX, StructuralDof.TranslationY, StructuralDof.TranslationZ];

			// Setup multigrid algorithm
			var mgBuilder = new SaAmgAlgorithm.Builder(numLevelsRequested: 3, maxCycles: 100);
			mgBuilder.StrengthOfConnection = new SymmetricStrengthOfConnection(theta: 0.0);
			mgBuilder.Aggregation = new StandardAggregation();
			mgBuilder.SetNullspaceCandidatesRelaxationAll(new StationaryIterationCandidatesRelaxation(new SgsIterationCsr(), numSteps: 4));
			mgBuilder.NullspaceCandidatesFitting = new BlockCandidatesFitting(orthonormalizationTolerance: 1E-10);
			IJacobiWeightingStrategy weighting = new GershgorinJacobiWeighting(dampingFactor: 4.0 / 3);
			mgBuilder.ProlongationSmoothing = new JacobiProlongationSmoothing(weighting, degree: 1);
			mgBuilder.RestrictionStrategy = new UnscaledTransposeRestriction();
			mgBuilder.SetSmoothers(new StationaryIterationSmoother(new SgsIterationCsr(), numSteps: 1));
			mgBuilder.CoarsestSystemSolver = new CholeskyCscCoarseSolver(mgBuilder.LinearAlgebraProvider, new AmdSymmetricOrdering());
			mgBuilder.CycleSchedule = new VCycleSchedule();
			mgBuilder.DiscardIntermediateHierarchyData = true;

			// Setup PCG
			var pcgBuilder = new PcgAlgorithm.Factory();
			pcgBuilder.ResidualTolerance = 1E-8;

			// Setup multigrid solver
			var solverBuilder = new SaAmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			solverBuilder.ConfigureForElasticity3D(translationDofs, centroid);
			IterativeSolverWithMultigridPreconditioner solver = solverBuilder.BuildPcgMultigridSolver(model, pcgBuilder);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			// Checks
			Model refModel = Cantilever3DElasticityProblem.CreateModel(numElementsY);
			LinearStaticAnalysisUtilities.AssertEqualResultsAsDirectSolver(solution, refModel, 1E-7, 1E-5);
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 10);
		}

		private static void PrintResidualHistory(ISolverLogger solverLogger)
		{
			var logger = (SolverLogger)solverLogger;
			ResidualNormHistory residualHistory = logger.GetResidualHistory(analysisStep: 0);
			Debug.WriteLine("");
			Debug.WriteLine("*****");
			int numCycles;
			if (residualHistory.IsInitialResidualStored)
			{
				numCycles = residualHistory.GetAllResiduals().Length - 1;
				Debug.WriteLine($"Converged after {numCycles} cycles");
				Debug.WriteLine("Residual norm history (including norm(rhs)):");
			}
			else
			{
				numCycles = residualHistory.GetAllResiduals().Length;
				Debug.WriteLine($"Converged after {numCycles} cycles");
				Debug.WriteLine("Residual norm history (without norm(rhs)):");
			}

			double[] residuals = residualHistory.GetAllResiduals();
			for (int i = 0;  i < residuals.Length; i++)
			{
				Debug.WriteLine(residuals[i]);
			}
		}
	}
}
