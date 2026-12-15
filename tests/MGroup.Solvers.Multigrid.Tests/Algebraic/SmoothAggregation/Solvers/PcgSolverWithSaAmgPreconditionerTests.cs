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
			double[] residualNormsExpected =
			[
				1044.465935734187, 1994.9571925238438, 1104.6020302345507, 496.93487953013158, 170.31222302890291, 54.192380133916586, 21.158281629819331, 8.34220094462649, 2.079161588175753, 0.44379739192414369, 0.12681475977767837, 0.039536481721540076, 0.0095688514657668831, 0.0020089235983568551, 0.00057120840378014411, 0.0001359398402548515, 3.2638137500098474E-05, 7.0495933989547249E-06, 1.6759015198053333E-06, 4.6209358821542956E-07, 7.6780182806364025E-08
			];
			ResidualNormHistory residualHistory = ((SolverLogger)solver.Logger).GetResidualHistory(analysisStep: 0);
			AssertUtilities.AssertEqualResidualHistories(residualNormsExpected, residualHistory, tolerance: 1E-15);
		}

		[Fact]
		private static void TestCantilever3D()
		{
			int numElementsY = 8;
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
			pcgBuilder.ResidualTolerance = 1E-10;

			// Setup multigrid solver
			var solverBuilder = new SaAmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			solverBuilder.ConfigureForElasticity3D(translationDofs, centroid);
			IterativeSolverWithMultigridPreconditioner solver = solverBuilder.BuildPcgMultigridSolver(model, pcgBuilder);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			// Print data
			//PrintUtilities.PrintResidualHistory(solver);
			//((SolverLogger)(solver.Logger)).WriteAggregatesToConsole(); // durations

			// Check correctness
			LinearStaticAnalysisUtilities.AssertCorrectSolution(solver.LinearSystem, 1E-7);

			// Check convergence
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 22);
			double[] residualNormsExpected =
			[
				404.22604172722163, 785.77495279749928, 441.55016909759036, 187.22926040452046, 89.162552035050183, 31.872008207449042, 12.349924953426241, 8.7622552368743865, 4.654409181817396, 1.39382956468248, 0.44423474383362505, 0.13838343988990248, 0.034877149185510423, 0.0075823271639969, 0.0022958622914552355, 0.0006960079919191395, 0.0001872470970107217, 5.24869824674176E-05, 1.2262346057097714E-05, 2.5307426685328121E-06, 6.2729461045342578E-07, 1.6761085616285549E-07, 3.10813277728177E-08
			];
			ResidualNormHistory residualHistory = ((SolverLogger)solver.Logger).GetResidualHistory(analysisStep: 0);
			AssertUtilities.AssertEqualResidualHistories(residualNormsExpected, residualHistory, tolerance: 1E-15);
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
