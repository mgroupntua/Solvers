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

	public static class SaAmgStandaloneSolverTests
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
			mgBuilder.ResidualTolerance = 1E-8;

			// Setup multigrid solver
			var solverBuilder = new SaAmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			solverBuilder.ConfigureForElasticity2D(translationDofs, centroid);
			StandaloneMultigridSolver solver = solverBuilder.BuildStandaloneSolver(model);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			// Print data
			//PrintUtilities.PrintResidualHistory(solver);
			//((SolverLogger)(solver.Logger)).WriteAggregatesToConsole(); // durations

			// Check correctness
			LinearStaticAnalysisUtilities.AssertCorrectSolution(solver.LinearSystem, 1E-5);

			// Check convergence
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 56);
			double[] residualNormsExpected =
			[
				1044.4659357341866, 1647.1645511475438, 802.29028239249601, 475.81547353646687, 302.42966943045519, 199.00939387300193, 133.67189630050061, 90.979276824037271, 62.484498679784224, 43.197233539593419, 30.015056608509894, 20.941915058308211, 14.663348162589049, 10.29977402194347, 7.2559564206720983, 5.1258003480340175, 3.6305652073054206, 2.5780177431983762, 1.8350683798526064, 1.3092644876921029, 0.93618617594822962, 0.67081694373457712, 0.48161138928379293, 0.34640319037642547, 0.24957409234595998, 0.18008991316301196, 0.13013440215293109, 0.094156431099505541, 0.068203672355792333, 0.04945534689586472, 0.035893658895395884, 0.026072107374610479, 0.018951656358086707, 0.01378457248751253, 0.010031840599106424, 0.0073043019467780562, 0.0053205978074263062, 0.0038770521661233037, 0.0028260577153495334, 0.0020605338294153344, 0.001502731252062786, 0.0010961533022868131, 0.00079971820216197915, 0.00058353569706293411, 0.00042584647302402524, 0.00031080329265908296, 0.00022685992473392441, 0.00016560119806670383, 0.00012089197190466038, 8.8258190515210183e-05, 6.4436511008013185e-05, 4.7046368417049387e-05, 3.4350434772414517e-05, 2.5081258423947141e-05, 1.8313689566828086e-05, 1.3372416126744779e-05, 9.7644510913699222e-06
			];
			ResidualNormHistory residualHistory = ((SolverLogger)solver.Logger).GetResidualHistory(analysisStep: 0);
			AssertUtilities.AssertEqualResidualHistories(residualNormsExpected, residualHistory, tolerance: 1E-5);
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
			mgBuilder.ResidualTolerance = 1E-7;

			// Setup multigrid solver
			var solverBuilder = new SaAmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			solverBuilder.ConfigureForElasticity3D(translationDofs, centroid);
			StandaloneMultigridSolver solver = solverBuilder.BuildStandaloneSolver(model);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			//PrintResidualHistory(solver.Logger);

			// Checks
			Model refModel = Cantilever3DElasticityProblem.CreateModel(numElementsY);
			LinearStaticAnalysisUtilities.AssertEqualResultsAsDirectSolver(solution, refModel, 1E-7, 1E-5);
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 80);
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
