namespace MGroup.Solvers.Multigrid.Tests.Geometric.Solvers
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.Constitutive.Structural;
	using MGroup.LinearAlgebra.Implementations.Managed;
	using MGroup.LinearAlgebra.Iterative.Stationary;
	using MGroup.LinearAlgebra.Iterative.Stationary.CSR;
	using MGroup.LinearAlgebra.Reordering;
	using MGroup.LinearAlgebra.Vectors;
	using MGroup.MSolve.Discretization.Dofs;
	using MGroup.MSolve.Discretization.Entities;
	using MGroup.Solvers.Logging;
	using MGroup.Solvers.Multigrid.CoarseSystemSolvers;
	using MGroup.Solvers.Multigrid.CycleSchedules;
	using MGroup.Solvers.Multigrid.Geometric;
	using MGroup.Solvers.Multigrid.Geometric.Grids;
	using MGroup.Solvers.Multigrid.Geometric.Prolongations;
	using MGroup.Solvers.Multigrid.Smoothing;
	using MGroup.Solvers.Multigrid.Tests.Examples;
	using MGroup.Solvers.Multigrid.Tests.TestOptions;
	using MGroup.Solvers.Multigrid.Tests.Utilities;

	using Xunit;

	public static class GmgStandaloneSolverTests
	{
		[Fact]
		private static void TestCantilever2D_64x128()
		{
			// Setup model
			int[] numElements = [64, 128];
			var grid = new UniformGrid2D(numElements[0] + 1, numElements[1] + 1);
			grid.SetMajorAxis(0);

			var example = new CantileverQuad4ElasticExample();
			example.LengthX = 1.0;
			example.LengthY = 2.0;
			example.Thickness = 1.0;
			example.YoungModulus = 9E5;
			example.PoissonRatio = 0.3;
			example.EndPointLoad = 6000;
			example.ParallelToX = true;
			Model model = example.CreateFemModel(grid);

			// Setup multigrid algorithm
			IDofType[] dofsPerNode = [StructuralDof.TranslationX, StructuralDof.TranslationY];
			var prolongation = new Prolongation2DStrategy(numDofsPerNode: 2);
			var mgBuilder = new GmgAlgorithm.Builder(prolongation, grid, numLevelsRequested: 4, maxCycles: 100);
			mgBuilder.SetSmoothers(new StationaryIterationSmoother(new SgsIterationCsr(), numSteps: 1));
			//mgBuilder.SetSmoothers(new StationaryIterationSmoother(new JacobiIterationCsr(), numSteps: 1));
			mgBuilder.CoarsestSystemSolver = new CholeskyCscCoarseSolver(mgBuilder.LinearAlgebraProvider, new AmdSymmetricOrdering());
			mgBuilder.CycleSchedule = new VCycleSchedule();
			mgBuilder.DiscardIntermediateHierarchyData = true;
			mgBuilder.ResidualTolerance = 1E-7;

			// Setup multigrid solver
			var solverBuilder = new GmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			StandaloneMultigridSolver solver = solverBuilder.BuildStandaloneSolver(model, dofsPerNode);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			// Print data
			//PrintUtilities.PrintResidualHistory(solver);
			((SolverLogger)(solver.Logger)).WriteAggregatesToConsole(); // durations

			// Check correctness
			Model refModel = example.CreateFemModel(grid);
			LinearStaticAnalysisUtilities.AssertEqualResultsAsDirectSolver(solution, refModel, 1E-8, 1E-7);

			// Check convergence
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 10);
			double[] residualNormsExpected =
			[
				5.28270544E+02, 5.43392477E+01, 6.68731513E+00, 1.25276774E+00, 2.58059876E-01, 5.40977289E-02, 1.14398782E-02, 2.44196072E-03, 5.26337327E-04, 1.14464903E-04, 2.50848982E-05
			];
			ResidualNormHistory residualHistory = ((SolverLogger)solver.Logger).GetResidualHistory(analysisStep: 0);
			AssertUtilities.AssertEqualResidualHistories(residualNormsExpected, residualHistory, tolerance: 1E-7);
		}

		[Fact]
		private static void TestCantilever3D()
		{
			// Setup model
			int[] numElements = [16, 32, 48];
			//int[] numElements = [8, 16, 24];
			var grid = new UniformGrid3D(numElements[0] + 1, numElements[1] + 1, numElements[2] + 1);
			grid.SetMajorMinorAxis(0, 2); // Different node order affects the results, due to smoother sensitivity

			var example = new CantileverHexa8ElasticExample();
			example.LengthX = 1.0;
			example.LengthY = 2.0;
			example.LengthZ = 3.0;
			example.YoungModulus = 9E5;
			example.PoissonRatio = 0.3;
			example.SupportedAxis = 2;
			example.EndPointLoads = [3000, 4000, 0];
			Model model = example.CreateFemModel(grid);
			

			// Setup multigrid algorithm
			IDofType[] dofsPerNode = [StructuralDof.TranslationX, StructuralDof.TranslationY, StructuralDof.TranslationZ];
			var prolongation = new Prolongation3DStrategy(numDofsPerNode: 3);
			var mgBuilder = new GmgAlgorithm.Builder(prolongation, grid, numLevelsRequested: 3, maxCycles: 100);
			mgBuilder.SetSmoothers(new StationaryIterationSmoother(new SgsIterationCsr(), numSteps: 1));
			mgBuilder.CoarsestSystemSolver = new CholeskyCscCoarseSolver(mgBuilder.LinearAlgebraProvider, new AmdSymmetricOrdering());
			mgBuilder.CycleSchedule = new VCycleSchedule();
			mgBuilder.DiscardIntermediateHierarchyData = true;
			mgBuilder.ResidualTolerance = 1E-9;

			// Setup multigrid solver
			var solverBuilder = new GmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			StandaloneMultigridSolver solver = solverBuilder.BuildStandaloneSolver(model, dofsPerNode);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			// Print data
			//PrintUtilities.PrintResidualHistory(solver);
			((SolverLogger)(solver.Logger)).WriteAggregatesToConsole(); // durations

			// Check correctness
			LinearStaticAnalysisUtilities.AssertCorrectSolution(solver.LinearSystem, 1E-7);

			// Check convergence
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 15);
			double[] residualNormsExpected =
			[
				2.11100165E+02, 1.43307314E+02, 1.41179467E+01, 1.79999230E+00, 3.37446345E-01, 7.43205650E-02, 1.72950409E-02, 4.12950573E-03, 1.00136214E-03, 2.45434845E-04, 6.06405561E-05, 1.50772086E-05, 3.76785204E-06, 9.45623342E-07, 2.38193580E-07, 6.01914592E-08
			];
			ResidualNormHistory residualHistory = ((SolverLogger)solver.Logger).GetResidualHistory(analysisStep: 0);
			AssertUtilities.AssertEqualResidualHistories(residualNormsExpected, residualHistory, tolerance: 1E-5);
		}

		[Theory]
		[InlineData(4, Cycles.V, Smoothers.GS, 1.0, 2, 13)]
		[InlineData(4, Cycles.V, Smoothers.GS, 1.0, 3, 11)]
		[InlineData(4, Cycles.V, Smoothers.SGS, 1.0, 1, 15)]
		[InlineData(4, Cycles.V, Smoothers.SGS, 1.0, 2, 11)]
		[InlineData(4, Cycles.V, Smoothers.SOR, 1.1, 2, 12)]
		[InlineData(4, Cycles.V, Smoothers.SSOR, 1.1, 2, 11)]
		[InlineData(4, Cycles.W, Smoothers.GS, 1.0, 2, 10)]
		[InlineData(4, Cycles.F, Smoothers.GS, 1.0, 2, 10)]
		[InlineData(3, Cycles.V, Smoothers.GS, 1.0, 2, 12)]
		[InlineData(2, Cycles.V, Smoothers.GS, 1.0, 2, 10)]
		private static void Test_Cantilever2D_32x160(int numLevels, Cycles cycle, Smoothers smoother, double relaxFactor, int smoothingSteps, int numCyclesExpected)
		{
			int[] numElements = [32, 160];
			(Model model, UniformGrid2D grid) = CreateModelForCantilever2D_CaseB(numElements);
			IDofType[] dofsPerNode = [StructuralDof.TranslationX, StructuralDof.TranslationY];

			// Setup multigrid algorithm
			var prolongation = new Prolongation2DStrategy(numDofsPerNode: 2);
			var mgBuilder = new GmgAlgorithm.Builder(prolongation, grid, numLevels, maxCycles: 100);
			mgBuilder.LinearAlgebraProvider = new ManagedSequentialImplementationProvider();
			mgBuilder.CycleSchedule = cycle.Translate();
			IStationaryIteration stationaryIteration = smoother.Translate(relaxFactor);
			mgBuilder.SetSmoothers(new StationaryIterationSmoother(stationaryIteration, smoothingSteps));
			mgBuilder.CoarsestSystemSolver = new CholeskyCscCoarseSolver(mgBuilder.LinearAlgebraProvider, new AmdSymmetricOrdering());
			mgBuilder.ResidualTolerance = 1E-10;

			// Setup multigrid solver
			var solverBuilder = new GmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			StandaloneMultigridSolver solver = solverBuilder.BuildStandaloneSolver(model, dofsPerNode);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			// Checks
			(Model refModel, _) = CreateModelForCantilever2D_CaseB(numElements);
			LinearStaticAnalysisUtilities.AssertEqualResultsAsDirectSolver(solution, refModel, 1E-10, 1E-5);
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected);
		}

		internal static (Model, UniformGrid2D) CreateModelForCantilever2D_CaseB(int[] numElements)
		{
			var grid = new UniformGrid2D(numElements[0] + 1, numElements[1] + 1);
			grid.SetMajorAxis(0);

			var example = new CantileverQuad4ElasticExample();
			example.LengthX = 0.4;
			example.LengthY = 2.0;
			example.Thickness = 0.1;
			example.YoungModulus = 200E6;
			example.PoissonRatio = 0.3;
			example.EndPointLoad = 1000;
			example.ParallelToX = false;
			Model model = example.CreateFemModel(grid);

			return (model, grid);
		}
	}
}
