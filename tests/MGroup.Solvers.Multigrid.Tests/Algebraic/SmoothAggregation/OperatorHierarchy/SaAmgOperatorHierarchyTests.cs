namespace MGroup.Solvers.Multigrid.Tests.Algebraic.SmoothAggregation.OperatorHierarchy
{
	using System;
	using System.Collections.Generic;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.Constitutive.Structural;
	using MGroup.LinearAlgebra.Matrices;
	using MGroup.LinearAlgebra.Vectors;
	using MGroup.MSolve.Discretization.Entities;
	using MGroup.Solvers.DofOrdering;
	using MGroup.Solvers.LinearAlgebraExtensions.Input;
	using MGroup.Solvers.LinearAlgebraExtensions.Iterative.Stationary.CSR;
	using MGroup.Solvers.LinearAlgebraExtensions.Matrices;
	using MGroup.Solvers.LinearAlgebraExtensions.Matrices.Builders;
	using MGroup.Solvers.LinearAlgebraExtensions.Random;
	using MGroup.Solvers.LinearAlgebraExtensions.Reordering;
	using MGroup.Solvers.Logging;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.Aggregates;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.ConnectionStrength;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.Logging;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.NearNullspaceCandidates;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.OperatorHierarchy;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.Smoothing;
	using MGroup.Solvers.Multigrid.CoarseSystemSolvers;
	using MGroup.Solvers.Multigrid.CycleSchedules;
	using MGroup.Solvers.Multigrid.Restriction;
	using MGroup.Solvers.Multigrid.Smoothing;
	using MGroup.Solvers.Multigrid.Tests.Algebraic.SmoothAggregation.NearNullspaceCandidates;
	using MGroup.Solvers.Multigrid.Tests.Examples;
	using MGroup.Solvers.Multigrid.Tests.LinearAlgebraExtensions.Unchanged;
	using MGroup.Solvers.Multigrid.Tests.Utilities;

	using Xunit;

	public static class SaAmgOperatorHierarchyTests
	{
		[Fact]
		public static void TestFullHierarchy_Elasticity8x4Elements()
		{
			int numLevelsRequested = 5;
			CsrMatrix systemMatrix = Cantilever2D_8x4Elements_SaAmgResults.GetSystemMatrix(level: 0);

			var terminationCriterion = new SystemSizeBasedTermination(10);
			var socStrategy = new SymmetricStrengthOfConnection(theta: 0);
			var aggregationStrategy = new StandardAggregation();
			var candidateFittingStrategy = new BlockCandidatesFitting(orthonormalizationTolerance: 1E-10);
			IJacobiWeightingStrategy weightingStrategy = new GershgorinJacobiWeighting(dampingFactor: 4.0 / 3);
			var prolongationSmoothing = new JacobiProlongationSmoothing(weightingStrategy, degree: 1);
			var restrictionStrategy = new UnscaledTransposeRestriction();
			
			var relaxation = new StationaryIterationCandidatesRelaxation(new SgsIterationCsr(), numSteps: 4);
			var candidateRelaxationStrategies = new List<INearNullspaceCandidatesRelaxationStrategy>();
			for (int i = 0; i < numLevelsRequested - 1; i++)
			{
				candidateRelaxationStrategies.Add(relaxation.CopyWithInitialSettings());
			}

			double[,] matrixB = Cantilever2D_8x4Elements_SaAmgResults.GetNullspaceCandidatesInitial(level: 0);
			var candidateSelectionStrategy = new MockElasticityNullspaceCandidateSelection(matrixB);
			//int numElementsY = 4;
			//double Lx = Cantilever2DElasticityProblem.LengthX;
			//double Ly = Cantilever2DElasticityProblem.LengthY;
			//IModel model = Cantilever2DElasticityProblem.CreateModel(numElementsY);
			//ISubdomainFreeDofOrdering dofOrdering = Cantilever2DElasticityProblem.OrderDofs(numElementsY);
			//var candidateSelectionStrategy = new Elasticity2DCartesianCandidateSelection(model, dofOrdering, StructuralDof.TranslationX, StructuralDof.TranslationY, [Lx / 2.0, Ly / 2.0]);

			var hierarchy = new SaAmgOperatorHierarchy(numLevelsRequested, terminationCriterion, socStrategy, aggregationStrategy, candidateSelectionStrategy, candidateRelaxationStrategies, candidateFittingStrategy, prolongationSmoothing, restrictionStrategy, discardIntermediateData: false);
			hierarchy.BuildOperators(systemMatrix, new MockLogger());

			int expectedNumLevels = Cantilever2D_8x4Elements_SaAmgResults.NumLevels;
			Assert.Equal(expectedNumLevels, hierarchy.NumLevels);

			var comparer = new MatrixComparer(tolerance: 1E-13);
			for (int lvl = 0; lvl < expectedNumLevels - 1; lvl++)
			{
				CsrMatrix expectedAf = Cantilever2D_8x4Elements_SaAmgResults.GetSystemMatrix(lvl);
				(int[] aggregatesOfGraphNodes, int[] rootGraphNodesOfAggregates, _) = Cantilever2D_8x4Elements_SaAmgResults.GetAggregates(lvl);
				var expectedAggregates = new AggregateCollection(aggregatesOfGraphNodes, rootGraphNodesOfAggregates);
				CsrMatrix expectedC = Cantilever2D_8x4Elements_SaAmgResults.GetStrengthOfConnectionMatrix(lvl);
				Matrix expectedBf = Matrix.CreateFromArray(Cantilever2D_8x4Elements_SaAmgResults.GetNullspaceCandidatesFinal(lvl));
				Matrix expectedBc = Matrix.CreateFromArray(Cantilever2D_8x4Elements_SaAmgResults.GetNullspaceCandidatesFinal(lvl + 1));
				CsrMatrix expectedT = Cantilever2D_8x4Elements_SaAmgResults.GetTentativeProlongation(lvl);
				CsrMatrix expectedP = Cantilever2D_8x4Elements_SaAmgResults.GetProlongation(lvl);
				CsrMatrix expectedR = Cantilever2D_8x4Elements_SaAmgResults.GetRestriction(lvl);
				CsrMatrix expectedAc = Cantilever2D_8x4Elements_SaAmgResults.GetSystemMatrix(lvl + 1);

				CsrMatrix computedAf = hierarchy.GetSystemMatrix(lvl);
				AggregateCollection computedAggregates = hierarchy.GetAggregates(lvl);
				CsrMatrix computedC = hierarchy.GetStrengthOfConnectionMatrix(lvl);
				Matrix computedBf = hierarchy.GetNullspaceCandidates(lvl);
				Matrix computedBc = hierarchy.GetNullspaceCandidates(lvl + 1);
				CsrMatrix computedT = hierarchy.GetTentativeProlongation(lvl);
				CsrMatrix computedP = hierarchy.GetProlongation(lvl);
				CsrMatrix computedR = hierarchy.GetRestriction(lvl);
				CsrMatrix computedAc = hierarchy.GetSystemMatrix(lvl + 1);

				AssertUtilities.AssertEqualCsr(expectedAf, computedAf, tolerance: 1E-12);
				Assert.Equal(expectedAggregates.NumAggregates, computedAggregates.NumAggregates);
				Assert.Equal(expectedAggregates.AggregatesOfGraphNodes, computedAggregates.AggregatesOfGraphNodes);
				Assert.Equal(expectedAggregates.RootGraphNodesOfAggregates, computedAggregates.RootGraphNodesOfAggregates);
				AssertUtilities.AssertEqualCsr(expectedC, computedC, tolerance: 1E-15);
				comparer.AssertEqual(expectedBf, computedBf);
				comparer.AssertEqual(expectedBc, computedBc);
				AssertUtilities.AssertEqualCsr(expectedT, computedT, tolerance: 1E-12);
				AssertUtilities.AssertEqualCsr(expectedP, computedP, tolerance: 1E-13);
				AssertUtilities.AssertEqualCsr(expectedR, computedR, tolerance: 1E-13);
				AssertUtilities.AssertEqualCsr(expectedAc, computedAc, tolerance: 1E-12);
			}
		}

		[Fact]
		public static void TestFullHierarchy_Poisson12Elements()
		{
			int numLevelsRequested = 5;
			double socTheta = 0.0;
			double orthonormalizationTolerance = 1E-10;
			double smoothingDampingFactor = 4.0 / 3.0;
			int smoothingDegree = 1;
			string relaxationStrategy = "SGS-4";

			CsrMatrix csrA = Poisson1D_12Elements_SaAmgResults.GetSystemMatrix(level: 0);

			var terminationCriterion = new SystemSizeBasedTermination(10);
			var socStrategy = new SymmetricStrengthOfConnection(socTheta);
			var aggregationStrategy = new StandardAggregation();
			var candidateSelectionStrategy = new ConstantCandidateSelection();
			var candidateFittingStrategy = new ScalarCandidatesFitting(orthonormalizationTolerance);
			IJacobiWeightingStrategy weightingStrategy = new SpectralRadiusJacobiWeighting(dampingFactor: 4.0 / 3.0, new SystemRandomRng(seed: 13));
			var prolongationSmoothing = new JacobiProlongationSmoothing(weightingStrategy, smoothingDegree);
			var restrictionStrategy = new UnscaledTransposeRestriction();

			var relaxation = new StationaryIterationCandidatesRelaxation(new SgsIterationCsr(), numSteps: 4);
			var candidateRelaxationStrategies = new List<INearNullspaceCandidatesRelaxationStrategy>();
			for (int i = 0; i < numLevelsRequested - 1; i++)
			{
				candidateRelaxationStrategies.Add(relaxation.CopyWithInitialSettings());
			}

			var hierarchy = new SaAmgOperatorHierarchy(numLevelsRequested, terminationCriterion, socStrategy, aggregationStrategy, candidateSelectionStrategy, candidateRelaxationStrategies, candidateFittingStrategy, prolongationSmoothing, restrictionStrategy, discardIntermediateData: false);
			hierarchy.BuildOperators(csrA, new MockLogger());

			int expectedNumLevels = Poisson1D_12Elements_SaAmgResults.NumLevels;
			CsrMatrix expectedA0 = Poisson1D_12Elements_SaAmgResults.GetSystemMatrix(0);
			CsrMatrix expectedA1 = Poisson1D_12Elements_SaAmgResults.GetSystemMatrix(1);
			(int[] aggregatesOfGraphNodes, int[] rootGraphNodesOfAggregates, _) = Poisson1D_12Elements_SaAmgResults.GetAggregates(level: 0);
			var expectedAggregates = new AggregateCollection(aggregatesOfGraphNodes, rootGraphNodesOfAggregates);
			CsrMatrix expectedC0 = MatrixUtilities.ArrayToCsr(Poisson1D_12Elements_SaAmgResults.GetStrengthOfConnectionMatrix(0, socTheta));
			Matrix expectedB0 = Matrix.CreateFromArray(Poisson1D_12Elements_SaAmgResults.GetNullspaceCandidates(0, relaxationStrategy));
			Matrix expectedB1 = Matrix.CreateFromArray(Poisson1D_12Elements_SaAmgResults.GetNullspaceCandidates(1, relaxationStrategy));
			CsrMatrix expectedPt0 = Poisson1D_12Elements_SaAmgResults.GetTentativeProlongation(0, relaxationStrategy);
			CsrMatrix expectedP0 = Poisson1D_12Elements_SaAmgResults.GetProlongationMatrix(0, weightingStrategy:  "SpectralRadius", smoothingDampingFactor, smoothingDegree);
			CsrMatrix expectedR0 = Poisson1D_12Elements_SaAmgResults.GetRestrictionMatrix(0);

			int computedNumLevels = hierarchy.NumLevels;
			CsrMatrix computedA0 = hierarchy.GetSystemMatrix(0);
			CsrMatrix computedA1 = hierarchy.GetSystemMatrix(1);
			AggregateCollection computedAggregates = hierarchy.GetAggregates(0);
			CsrMatrix computedC0 = hierarchy.GetStrengthOfConnectionMatrix(0);
			Matrix computedB0 = hierarchy.GetNullspaceCandidates(0);
			Matrix computedB1 = hierarchy.GetNullspaceCandidates(1);
			CsrMatrix computedPt0 = hierarchy.GetTentativeProlongation(0);
			CsrMatrix computedP0 = hierarchy.GetProlongation(0);
			CsrMatrix computedR0 = hierarchy.GetRestriction(0);

			var comparer = new MatrixComparer(tolerance: 1E-30);
			Assert.Equal(expectedNumLevels, computedNumLevels);
			AssertUtilities.AssertEqualCsr(expectedA0, computedA0, tolerance: 1E-30);
			AssertUtilities.AssertEqualCsr(expectedA1, computedA1, tolerance: 1E-15);
			Assert.Equal(expectedAggregates.NumAggregates, computedAggregates.NumAggregates);
			Assert.Equal(expectedAggregates.AggregatesOfGraphNodes, computedAggregates.AggregatesOfGraphNodes);
			Assert.Equal(expectedAggregates.RootGraphNodesOfAggregates, computedAggregates.RootGraphNodesOfAggregates);
			AssertUtilities.AssertEqualCsr(expectedC0, computedC0, tolerance: 1E-30);
			comparer.AssertEqual(expectedB0, computedB0);
			comparer.AssertEqual(expectedB1, computedB1);
			AssertUtilities.AssertEqualCsr(expectedPt0, computedPt0, tolerance: 1E-30);
			AssertUtilities.AssertEqualCsr(expectedP0, computedP0, tolerance: 1E-14);
			AssertUtilities.AssertEqualCsr(expectedR0, computedR0, tolerance: 1E-14);
		}

		[Fact]
		public static void TestHierarchySizes_Elasticity15x5x10()
		{
			int numElementsY = 5;
			
			SaAmgAlgorithm mg = RunSolverFor3DExample(numElementsY, 3);

			var expectedHierarchy = new SaAmgHierarchyLog();
			expectedHierarchy.NumLevels = 3;

			// Level 0
			expectedHierarchy.LogSystemMatrix(2970, 2970, 128680);
			expectedHierarchy.LogStrengthOfConnection(2970, 2970, 128680);
			expectedHierarchy.LogNumAggregates(40);
			expectedHierarchy.LogNumNullspaceCandidateVectors(6);
			expectedHierarchy.LogTentativeProlongation(2970, 240, 17820);
			expectedHierarchy.LogProlongation(2970, 240, 73554);
			expectedHierarchy.LogRestriction(240, 2970, 73554);

			// Level 1
			expectedHierarchy.LogSystemMatrix(240, 240, 34848);
			expectedHierarchy.LogStrengthOfConnection(40, 40, 968);
			expectedHierarchy.LogNumAggregates(2);
			expectedHierarchy.LogNumNullspaceCandidateVectors(6);
			expectedHierarchy.LogTentativeProlongation(240, 12, 1440);
			expectedHierarchy.LogProlongation(240, 12, 2700);
			expectedHierarchy.LogRestriction(12, 240, 2700);

			// Level 2 (coarsest)
			expectedHierarchy.LogSystemMatrix(12, 12, 144);
			expectedHierarchy.LogNumNullspaceCandidateVectors(6);

			// Comparisons
			AssertUtilities.AssertEqualHierarchyLogs(expectedHierarchy, mg.Logger.GetOperatorHierarchy(analysisStep: 0));
		}

		[Fact]
		public static void TestFullHierarchy_Elasticity24x8x16()
		{
			// Define problem
			int numElementsY = 8;
			(DokRowMajor dokA, _) = Cantilever3DElasticityProblem.CreateLinearSystem(numElementsY);
			dokA.DropEntriesBelowMagnitude(1E-10, false);
			CsrMatrix systemMatrix = dokA.BuildCsrMatrix(sortColsOfEachRow: true);

			// Setup hierarchy
			int numLevelsRequested = 3;
			var terminationCriterion = new SystemSizeBasedTermination(10);
			var socStrategy = new SymmetricStrengthOfConnection(theta: 0);
			var aggregationStrategy = new StandardAggregation();
			var candidateFittingStrategy = new BlockCandidatesFitting(orthonormalizationTolerance: 1E-10);
			IJacobiWeightingStrategy weightingStrategy = new GershgorinJacobiWeighting(dampingFactor: 4.0 / 3);
			var prolongationSmoothing = new JacobiProlongationSmoothing(weightingStrategy, degree: 1);
			var restrictionStrategy = new UnscaledTransposeRestriction();

			var relaxation = new StationaryIterationCandidatesRelaxation(new SgsIterationCsr(), numSteps: 4);
			var candidateRelaxationStrategies = new List<INearNullspaceCandidatesRelaxationStrategy>();
			for (int i = 0; i < numLevelsRequested - 1; i++)
			{
				candidateRelaxationStrategies.Add(relaxation.CopyWithInitialSettings());
			}

			double[,] matrixB = Cantilever3DElasticityProblem.CreateNullspaceCandidateVectors(numElementsY);
			var candidateSelectionStrategy = new MockElasticityNullspaceCandidateSelection(matrixB);

			// Calculate hierarchy
			var hierarchy = new SaAmgOperatorHierarchy(numLevelsRequested, terminationCriterion, socStrategy, aggregationStrategy, candidateSelectionStrategy, candidateRelaxationStrategies, candidateFittingStrategy, prolongationSmoothing, restrictionStrategy, discardIntermediateData: false);
			hierarchy.BuildOperators(systemMatrix, new MockLogger());

			// Checks
			string directoryPath = Path.Combine(AppContext.BaseDirectory, "files", "pyamg", "cantilever_24x8x16");
			var fullMatrixReader = new FullMatrixReader(firstLineIsDimensions: true, colSeparators: [',']);
			var intArrayReader = new IntArray1DReader(firstLineIsLength: true, separators: [',']);
			for (int lvl = 0; lvl < hierarchy.NumLevels; lvl++)
			{
				// System matrix
				CsrMatrix expectedA = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, $"A{lvl}.txt"));
				expectedA.SortColumnIndicesOfEachRow();
				CsrMatrix computedA = hierarchy.GetSystemMatrix(lvl);
				AssertUtilities.AssertEqualCsr(expectedA, computedA, tolerance: 1E-7);

				// Nullspace candidates
				Matrix expectedB = fullMatrixReader.ReadFile(Path.Combine(directoryPath, $"B{lvl}.txt"));
				Matrix computedB = hierarchy.GetNullspaceCandidates(lvl);
				var matrixComparer = new MatrixComparer(tolerance: 1E-7);
				matrixComparer.AssertEqual(expectedB, computedB);

				if (lvl == hierarchy.NumLevels - 1)
				{
					break;
				}

				// Strength of connection
				CsrMatrix expectedC = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, $"C{lvl}.txt"));
				expectedC.SortColumnIndicesOfEachRow();
				CsrMatrix computedC = hierarchy.GetStrengthOfConnectionMatrix(lvl);
				AssertUtilities.AssertEqualCsr(expectedC, computedC, tolerance: 1E-15);

				// Intermediate aggregation data
				int[] expectedAggregatesOfGraphNodes = intArrayReader.ReadFile(Path.Combine(directoryPath, $"aggTj{lvl}.txt"));
				int[] expectedRootGraphNodes = intArrayReader.ReadFile(Path.Combine(directoryPath, $"aggCpts{lvl}.txt"));
				AggregateCollection aggregates = hierarchy.GetAggregates(lvl);
				Assert.Equal(expectedAggregatesOfGraphNodes, aggregates.AggregatesOfGraphNodes);
				Assert.Equal(expectedRootGraphNodes, aggregates.RootGraphNodesOfAggregates);

				// Aggregate operator matrix
				CsrMatrix expectedAggOp = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, $"AggOp{lvl}.txt"));
				expectedAggOp.SortColumnIndicesOfEachRow();
				CsrMatrix computedAggOp = aggregates.BuildAggregateMembershipMatrix();
				AggregationUtilities.ValidateAggregateMembershipMatrix(aggregates, computedAggOp);
				computedAggOp.SortColumnIndicesOfEachRow();
				AssertUtilities.AssertEqualCsr(expectedAggOp, computedAggOp, tolerance: 1E-15);

				// Tentative prolongation
				CsrMatrix expectedT = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, $"T{lvl}.txt"));
				//expectedT.SortColumnIndicesOfEachRow();
				CsrMatrix computedT = hierarchy.GetTentativeProlongation(lvl);
				//computedT.SortColumnIndicesOfEachRow();
				AssertUtilities.AssertEqualCsr(expectedT, computedT, tolerance: 1E-7);

				// Prolongation
				CsrMatrix expectedP = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, $"P{lvl}.txt"));
				expectedP.SortColumnIndicesOfEachRow();
				CsrMatrix computedP = hierarchy.GetProlongation(lvl);
				AssertUtilities.AssertEqualCsr(expectedP, computedP, tolerance: 1E-7);

				// Restriction
				CsrMatrix expectedR = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, $"R{lvl}.txt"));
				CsrMatrix computedR = hierarchy.GetRestriction(lvl);
				AssertUtilities.AssertEqualCsr(expectedR, computedR, tolerance: 1E-7);
			}
		}

		private static SaAmgAlgorithm RunSolverFor3DExample(int numElementsY, int numLevels)
		{
			(DokRowMajor dokA, Vector rhs) = Cantilever3DElasticityProblem.CreateLinearSystem(numElementsY);
			dokA.DropEntriesBelowMagnitude(1E-10, false);
			CsrMatrix systemMatrix = dokA.BuildCsrMatrix(sortColsOfEachRow: true);

			// Nullspace for 3D elasticity
			double[,] matrixB = Cantilever3DElasticityProblem.CreateNullspaceCandidateVectors(numElementsY);
			var candidateSelectionStrategy = new MockElasticityNullspaceCandidateSelection(matrixB);

			// Setup multigrid
			var mgBuilder = new SaAmgAlgorithm.Builder(numLevelsRequested: numLevels, maxCycles: 1000);
			mgBuilder.ResidualTolerance = 1E-8;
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
			mgBuilder.DiscardIntermediateHierarchyData = false;
			mgBuilder.NullspaceCandidatesSelection = candidateSelectionStrategy;
			mgBuilder.CoarseningTermination = new SystemSizeBasedTermination(targetMinSize: 20);
			mgBuilder.ResidualTolerance = 1E-8;
			mgBuilder.DiscardIntermediateHierarchyData = false;
			
			// Run multigrid
			SaAmgAlgorithm mg = mgBuilder.Build();
			Vector solution = Vector.CreateZero(rhs.Length);
			mg.Initialize();
			mg.PrepareForNewLinearSystemMatrix(systemMatrix);
			mg.SolveLinearSystem(rhs, solution);

			return mg;
		}
	}
}
