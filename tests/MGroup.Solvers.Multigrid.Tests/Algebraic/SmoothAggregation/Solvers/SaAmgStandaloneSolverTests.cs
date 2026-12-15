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
			mgBuilder.ResidualTolerance = 1E-8;

			// Setup multigrid solver
			var solverBuilder = new SaAmgSolverBuilder(mgBuilder);
			solverBuilder.DropToleranceForSmallEntriesOfSystemMatrix = 1E-10;
			solverBuilder.ConfigureForElasticity3D(translationDofs, centroid);
			StandaloneMultigridSolver solver = solverBuilder.BuildStandaloneSolver(model);

			// Run analysis
			IVector solution = LinearStaticAnalysisUtilities.RunAnalysis(model, solver.AlgebraicModel, solver);

			// Print data
			PrintUtilities.PrintResidualHistory(solver);
			//((SolverLogger)(solver.Logger)).WriteAggregatesToConsole(); // durations

			// Check correctness
			LinearStaticAnalysisUtilities.AssertCorrectSolution(solver.LinearSystem, 1E-5);

			// Check convergence
			LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 98);
			double[] residualNormsExpected =
			[
				404.22604172722163, 712.64599935645958, 374.3726499871542, 245.65290056069131, 178.08101178965194, 133.97215206662128, 102.4284763663875, 78.987919330658755, 61.238652718628089, 47.65522041545109, 37.190339840657451, 29.091732458123985, 22.804178562761077, 17.910768044716381, 14.094861298840023, 11.114116851757855, 8.782075049257088, 6.9547417411642165, 5.52062448176794, 4.3932311993295441, 3.5053681080359449, 2.804775679007891, 2.2507724555898627, 1.8116649616445353, 1.462743775859344, 1.1847302439480656, 0.96257085648931906, 0.78450056239660193, 0.64131454458464165, 0.525801840429022, 0.4323047678519768, 0.35637622541769171, 0.29451317298382823, 0.24394941214666629, 0.20249451401088822, 0.16840863584125426, 0.14030522545285412, 0.11707537383928117, 0.097828956369403711, 0.081848782650538174, 0.068554820645014614, 0.057476221279135507, 0.04822938488483916, 0.040500711524082057, 0.034032987482949494, 0.028614600787806935, 0.024070963085218833, 0.020257657853022804, 0.017054944117066383, 0.014363328808177872, 0.012099984934208602, 0.010195842414048266, 0.0085932161646260635, 0.0072438650888951572, 0.0061073985679506787, 0.0051499639737958326, 0.0043431627631440439, 0.0036631529144477218, 0.0030899040781820052, 0.0026065780539662013, 0.0021990127040691014, 0.001855291246228515, 0.0015653822522739655, 0.001320838511720864, 0.00111454469119019, 0.00094050578252978924, 0.00079366959062307334, 0.00066977758448664179, 0.0005652396390776565, 0.00047702864004860402, 0.00040259189549423941, 0.0003397765113157955, 0.00028676658707521888, 0.00024203036823833936, 0.00020427566858787868, 0.00017241232756193617, 0.00014552056673638162, 0.00012282429005531771, 0.00010366872290039822, 8.7501274993211363e-05, 7.3855663487425418e-05, 6.2338413622232858e-05, 5.2617479242840475e-05, 4.4412634522916253e-05, 3.7487343325056266e-05, 3.1642055021927877e-05, 2.6708292473864256e-05, 2.2543896341328947e-05, 1.9028878062142857e-05, 1.6061964569150753e-05, 1.3557658450957609e-05, 1.144385431386941e-05, 9.6596348372400397e-06, 8.1535944372393116e-06, 6.8823912436831059e-06, 5.8093798728642358e-06, 4.903659954210394e-06, 4.1391563346159779e-06, 3.4938461669578201e-06
			];
			ResidualNormHistory residualHistory = ((SolverLogger)solver.Logger).GetResidualHistory(analysisStep: 0);
			AssertUtilities.AssertEqualResidualHistories(residualNormsExpected, residualHistory, tolerance: 1E-5);

			// WARNING: These are the results if I do not change anything in PyAMG.
			// The expected results tested above apply if I sort the CSR entries of the strength of connection matrix, before applying standard aggregation.
			// The difference is significance, for a tiny change. Given that sorted CSR matrices are generally preferable, this standard aggregation algorithm is very sensitive and in the wrong way.
			//LinearStaticAnalysisUtilities.AssertConvergence(solver, mgBuilder.ResidualTolerance, numCyclesExpected: 93);
			//double[] residualNormsExpected =
			//[
			//	404.22604172722163, 712.77284260409635, 372.84441963210219, 242.60347243883876, 174.76056030473248, 130.96598313234628, 99.874389391316313, 76.867094473904345, 59.492192358382304, 46.221294499650959, 36.014181338967035, 28.12720113649754, 22.012998141923347, 17.261323753939834, 13.56108009147154, 10.674530571840737, 8.4190518219627233, 6.6538507217025824, 5.2701040532964276, 4.1835392608653361, 3.3287997914432328, 2.6551381410211992, 2.1231089512967305, 1.7020219027905794, 1.3679753948166238, 1.1023361021471625, 0.89056190376156952, 0.72128984476363844, 0.585629005875411, 0.47661198708269975, 0.38876927712410442, 0.31779888164990616, 0.26030981865158098, 0.21362290004228729, 0.17561593881487889, 0.14460340410057257, 0.11924278310099282, 0.098461646243229131, 0.081400761776440525, 0.067369654645056759, 0.055811819226381808, 0.046277426727220336, 0.038401857940753306, 0.031888770656903043, 0.026496703574878055, 0.022028444400491971, 0.018322564464154117, 0.015246655695376244, 0.012691909823081845, 0.010568759267833761, 0.0088033605128086129, 0.0073347484792033171, 0.006112527308271375, 0.0050949911114199185, 0.0042475908920532029, 0.0035416808121578949, 0.0029534907176667364, 0.0024632823697635265, 0.0020546553769042503, 0.0017139752300765736, 0.0014299013923867647, 0.0011929972266640448, 0.00099540750350237154, 0.00083059110229068492, 0.00069309969971183272, 0.00057839389865884251, 0.00048269085684953005, 0.00040283749734789845, 0.00033620520770921019, 0.0002806023151934233, 0.00023420112083944158, 0.00019547736064036959, 0.00016315962047081786, 0.00013618733671604582, 0.00011367573853618944, 9.4886651247242439e-05, 7.9204189046039249e-05, 6.611442315306429e-05, 5.5188536277198688e-05, 4.6068675231515138e-05, 3.8456194182333244e-05, 3.2101868223217635e-05, 2.6797676318766786e-05, 2.2370057774837934e-05, 1.8674086582703031e-05, 1.5588850523278878e-05, 1.3013398685577806e-05, 1.0863490789476945e-05, 9.0688059048109236e-06, 7.5706169141621671e-06, 6.3199794307999919e-06, 5.2759435057120247e-06, 4.4043806541947143e-06, 3.6768247613350943e-06
			//];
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
