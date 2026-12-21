using MGroup.Solvers.DDM.Tests;

class Program
{
	static void RunTests(string[] args)
	{
		MpiTestSuite.RunTestsWith5Processes();
		//MpiScalabilityAnalysisRunner.RunScalabilityAnalysesWith4Processes();
	}
}
