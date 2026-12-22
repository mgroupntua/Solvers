namespace MGroup.Solvers.Multigrid.Tests.Utilities
{
	using System;
	using System.Collections.Generic;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.Solvers.Multigrid.Logging;

	public class MockLogger : IMultigridSolverLogger
	{
		public string ExtraInfo { get => throw new NotImplementedException(); set => throw new NotImplementedException(); }

		public LoggerTimer CreateTimer() => new LoggerTimer(this);

		public void ExecuteAndTime(string taskName, Action operation) => throw new NotImplementedException();

		public int GetNumDofs(int analysisStep, string category) => throw new NotImplementedException();

		public int GetNumIterationsOfIterativeAlgorithm(int analysisStep) => throw new NotImplementedException();

		public MultigridOperatorHierarchyLog GetOperatorHierarchy(int analysisStep) => throw new NotImplementedException();

		public double GetResidualNormRatioOfIterativeAlgorithm(int analysisStep) => throw new NotImplementedException();

		public void IncrementAnalysisStep() => throw new NotImplementedException();

		public void LogIterativeAlgorithm(int iterations, double residualNormRatio) => throw new NotImplementedException();

		public void LogNumDofs(string category, int numDofs) => throw new NotImplementedException();

		public void LogOperatorHierarchy(MultigridOperatorHierarchyLog hierarchyLog) { }

		public void LogTaskDuration(string task, long duration) { }

		public void WriteAggregatesToFile(string path, bool append) => throw new NotImplementedException();

		public void WriteToFile(string path, bool append) => throw new NotImplementedException();
	}
}
