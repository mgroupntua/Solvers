namespace MGroup.Solvers.Multigrid.Logging
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Text;

	using MGroup.Solvers.Logging;

	public class MultigridSolverLogger : SolverLogger, IMultigridSolverLogger
	{
		protected readonly List<MultigridOperatorHierarchyLog> operatorHierarchies = new();

		public MultigridSolverLogger(string solverName)
			: base(solverName)
		{
		}

		public LoggerTimer CreateTimer() => new LoggerTimer(this);

		public MultigridOperatorHierarchyLog GetOperatorHierarchy(int analysisStep) => operatorHierarchies[analysisStep];

		public void LogOperatorHierarchy(MultigridOperatorHierarchyLog hierarchyLog) => operatorHierarchies.Add(hierarchyLog);
	}
}
