namespace MGroup.Solvers.Multigrid.Logging
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Text;

	/// <summary>
	/// Only for serial execution!
	/// </summary>
	public class LoggerTimer
	{
		private readonly IMultigridSolverLogger logger;
		private readonly Stopwatch watch;

		private string taskName = string.Empty;

		public LoggerTimer(IMultigridSolverLogger logger)
		{
			this.logger = logger;
			this.watch = new Stopwatch();
		}

		public void StartTask(string taskName)
		{
			this.taskName = taskName;
			watch.Restart();
		}

		public void EndCurrentTask()
		{
			watch.Stop();
			logger.LogTaskDuration(taskName, watch.ElapsedMilliseconds);
		}
	}
}
