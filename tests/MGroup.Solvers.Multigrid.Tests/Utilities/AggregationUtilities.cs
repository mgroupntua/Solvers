namespace MGroup.Solvers.Multigrid.Tests.Utilities
{
	using System;
	using System.Collections.Generic;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.LinearAlgebra.Matrices;
	using MGroup.Solvers.Multigrid.Algebraic.SmoothAggregation.Aggregates;

	using Xunit;

	public static class AggregationUtilities
	{
		public static bool AreAggregateMembershipMatricesEquivalent(CsrMatrix expected, CsrMatrix computed, out Dictionary<int, int> aggregateMapping)
		{
			aggregateMapping = new Dictionary<int, int>();

			if (expected.NumRows != computed.NumRows || expected.NumColumns != computed.NumColumns)
			{
				return false;
			}

			Dictionary<int, int> reverseMapping = new Dictionary<int, int>();

			for (int row = 0; row < expected.NumRows; row++)
			{
				int firstStart = expected.RawRowOffsets[row];
				int firstEnd = expected.RawRowOffsets[row + 1];
				int secondStart = computed.RawRowOffsets[row];
				int secondEnd = computed.RawRowOffsets[row + 1];

				int firstCount = firstEnd - firstStart;
				int secondCount = secondEnd - secondStart;

				if (firstCount > 1 || secondCount > 1)
				{
					throw new InvalidOperationException($"Row {row} has more than one nonzero.");
				}

				if (firstCount == 0 || secondCount == 0)
				{
					if (firstCount != secondCount)
					{
						return false;
					}

					continue;
				}

				double firstValue = expected.RawValues[firstStart];
				double secondValue = computed.RawValues[secondStart];

				if (firstValue == 0.0 || secondValue == 0.0)
				{
					throw new InvalidOperationException($"Row {row} contains an explicit zero.");
				}

				int firstAggregate = expected.RawColIndices[firstStart];
				int secondAggregate = computed.RawColIndices[secondStart];

				if (aggregateMapping.TryGetValue(firstAggregate, out int mappedAggregate))
				{
					if (mappedAggregate != secondAggregate)
					{
						return false;
					}
				}
				else
				{
					aggregateMapping.Add(firstAggregate, secondAggregate);
				}

				if (reverseMapping.TryGetValue(secondAggregate, out int reverseAggregate))
				{
					if (reverseAggregate != firstAggregate)
					{
						return false;
					}
				}
				else
				{
					reverseMapping.Add(secondAggregate, firstAggregate);
				}
			}

			return true;
		}

		public static void ValidateAggregateMembershipMatrix(AggregateCollection aggregates, CsrMatrix aggOp)
		{
			Assert.Equal(aggregates.NumGraphNodes, aggOp.NumRows);
			Assert.Equal(aggregates.NumAggregates, aggOp.NumColumns);

			int expectedNnz = 0;

			for (int i = 0; i < aggregates.NumGraphNodes; ++i)
			{
				if (aggregates.AggregatesOfGraphNodes[i] != -1)
				{
					++expectedNnz;
				}
			}

			Assert.Equal(expectedNnz, aggOp.NumNonZeros);

			for (int i = 0; i < aggregates.NumGraphNodes; ++i)
			{
				int aggregateID = aggregates.AggregatesOfGraphNodes[i];
				int rowStart = aggOp.RawRowOffsets[i];
				int rowEnd = aggOp.RawRowOffsets[i + 1];

				if (aggregateID == -1)
				{
					Assert.Equal(rowStart, rowEnd);
					continue;
				}

				Assert.Equal(1, rowEnd - rowStart);
				Assert.Equal(aggregateID, aggOp.RawColIndices[rowStart]);
				Assert.Equal(1.0, aggOp.RawValues[rowStart]);
			}
		}
	}
}
