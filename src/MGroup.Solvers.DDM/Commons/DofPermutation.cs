namespace MGroup.Solvers.DDM.Commons
{
	using MGroup.LinearAlgebra.Reordering;

	public class DofPermutation
	{
		private DofPermutation(bool isBetter, Permutation permutation)
		{
			this.IsBetter = isBetter;
			this.Permutation = permutation;
		}

		public bool IsBetter { get; }

		public Permutation Permutation { get; }

		public static DofPermutation Create(Permutation permutation)
			=> new DofPermutation(true, permutation);

		public static DofPermutation CreateNoPermutation()
			=> new DofPermutation(false, null);

		public int[] ReorderKeysOfDofIndicesMap(int[] dofIndicesMap) => Permutation.PermuteIntArray(dofIndicesMap);

		public int[] ReorderValuesOfDofIndicesMap(int[] dofIndicesMap)
		{
			int[] oldToNewValues = Permutation.PermutationArrayLazy;
			var result = new int[dofIndicesMap.Length];
			for (int i = 0; i < result.Length; ++i)
			{
				result[i] = oldToNewValues[dofIndicesMap[i]];
			}

			return result;
		}
	}
}
