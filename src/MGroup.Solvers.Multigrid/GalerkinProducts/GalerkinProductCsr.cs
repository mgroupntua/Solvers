namespace MGroup.Solvers.Multigrid.GalerkinProducts
{
	using System;
	using System.Collections.Generic;
	using System.Text;

	using MGroup.LinearAlgebra.Commons;
	using MGroup.LinearAlgebra.Exceptions;
	using MGroup.LinearAlgebra.Matrices;

	public class GalerkinProductCsr : IGalerkinProduct
	{
		private readonly bool dropNumericalZeros;

		public GalerkinProductCsr(bool dropNumericalZeros)
		{
			this.dropNumericalZeros = dropNumericalZeros;
		}

		public IMatrix CalcProduct(IReadOnlyMatrix restriction, IReadOnlyMatrix fineGridMatrix, IReadOnlyMatrix prolongation)
		{
			if (restriction is not CsrMatrix)
			{
				throw new InvalidSparsityPatternException($"Restriction matrix must be a {nameof(CsrMatrix)}.");
			}
			if (fineGridMatrix is not CsrMatrix)
			{
				throw new InvalidSparsityPatternException($"Fine grid matrix matrix must be a {nameof(CsrMatrix)}.");
			}
			if (prolongation is not CsrMatrix)
			{
				throw new InvalidSparsityPatternException($"Prolongation matrix must be a {nameof(CsrMatrix)}.");
			}

			return CalcProduct((CsrMatrix)restriction, (CsrMatrix)fineGridMatrix, (CsrMatrix)prolongation);
		}

		public CsrMatrix CalcProduct(CsrMatrix restriction, CsrMatrix fineGridMatrix, CsrMatrix prolongation)
		{
			CsrMatrix temp = CsrCsrMultiplications.CsrTimesCsrToCsr(fineGridMatrix, prolongation, dropNumericalZeros, sortColumnIndicesOfRows: false);
			return CsrCsrMultiplications.CsrTimesCsrToCsr(restriction, temp, dropNumericalZeros, sortColumnIndicesOfRows: true);
		}
	}
}
