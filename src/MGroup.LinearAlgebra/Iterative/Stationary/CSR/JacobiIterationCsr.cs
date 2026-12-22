namespace MGroup.LinearAlgebra.Iterative.Stationary.CSR
{
	using System.Diagnostics;

	using MGroup.LinearAlgebra.Matrices;
	using MGroup.LinearAlgebra.Vectors;

	public class JacobiIterationCsr : CsrStationaryIterationBase
	{
		private double[]? workArray;

		public override string Name => "Jacobi";

		public override IStationaryIteration CopyWithInitialSettings() => new JacobiIterationCsr();

		public override void Execute(Vector rhs, Vector solution)
		{
			Debug.Assert((matrix is not null) && (diagonalOffsets is not null) && (workArray is not null));
			provider.CsrJacobi(matrix.NumRows, matrix.RawValues, matrix.RawRowOffsets, matrix.RawColIndices,
					diagonalOffsets, rhs.RawData, solution.RawData, workArray);
		}

		public override void UpdateMatrix(IReadOnlyMatrix matrix, bool isPatternModified)
		{
			base.UpdateMatrix(matrix, isPatternModified);
			if (isPatternModified || (workArray is null))
			{
				workArray = new double[matrix.NumColumns];
			}
		}
	}
}
