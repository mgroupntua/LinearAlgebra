namespace MGroup.LinearAlgebra.Tests.Utilities
{
	using System;
	using System.Collections.Generic;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.LinearAlgebra.Matrices;

	public static class CsrMatrixComparer
	{
		public static void AssertEqual(CsrMatrix A, CsrMatrix B, double tolerance = 1e-12)
		{
			if (A.NumRows != B.NumRows || A.NumColumns != B.NumColumns)
			{
				throw new ArgumentException("Matrix dimensions differ.");
			}

			if (A.NumNonZeros != B.NumNonZeros)
			{
				throw new ArgumentException($"NNZ differs: A = {A.NumNonZeros}, B = {B.NumNonZeros}.");
			}

			for (int row = 0; row <= A.NumRows; row++)
			{
				if (A.RawRowOffsets[row] != B.RawRowOffsets[row])
				{
					throw new ArgumentException($"Row offset differs at position {row}: A = {A.RawRowOffsets[row]}, B = {B.RawRowOffsets[row]}.");
				}
			}

			for (int row = 0; row < A.NumRows; row++)
			{
				Dictionary<int, double> entriesA = GetRowEntries(A, row);
				Dictionary<int, double> entriesB = GetRowEntries(B, row);

				HashSet<int> columns = new HashSet<int>(entriesA.Keys);
				columns.UnionWith(entriesB.Keys);

				foreach (int column in columns)
				{
					double valueA = entriesA.TryGetValue(column, out double a) ? a : 0.0;
					double valueB = entriesB.TryGetValue(column, out double b) ? b : 0.0;

					if (Math.Abs(valueA - valueB) > tolerance)
					{
						throw new ArgumentException($"Matrix entries differ at row {row}, column {column}: A = {valueA:R}, B = {valueB:R}, difference = {Math.Abs(valueA - valueB):R}.");
					}
				}
			}
		}

		private static Dictionary<int, double> GetRowEntries(CsrMatrix matrix, int row)
		{
			Dictionary<int, double> entries = new Dictionary<int, double>();

			for (int i = matrix.RawRowOffsets[row]; i < matrix.RawRowOffsets[row + 1]; i++)
			{
				int column = matrix.RawColIndices[i];
				double value = matrix.RawValues[i];

				if (entries.ContainsKey(column))
				{
					entries[column] += value;
				}
				else
				{
					entries[column] = value;
				}
			}

			return entries;
		}
	}
}
