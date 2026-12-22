namespace MGroup.LinearAlgebra.Commons
{
	using System;
	using System.Collections.Generic;
	using System.Text;

	using MGroup.LinearAlgebra.Matrices;

	public static class CsrCsrMultiplications
	{
		public static CsrMatrix CsrTimesCsrToCsr(CsrMatrix matrixA, CsrMatrix matrixB, bool dropNumericalZeros, bool sortColumnIndicesOfRows)
		{
			Preconditions.CheckMultiplicationDimensions(matrixA, matrixB);
			int numRowsC = matrixA.NumRows;
			int numColsC = matrixB.NumColumns;

			int maxNnz = CsrMatMatMaxNnz(numRowsC, numColsC, matrixA.RawRowOffsets, matrixA.RawColIndices, matrixB.RawRowOffsets, matrixB.RawColIndices);

			int[] rowOffsetsC = new int[numRowsC + 1];
			int[] colIndicesC = new int[maxNnz];
			double[] valuesC = new double[maxNnz];

			CsrMatMat(numRowsC, numColsC,
				matrixA.RawRowOffsets, matrixA.RawColIndices, matrixA.RawValues,
				matrixB.RawRowOffsets, matrixB.RawColIndices, matrixB.RawValues,
				rowOffsetsC, colIndicesC, valuesC,
				dropNumericalZeros);

			if (dropNumericalZeros)
			{
				int numNonZerosC = rowOffsetsC[numRowsC];
				Array.Resize(ref valuesC, numNonZerosC);
				Array.Resize(ref colIndicesC, numNonZerosC);
			}

			var result = CsrMatrix.CreateFromArrays(numRowsC, numColsC, valuesC, colIndicesC, rowOffsetsC, checkInput: false);

			if (sortColumnIndicesOfRows)
			{
				result.SortColumnIndicesOfEachRow();
			}

			return result;
		}

		private static void CsrMatMat(int nRow, int nCol, int[] Ap, int[] Aj, double[] Ax, int[] Bp, int[] Bj, double[] Bx, int[] Cp, int[] Cj, double[] Cx, bool dropNumericalZeros)
		{
			int[] next = new int[nCol];
			double[] sums = new double[nCol];

			for (int i = 0; i < nCol; i++)
			{
				next[i] = -1;
			}

			int nnz = 0;

			Cp[0] = 0;

			for (int i = 0; i < nRow; i++)
			{
				int head = -2;
				int length = 0;

				int jjStart = Ap[i];
				int jjEnd = Ap[i + 1];

				for (int jj = jjStart; jj < jjEnd; jj++)
				{
					int j = Aj[jj];
					double v = Ax[jj];

					int kkStart = Bp[j];
					int kkEnd = Bp[j + 1];

					for (int kk = kkStart; kk < kkEnd; kk++)
					{
						int k = Bj[kk];

						sums[k] += v * Bx[kk];

						if (next[k] == -1)
						{
							next[k] = head;
							head = k;
							length++;
						}
					}
				}

				if (dropNumericalZeros)
				{
					for (int jj = 0; jj < length; jj++)
					{
						if (sums[head] != 0)
						{
							Cj[nnz] = head;
							Cx[nnz] = sums[head];
							nnz++;
						}

						int temp = head;
						head = next[head];

						next[temp] = -1; // Clear arrays
						sums[temp] = 0;
					}
				}
				else
				{
					for (int jj = 0; jj < length; jj++)
					{
						Cj[nnz] = head;
						Cx[nnz] = sums[head];
						nnz++;

						int temp = head;
						head = next[head];

						next[temp] = -1; // Clear arrays
						sums[temp] = 0;
					}
				}

				Cp[i + 1] = nnz;
			}
		}

		private static int CsrMatMatMaxNnz(int nRow, int nCol, int[] Ap, int[] Aj, int[] Bp, int[] Bj)
		{
			// Method that uses O(n) temporary storage.
			int[] mask = new int[nCol];

			for (int i = 0; i < nCol; i++)
			{
				mask[i] = -1;
			}

			int nnz = 0;

			for (int i = 0; i < nRow; i++)
			{
				int rowNnz = 0;

				for (int jj = Ap[i]; jj < Ap[i + 1]; jj++)
				{
					int j = Aj[jj];

					for (int kk = Bp[j]; kk < Bp[j + 1]; kk++)
					{
						int k = Bj[kk];

						if (mask[k] != i)
						{
							mask[k] = i;
							rowNnz++;
						}
					}
				}

				int nextNnz = nnz + rowNnz;

				nnz = nextNnz;
			}

			return nnz;
		}
	}
}
