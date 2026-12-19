namespace MGroup.LinearAlgebra.Tests.Matrices
{
	using System;
	using System.Collections.Generic;
	using System.IO;
	using System.Linq;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.LinearAlgebra.Commons;
	using MGroup.LinearAlgebra.Input;
	using MGroup.LinearAlgebra.Matrices;
	using MGroup.LinearAlgebra.Tests.Utilities;

	using Xunit;

	public static class CsrCsrMultiplicationsTests
	{
		[Theory]
		[InlineData(false)]
		[InlineData(true)]
		public static void Test6x8Times8x5(bool dropNumericalZeros)
		{
			// A (6 x 8):
			// [ 2  0  0  3  0  0  0  0 ]
			// [ 0  0 -1  0  0  4  0  0 ]
			// [ 0  5  0  0  0  0  0  2 ]
			// [ 0  0  0  1  0  0  6  0 ]
			// [ 0  0  7  0  0  0  0  0 ]
			// [ 0  0  0  0  8  0  0  9 ]
			var matrixA = CsrMatrix.CreateFromArrays(numRows: 6, numCols: 8,
				values: new[]
				{
					2.0, 3.0,
					-1.0, 4.0,
					5.0, 2.0,
					1.0, 6.0,
					7.0,
					8.0, 9.0
				},
				colIndices: new[]
				{
					0, 3,
					2, 5,
					1, 7,
					3, 6,
					2,
					4, 7
				},
				rowOffsets: new[]
				{
					0, 2, 4, 6, 8, 9, 11
				},
				checkInput: false
			);

			// B (8 x 5):
			// [ 1   0    0    0       0 ]
			// [ 0   0    2    0       0 ]
			// [ 0   3    0    0       0 ]
			// [ 4   0    0    0       5 ]
			// [ 0   0    0    6       0 ]
			// [ 0   7    0    0       0 ]
			// [ 0   0    8    0       0 ]
			// [ 0   0    0   -16/3    0 ]
			var matrixB = CsrMatrix.CreateFromArrays(numRows: 8, numCols: 5,
				values: new[]
				{
					1.0,
					2.0,
					3.0,
					4.0, 5.0,
					6.0,
					7.0,
					8.0,
					-16.0 / 3.0
				},
				colIndices: new[]
				{
					0,
					2,
					1,
					0, 4,
					3,
					1,
					2,
					3
				},
				rowOffsets: new[]
				{
					0, 1, 2, 3, 5, 6, 7, 8, 9
				},
				checkInput: false
			);

			// C = A * B (6 x 5):
			// [14   0    0    0   15]
			// [ 0  25    0    0    0]
			// [ 0   0   10  -32/3  0]
			// [ 4   0   48    0    5]
			// [ 0  21    0    0    0]
			// [ 0   0    0    0    0]  <-- C[5,3] structurally non zero, but numerically 8*6 + 9*(-16/3) = 0
			double[] valuesCExpected;
			int[] colIndicesCExpected;
			int[] rowOffsetsCExpected;
			int nnzExpected;
			if (dropNumericalZeros)
			{
				nnzExpected = 9;
				valuesCExpected = new double[]
				{
					14.0, 15.0,
					25.0,
					10.0, -32.0 / 3,
					4.0, 48.0, 5.0,
					21.0
				};

				colIndicesCExpected = new int[]
				{
					0, 4,
					1,
					2, 3,
					0, 2, 4,
					1
				};

				rowOffsetsCExpected = new int[]
				{
					0, 2, 3, 5, 8, 9, 9
				};
			}
			else
			{
				nnzExpected = 10; // 9 numerical non-zeros + 1 numerical zero at [5,3]
				valuesCExpected = new double[]
				{
					14.0, 15.0,
					25.0,
					10.0, -32.0 / 3,
					4.0, 48.0, 5.0,
					21.0,
					0.0
				};

				colIndicesCExpected = new int[]
				{
					0, 4,
					1,
					2, 3,
					0, 2, 4,
					1,
					3
				};

				rowOffsetsCExpected = new int[]
				{
					0, 2, 3, 5, 8, 9, 10
				};
			}


			CsrMatrix matrixC = CsrCsrMultiplications.CsrTimesCsrToCsr(matrixA, matrixB, dropNumericalZeros, sortColumnIndicesOfRows: true);

			Assert.Equal(6, matrixC.NumRows);
			Assert.Equal(5, matrixC.NumColumns);
			Assert.Equal(nnzExpected, matrixC.NumNonZeros);

			Assert.Equal(valuesCExpected, matrixC.RawValues);
			Assert.Equal(colIndicesCExpected, matrixC.RawColIndices);
			Assert.Equal(rowOffsetsCExpected, matrixC.RawRowOffsets);
		}

		[Theory]
		[InlineData(false)]
		[InlineData(true)]
		public static void Test5x7Times7x4(bool dropNumericalZeros)
		{
			// A (5 x 7):
			// [ 2  0  0  1  0  0  0 ]
			// [ 0  3  0  0  0  0  2 ]
			// [ 0  0 -2  0  3  0  0 ]
			// [ 5  0  0  0  0  2  0 ]
			// [ 0  0  0  7  0  0 -2 ]
			var matrixA = CsrMatrix.CreateFromArrays(numRows: 5, numCols: 7,
				values: new[]
				{
					2.0, 1.0,
					3.0, 2.0,
					-2.0, 3.0,
					5.0, 2.0,
					7.0, -2.0
				},
				colIndices: new[]
				{
					0, 3,
					1, 6,
					2, 4,
					0, 5,
					3, 6
				},
				rowOffsets: new[]
				{
					0, 2, 4, 6, 8, 10
				},
				checkInput: false
			);

			// B (7 x 4):
			// [ 1  0  0   2 ]
			// [ 0  4  0   0 ]
			// [ 2  0  3   0 ]
			// [ 0  0  0  -1 ]
			// [ 0  0  2   6 ]
			// [ 0  3  0   4 ]
			// [ 0  0  0   3 ]
			var matrixB = CsrMatrix.CreateFromArrays(numRows: 7, numCols: 4,
				values: new[]
				{
					1.0, 2.0,
					4.0,
					2.0, 3.0,
					-1.0,
					2.0, 6.0,
					3.0, 4.0,
					3.0
				},
				colIndices: new[]
				{
					0, 3,
					1,
					0, 2,
					3,
					2, 3,
					1, 3,
					3
				},
				rowOffsets: new[]
				{
					0, 2, 3, 5, 6, 8, 10, 11
				},
				checkInput: false
			);

			// C = A * B (5 x 4):
			// [ 2   0   0   3 ]
			// [ 0  12   0   6 ]
			// [-4   0   0  18 ]  <-- C[2,2] is structurally non zero, but numerically is 0
			// [ 5   6   0  18 ]
			// [ 0   0   0 -13 ]
			double[] valuesCExpected;
			int[] colIndicesCExpected;
			int[] rowOffsetsCExpected;
			int nnzExpected;

			if (dropNumericalZeros)
			{
				nnzExpected = 10;

				valuesCExpected = new double[]
				{
					2.0, 3.0,
					12.0, 6.0,
					-4.0, 18.0,
					5.0, 6.0, 18.0,
					-13.0
				};

				colIndicesCExpected = new int[]
				{
					0, 3,
					1, 3,
					0, 3,
					0, 1, 3,
					3
				};

				rowOffsetsCExpected = new int[]
				{
					0, 2, 4, 6, 9, 10
				};
			}
			else
			{
				nnzExpected = 11; // 10 numerical non-zeros + 1 explicit zero at [2,2].

				valuesCExpected = new double[]
				{
					2.0, 3.0,
					12.0, 6.0,
					-4.0, 0.0, 18.0,
					5.0, 6.0, 18.0,
					-13.0
				};

				colIndicesCExpected = new int[]
				{
					0, 3,
					1, 3,
					0, 2, 3,
					0, 1, 3,
					3
				};

				rowOffsetsCExpected = new int[]
				{
					0, 2, 4, 7, 10, 11
				};
			}


			CsrMatrix matrixC = CsrCsrMultiplications.CsrTimesCsrToCsr(matrixA, matrixB, dropNumericalZeros, sortColumnIndicesOfRows: true);

			Assert.Equal(5, matrixC.NumRows);
			Assert.Equal(4, matrixC.NumColumns);
			Assert.Equal(nnzExpected, matrixC.NumNonZeros);

			Assert.Equal(valuesCExpected, matrixC.RawValues);
			Assert.Equal(colIndicesCExpected, matrixC.RawColIndices);
			Assert.Equal(rowOffsetsCExpected, matrixC.RawRowOffsets);
		}

		[Theory]
		[InlineData(false)]
		[InlineData(true)]
		public static void Test864x864Times864x24(bool dropNumericalZeros)
		{
			// Read the matrices from files
			string directoryPath = Path.Combine(AppContext.BaseDirectory, "files", "sparse_864x864_times_864x24");
			CsrMatrix matrixA = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, "csr_matrix_A.txt"));
			CsrMatrix matrixB = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, "csr_matrix_B.txt"));
			CsrMatrix expectedC = CsrMatrixReader.ReadFromFile(Path.Combine(directoryPath, "csr_matrix_C.txt"));

			// Validate inputs
			Assert.Equal(864, matrixA.NumRows);
			Assert.Equal(864, matrixA.NumColumns);
			Assert.Equal(226080, matrixA.NumNonZeros);
			Assert.Equal(864, matrixB.NumRows);
			Assert.Equal(24, matrixB.NumColumns);
			Assert.Equal(5184, matrixB.NumNonZeros);
			Assert.Equal(864, expectedC.NumRows);
			Assert.Equal(24, expectedC.NumColumns);
			Assert.Equal(14328, expectedC.NumNonZeros);

			// Perform operations and compare
			CsrMatrix computedC = CsrCsrMultiplications.CsrTimesCsrToCsr(matrixA, matrixB, dropNumericalZeros, sortColumnIndicesOfRows: true);
			AssertUtilities.AssertEqualCsr(expectedC, computedC, tolerance: 1E-15);
		}
	}
}
