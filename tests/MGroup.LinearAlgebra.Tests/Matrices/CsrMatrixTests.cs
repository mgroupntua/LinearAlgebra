using System;

using MGroup.LinearAlgebra.Commons;
using MGroup.LinearAlgebra.Exceptions;
using MGroup.LinearAlgebra.Implementations;
using MGroup.LinearAlgebra.Matrices;
using MGroup.LinearAlgebra.Tests.TestData;
using MGroup.LinearAlgebra.Tests.Utilities;
using MGroup.LinearAlgebra.Vectors;

using Xunit;

namespace MGroup.LinearAlgebra.Tests.Matrices
{
    /// <summary>
    /// Tests for <see cref="CsrMatrix"/>.
    /// Authors: Serafeim Bakalakos
    /// </summary>
    public static class CsrMatrixTests
    {
        private static readonly MatrixComparer comparer = new MatrixComparer(1E-13);

		[Fact]
		public static void TestCalcAbsRowSums()
		{
			var matrix = CsrMatrix.CreateFromArrays(numRows: 8, numCols: 5,
				values: new double[]
				{
					2.0, -3.0, 4.0,
					-1.0, 5.0,
					7.0, -2.0,
					-4.0, 1.0, -6.0,
					3.0,
					-2.0, -8.0,
					9.0, -1.0
				},
				colIndices: new int[]
				{
					0, 2, 4,
					1, 3,
					0, 4,
					0, 2, 3,
					2,
					1, 4,
					0, 3
				},
				rowOffsets: new int[]
				{
					0, 3, 5, 7, 10, 10, 11, 13, 15
				},
				checkInput: true);

			double[] expected = new double[]
			{
				9.0, 6.0, 9.0, 11.0, 0.0, 3.0, 10.0, 10.0
			};

			double[] computed = matrix.CalcAbsRowSums();

			var comparer = new MatrixComparer(tolerance: 1E-15);
			comparer.AssertEqual(expected, computed);
		}

		[Fact]
        private static void TestClear()
        {
            var zero = Matrix.CreateZero(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols);
            var csr = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
                true);
            csr.Clear();
            comparer.AssertEqual(zero, csr);
        }

		[Fact]
		private static void TestCreateFromDense()
		{
			var dense = Matrix.CreateFromArray(SparseRectangular10by5.Matrix);
			var computed = CsrMatrix.CreateFromDense(dense);
			var expected = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
				SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
				true);
			comparer.AssertEqual(expected, computed);
		}

		[Fact]
        private static void TestEquality()
        {
            var full = Matrix.CreateFromArray(SparseRectangular10by5.Matrix);
            var csr = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
                true);
            Assert.True(csr.Equals(full));
        }

		[Fact(SkipExceptions = new[] { typeof(PerformanceBottleneckException) })]
		private static void TestGetColumn()
        {
			var matrix = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
                true);
            for (int j = 0; j < SparseRectangular10by5.NumCols; ++j)
            {
                Vector colExpected = DenseStrategies.GetColumn(matrix, j);
                Vector colComputed = matrix.GetColumn(j);
                comparer.AssertEqual(colExpected, colComputed);
            }
        }

		[Fact(SkipExceptions = new[] { typeof(PerformanceBottleneckException) })]
		private static void TestGetRow()
        {
            var matrix = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
                true);
            for (int i = 0; i < SparseRectangular10by5.NumRows; ++i)
            {
                Vector rowExpected = DenseStrategies.GetRow(matrix, i);
                Vector rowComputed = matrix.GetRow(i);
                comparer.AssertEqual(rowExpected, rowComputed);
            }
        }

		[Fact]
		private static void TestGetDiagonal()
		{
			var denseMatrix = Matrix.CreateFromArray(SquareInvertible10by10.Matrix);
			var csrMatrix = CsrMatrix.CreateFromDense(denseMatrix);
			var diagonalExpected = Vector.CreateFromArray(SquareInvertible10by10.Diagonal, true);

			var diagonalComputed = Vector.CreateFromArray(csrMatrix.GetDiagonalAsArray());
			comparer.AssertEqual(diagonalExpected, diagonalComputed);

		}

		[Fact]
		public static void TestGetDiagonalAbs()
		{
			double[] values =
			[
				21.0, 1.0, 4.0,
				1.0, -22.0, 2.0, 1.0,
				2.0, 23.0, 1.0, 3.0, 1.0, 1.0,
				4.0, 1.0, -24.0, 2.0, 4.0,
				3.0, 2.0, -25.0, 5.0, 2.0, 1.0,
				1.0, 4.0, 5.0, 26.0, 2.0, 3.0,
				1.0, 2.0, 27.0, 3.0,
				1.0, 3.0, -28.0, 4.0,
				2.0, 2.0, 4.0, -29.0,
				1.0, 3.0, 2.0, 30.0
			];

			int[] colIndices = SparsePosDef10by10.CsrColIndices;
			int[] rowOffsets = SparsePosDef10by10.CsrRowOffsets;
			int n = SparsePosDef10by10.Order;
			var matrix = CsrMatrix.CreateFromArrays(n, n, values, colIndices, rowOffsets, checkInput: true);

			double[] diagonalAbs = matrix.GetDiagonalAbs();
			double[] diagonalAbsExpected = [21, 22, 23, 24, 25, 26, 27, 28, 29, 30];

			Assert.Equal(diagonalAbsExpected, diagonalAbs);
		}

		[Fact]
        private static void TestMatrixCopy()
        {
            var full = Matrix.CreateFromArray(SparseRectangular10by5.Matrix);
            var csr = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets, 
                true);
            comparer.AssertEqual(full, csr.CopyToFullMatrix());
        }

        [Theory]
        [MemberData(nameof(TestSettings.ProvidersToTest), MemberType = typeof(TestSettings))]
        private static void TestMatrixMatrixMultiplication(IImplementationProvider provider)
        {
            TestSettings.RunMultiproviderTest(provider, delegate ()
            {
                var matrix5x5 = Matrix.CreateFromArray(SquareInvertible10by10.Matrix).GetSubmatrix(0, 5, 0, 5); //TODO: add a 5x5 denseMatrix and its products
                var matrix10x10 = Matrix.CreateFromArray(SquareInvertible10by10.Matrix);
                var ATimesMatrix5x5 = Matrix.CreateFromArray(
                    MatrixOperations.MatrixTimesMatrix(SparseRectangular10by5.Matrix, matrix5x5.CopyToArray2D()));
                var ATimesTransposeMatrix5x5 = Matrix.CreateFromArray(
                    MatrixOperations.MatrixTimesMatrix(SparseRectangular10by5.Matrix, matrix5x5.Transpose().CopyToArray2D()));
                var transposeATimesMatrix10x10 = Matrix.CreateFromArray(MatrixOperations.MatrixTimesMatrix(
                    MatrixOperations.Transpose(SparseRectangular10by5.Matrix), matrix10x10.CopyToArray2D()));
                var transposeATimesTransposeMatrix10x10 = Matrix.CreateFromArray(MatrixOperations.MatrixTimesMatrix(
                    MatrixOperations.Transpose(SparseRectangular10by5.Matrix), matrix10x10.Transpose().CopyToArray2D()));
                var matrix10x10TimesA = Matrix.CreateFromArray(
                    MatrixOperations.MatrixTimesMatrix(matrix10x10.CopyToArray2D(), SparseRectangular10by5.Matrix));
                var transposeMatrix10x10TimesA = Matrix.CreateFromArray(
                    MatrixOperations.MatrixTimesMatrix(matrix10x10.Transpose().CopyToArray2D(), SparseRectangular10by5.Matrix));
                var matrix5x5TimesTransposeA = Matrix.CreateFromArray(
                    MatrixOperations.MatrixTimesMatrix(matrix5x5.CopyToArray2D(),
                    MatrixOperations.Transpose(SparseRectangular10by5.Matrix)));
                var transposeMatrix5x5TimesTransposeA = Matrix.CreateFromArray(
                    MatrixOperations.MatrixTimesMatrix(matrix5x5.Transpose().CopyToArray2D(),
                    MatrixOperations.Transpose(SparseRectangular10by5.Matrix)));

                var A = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                   SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
                   true);

                // MultiplyRight()
                comparer.AssertEqual(ATimesMatrix5x5, A.MultiplyRight(matrix5x5, false, false));
                comparer.AssertEqual(ATimesTransposeMatrix5x5, A.MultiplyRight(matrix5x5, false, true));
                comparer.AssertEqual(transposeATimesMatrix10x10, A.MultiplyRight(matrix10x10, true, false));
                comparer.AssertEqual(transposeATimesTransposeMatrix10x10, A.MultiplyRight(matrix10x10, true, true));

                // MultiplyLeft()
                comparer.AssertEqual(matrix10x10TimesA, A.MultiplyLeft(matrix10x10, false, false));
                comparer.AssertEqual(transposeMatrix10x10TimesA, A.MultiplyLeft(matrix10x10, false, true));
                comparer.AssertEqual(matrix5x5TimesTransposeA, A.MultiplyLeft(matrix5x5, true, false));
                comparer.AssertEqual(transposeMatrix5x5TimesTransposeA, A.MultiplyLeft(matrix5x5, true, true));
            });
        }

        [Theory]
        [MemberData(nameof(TestSettings.ProvidersToTest), MemberType = typeof(TestSettings))]
        private static void TestMatrixVectorMultiplication(IImplementationProvider provider)
        {
            TestSettings.RunMultiproviderTest(provider, delegate ()
            {
                // MultiplyRight() - untransposed - rows > cols
                var A = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                    SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
                    true);
                var x5 = Vector.CreateFromArray(SparseRectangular10by5.Lhs5);
                var b10Expected = Vector.CreateFromArray(SparseRectangular10by5.Rhs10);
                Vector b10Computed = A.Multiply(x5, false);
                comparer.AssertEqual(b10Expected, b10Computed);

                // MultiplyRight() - transposed - rows > cols
                var x10 = Vector.CreateFromArray(SparseRectangular10by5.Lhs10);
                var b5Expected = Vector.CreateFromArray(SparseRectangular10by5.Rhs5);
                Vector b5Computed = A.Multiply(x10, true);
                comparer.AssertEqual(b5Expected, b5Computed);

                // MultiplyVectorSection()
                var x15 = Vector.CreateWithValue(5, 1000.0).Append(x5);
                var b20Expected = Vector.CreateWithValue(10, 10.0).Append(A.Multiply(x5, false));
                var b20Computed = Vector.CreateWithValue(20, 10.0);
                A.MultiplyVectorSection(x15, 5, b20Computed, 10);
                comparer.AssertEqual(b20Expected, b20Computed);

                // MultiplyRight() - untransposed - rows < cols
                var B = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumCols, SparseRectangular10by5.NumRows,
                    SparseRectangular10by5.CscValues, SparseRectangular10by5.CscRowIndices, SparseRectangular10by5.CscColOffsets,
                    true);
                var y10 = Vector.CreateFromArray(SparseRectangular10by5.Lhs10);
                var c5Expected = Vector.CreateFromArray(SparseRectangular10by5.Rhs5);
                Vector c5Computed = B.Multiply(y10, false);
                comparer.AssertEqual(c5Expected, c5Computed);

                // MultiplyRight() - transposed - rows < cols
                var y5 = Vector.CreateFromArray(SparseRectangular10by5.Lhs5);
                var c10Expected = Vector.CreateFromArray(SparseRectangular10by5.Rhs10);
                Vector c10Computed = B.Multiply(y5, true);
                comparer.AssertEqual(c10Expected, c10Computed);
            });
        }

        [Theory]
        [MemberData(nameof(TestSettings.ProvidersToTest), MemberType = typeof(TestSettings))]
        private static void TestMatrixVectorMultiplicationIntoResult(IImplementationProvider provider)
        {
            TestSettings.RunMultiproviderTest(provider, delegate ()
            {
                // The result vectors will first be set to some non zero values to make sure that the result overwrites 
                // them instead of being added to them.

                // MultiplyIntoResult() - untransposed 
                var A = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                    SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
                    true);
                var x5 = Vector.CreateFromArray(SparseRectangular10by5.Lhs5);
                var b10Expected = Vector.CreateFromArray(SparseRectangular10by5.Rhs10);
                Vector b10Computed = Vector.CreateWithValue(SparseRectangular10by5.NumRows, 1.0);
                //Vector bComputed = Vector.CreateZero(SparseRectangular10by5.NumRows);
                A.MultiplyIntoResult(x5, b10Computed, false);
                comparer.AssertEqual(b10Expected, b10Computed);

                // MultiplyIntoResult() - transposed
                var x10 = Vector.CreateFromArray(SparseRectangular10by5.Lhs10);
                var b5Expected = Vector.CreateFromArray(SparseRectangular10by5.Rhs5);
                Vector b5Computed = Vector.CreateWithValue(SparseRectangular10by5.NumCols, 1.0);
                A.MultiplyIntoResult(x10, b5Computed, true);
                comparer.AssertEqual(b5Expected, b5Computed);
            });
        }

		[Fact]

		public static void TestNormalizeMaxAbs()
		{
			// Arrange: 8x6 matrix
			//
			// [  2,  0, -4,  1,  0,  0 ]
			// [  0, -3,  6,  0,  0, -2 ]
			// [ -2,  4,  0, -8,  0,  0 ]
			// [  0,  0,  5, -1,  0,  2 ]
			// [ -7,  0,  0,  0,  3, -1 ]
			// [  0,  9, -3,  0,  0,  0 ]
			// [  4, -2,  0,  0,  6,  0 ]
			// [  0,  0, -5,  2, -10, 0 ]

			double[] values =
			{
				 2, -4,  1,
				-3,  6, -2,
				-2,  4, -8,
				 5, -1,  2,
				-7,  3, -1,
				 9, -3,
				 4, -2,  6,
				-5,  2, -10
			};

			int[] colIndices =
			{
				0, 2, 3,
				1, 2, 5,
				0, 1, 3,
				2, 3, 5,
				0, 4, 5,
				1, 2,
				0, 1, 4,
				2, 3, 4
			};

			int[] rowOffsets = { 0, 3, 6, 9, 12, 15, 17, 20, 23 };

			// Expected normalized values:
			//
			// Row 0: divide by 4
			// Row 1: divide by 6
			// Row 2: divide by 8
			// Row 3: divide by 5
			// Row 4: divide by 7
			// Row 5: divide by 9
			// Row 6: divide by 6
			// Row 7: divide by 10
			double[] expectedValues =
			{
				0.5, 1.0,  0.25,
				0.5,  1.0, 1.0 / 3.0,
				0.25, 0.5, 1.0,
				1.0, 0.2,  0.4,
				1.0,  3.0 / 7.0, 1.0 / 7.0,
				1.0, 1.0 / 3.0,
				2.0 / 3.0, 1.0 / 3.0, 1.0,
				0.5,  0.2, 1.0
			};

			int[] expectedColIndices = (int[])colIndices.Clone();
			int[] expectedRowOffsets = (int[])rowOffsets.Clone();

			var matrix = CsrMatrix.CreateFromArrays(8, 6, values, colIndices, rowOffsets, checkInput: true);
			matrix.NormalizeMaxAbs();

			// Assert
			var comparer = new MatrixComparer(tolerance: 1E-30);
			comparer.AssertEqual(expectedValues, matrix.RawValues);
			Assert.Equal(expectedColIndices, matrix.RawColIndices);
			Assert.Equal(expectedRowOffsets, matrix.RawRowOffsets);
		}

		[Theory]
		[InlineData("square, aligned")]
		[InlineData("rectangular, misaligned")]
		public static void TestReduceByBlocksEmpty(string example)
		{
			CsrMatrix matrix;
			int[] blockSizes;
			CsrMatrix expectedReduced;
			if (example == "square, aligned")
			{
				(matrix, blockSizes, expectedReduced) = CreateSquareMatrixCase();
			}
			else if (example == "rectangular, misaligned")
			{
				(matrix, blockSizes, expectedReduced) = CreateSquareMatrixCase();
			}
			else
			{
				throw new NotImplementedException();
			}

			CsrMatrix reduced = matrix.ReduceByBlocksEmpty(rowBlockSize: blockSizes[0], colBlockSize: blockSizes[1]);
			expectedReduced.SetAllNonZeros(0.0);
			AssertUtilities.AssertEqualCsr(expectedReduced, reduced, tolerance: 1E-30);
		}

		[Theory]
		[InlineData("square, aligned")]
		[InlineData("rectangular, misaligned")]
		public static void TestReduceByBlocksFroberniusNorm(string example)
		{
			CsrMatrix matrix;
			int[] blockSizes;
			CsrMatrix expectedReduced;
			if (example == "square, aligned")
			{
				(matrix, blockSizes, expectedReduced) = CreateSquareMatrixCase();
			}
			else if (example == "rectangular, misaligned")
			{
				(matrix, blockSizes, expectedReduced) = CreateSquareMatrixCase();
			}
			else
			{
				throw new NotImplementedException();
			}

			CsrMatrix reduced = matrix.ReduceByBlocksFroberniusNorm(rowBlockSize: blockSizes[0], colBlockSize: blockSizes[1]);
			AssertUtilities.AssertEqualCsr(expectedReduced, reduced, tolerance: 1E-30);
		}

		[Fact]
		public static void TestScaleRows()
		{
			int n = Poisson1D_12Elements.SystemOrder;
			int[] colIndices = Poisson1D_12Elements.SystemMatrixCsrColIndices;
			int[] rowOffsets = Poisson1D_12Elements.SystemMatrixCsrRowOffsets;
			var matrix = CsrMatrix.CreateFromArrays(n, n, Poisson1D_12Elements.SystemMatrixCsrValues, colIndices, rowOffsets, checkInput: true);
			double[] diagonal = Poisson1D_12Elements.SystemMatrixDiagonal;

			matrix.ScaleRows(diagonal, invertDiagonal: true);
			double[] scaledValuesExpected = Poisson1D_12Elements.SystemMatrixNormalizedCsrValues;

			var comparer = new MatrixComparer(tolerance: 1E-20);
			comparer.AssertEqual(scaledValuesExpected, matrix.RawValues);
		}

		[Fact]
		public static void TestSortColumnIndicesOfEachRow()
		{
			int numRows = 7;
			int numCols = 9;

			int[] rowOffsets =
			{
				0, 3, 5, 5, 9, 11, 14, 16
			};

			int[] colIndices =
			{
				7, 2, 5,
				8, 0,
				// Row 2 (empty)
				6, 3, 1, 8,
				4, 2,
				5, 0, 7,
				3, 1
			};

			double[] values =
			{
				70.0, 20.0, 50.0,
				80.0, 10.0,
				// Row 2 (empty)
				60.0, 30.0, 10.0, 80.0,
				40.0, 20.0,
				50.0, 10.0, 70.0,
				30.0, 10.0
			};

			int[] expectedRowOffsets = new[] { 0, 3, 5, 5, 9, 11, 14, 16 }; // Sorting must not change the row structure.

			int[] expectedColIndices =
			{
				2, 5, 7,
				0, 8,
				// Empty row
				1, 3, 6, 8,
				2, 4,
				0, 5, 7,
				1, 3
			};

			double[] expectedValues =
			{
				20.0, 50.0, 70.0,
				10.0, 80.0,
				// Empty row
				10.0, 30.0, 60.0, 80.0,
				20.0, 40.0,
				10.0, 50.0, 70.0,
				10.0, 30.0
			};

			var csr = CsrMatrix.CreateFromArrays(numRows, numCols, values, colIndices, rowOffsets, checkInput: true);
			csr.SortColumnIndicesOfEachRow();

			Assert.Equal(expectedColIndices, colIndices);
			Assert.Equal(expectedValues, values);
			Assert.Equal(expectedRowOffsets, rowOffsets);
		}

		[Fact] //TODO: If the explicit transposition becomes abstracted behind a provider, then this should also be a Theory
        private static void TestTransposition()
        {
            var matrix = CsrMatrix.CreateFromArrays(SparseRectangular10by5.NumRows, SparseRectangular10by5.NumCols,
                SparseRectangular10by5.CsrValues, SparseRectangular10by5.CsrColIndices, SparseRectangular10by5.CsrRowOffsets,
                true);
            var transposeExpected = Matrix.CreateFromArray(MatrixOperations.Transpose(SparseRectangular10by5.Matrix));

            // TransposeToCSC()
            CscMatrix transposeCsc = matrix.TransposeToCSC(true);
            comparer.AssertEqual(transposeExpected, transposeCsc);

            // TransposeToCSR()
            CsrMatrix transposeCsr = matrix.TransposeToCSR();
            comparer.AssertEqual(transposeExpected, transposeCsr);
        }

		// Test case 1: 12 x 12 matrix with 3 x 3 blocks. The result is a 4 x 4 matrix.
		private static (CsrMatrix Input, int[] blockSizes, CsrMatrix Expected) CreateSquareMatrixCase()
		{
			double[] values =
			{
				 3, -4,  // Row 0: columns 0, 7
				-4,  3,  // Row 1: columns 1, 8
				12,      // Row 2: column 2
				 5,      // Row 3: column 3
			   -12,      // Row 4: column 4
				-6,      // Row 6: column 0
				 8,      // Row 7: column 1
				 2,      // Row 8: column 9
				-3,      // Row 9: column 10
				 4,      // Row 10: column 11
			   -12       // Row 11: column 4
			};

			int[] colIndices =
			{
				0, 7,
				1, 8,
				2,
				3,
				4,
				0,
				1,
				9,
				10,
				11,
				4
			};

			int[] rowOffsets =
			{
				0,  2,  4,  5,
				6,  7,  7,  8,
				9, 10, 11, 12,
				13
			};

			var input = CsrMatrix.CreateFromArrays(12, 12, values, colIndices, rowOffsets, checkInput: true);

			// Nonempty blocks: (0,0) = 13, (0,2) = 5, (1,1) = 13, (2,0) = 10, (2,3) = 2, (3,1) = 12, (3,3) = 5.
			double[] expectedValues =
			{
				13, 5,
				13,
				10, 2,
				12, 5
			};

			int[] expectedColIndices =
			{
				0, 2,
				1,
				0, 3,
				1, 3
			};

			int[] expectedRowOffsets =
			{
				0, 2, 3, 5, 7
			};

			var expected = CsrMatrix.CreateFromArrays(4, 4, expectedValues, expectedColIndices, expectedRowOffsets, checkInput: true);

			return (input, [3, 3], expected);
		}

		// Test case 2: 14 x 17 matrix with 6 x 4 blocks. The result is a 3 x 5 matrix.
		private static (CsrMatrix Input, CsrMatrix Expected) CreateRectangularMatrixCase()
		{

			double[] values =
			{
				 3, -4,  12, // Row 0: columns 0, 5, 16
				-4,  3,  -5, // Row 1: columns 1, 6, 16
				12,           // Row 2: column 2
				 5,           // Row 6: column 3
			   -12,           // Row 7: column 4
				-6,           // Row 9: column 12
				 8,           // Row 10: column 13
				-3,           // Row 12: column 8
				 4            // Row 13: column 9
			};

			int[] colIndices =
			{
				0, 5, 16,
				1, 6, 16,
				2,
				3,
				4,
				12,
				13,
				8,
				9
			};

			int[] rowOffsets =
			{
				0,  3,  6,  7,  7,  7,  7,
				8,  9,  9, 10, 11, 11, 12, 13
			};

			var input = CsrMatrix.CreateFromArrays(14, 17, values, colIndices, rowOffsets, checkInput: true);

			// Hand-calculated block norms:
			// Block (0,0): sqrt(3^2 + (-4)^2 + 12^2) = 13.
			// Block (0,1): sqrt((-4)^2 + 3^2) = 5.
			// Block (0,4): sqrt(12^2 + (-5)^2) = 13.
			// Block (1,0): sqrt(5^2 + (-12)^2) = 13.
			// Block (1,3): sqrt((-6)^2 + 8^2) = 10.
			// Block (2,2): sqrt((-3)^2 + 4^2) = 5.

			double[] expectedValues =
			{
				13, 5, 13,
				13, 10,
				5
			};

			int[] expectedColIndices =
			{
				0, 1, 4,
				0, 3,
				2
			};

			int[] expectedRowOffsets =
			{
				0, 3, 5, 6
			};

			var expected = CsrMatrix.CreateFromArrays(3, 5, expectedValues, expectedColIndices, expectedRowOffsets, checkInput: true);

			return (input, expected);
		}
	}
}
