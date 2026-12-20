using MGroup.LinearAlgebra.Commons;
using MGroup.LinearAlgebra.Exceptions;
using MGroup.LinearAlgebra.Implementations;
using MGroup.LinearAlgebra.Matrices;
using MGroup.LinearAlgebra.Reordering;
using MGroup.LinearAlgebra.Tests.TestData;
using MGroup.LinearAlgebra.Tests.Utilities;
using MGroup.LinearAlgebra.Vectors;

using Xunit;

namespace MGroup.LinearAlgebra.Tests.Matrices
{
	/// <summary>
	/// Tests for <see cref="SymmetricCscMatrix"/>.
	/// Authors: Serafeim Bakalakos
	/// </summary>
	public static class SymmetricCscMatrixTests
	{
		private static readonly MatrixComparer comparer = new MatrixComparer(1E-13);

		[Fact(SkipExceptions = new[] { typeof(PerformanceBottleneckException) })]
		public static void TestEquality()
		{
			var full = Matrix.CreateFromArray(SparsePosDef10by10.Matrix);
			var cscSymm = SymmetricCscMatrix.CreateFromArrays(
				SparsePosDef10by10.Order, SparsePosDef10by10.SymmetricCscValues, 
				SparsePosDef10by10.SymmetricCscRowIndices, SparsePosDef10by10.SymmetricCscColOffsets,
				true);
			Assert.True(cscSymm.Equals(full));
		}

		[Theory]
		[MemberData(nameof(TestSettings.ProvidersToTest), MemberType = typeof(TestSettings))]
		public static void TestMatrixVectorMultiplication(IImplementationProvider provider)
		{
			TestSettings.RunMultiproviderTest(provider, delegate ()
			{
				var A = SymmetricCscMatrix.CreateFromArrays(
					SparsePosDef10by10.Order, SparsePosDef10by10.SymmetricCscValues,
					SparsePosDef10by10.SymmetricCscRowIndices, SparsePosDef10by10.SymmetricCscColOffsets,
					true);

				// Multiply() - untransposed
				var x = Vector.CreateFromArray(SparsePosDef10by10.Lhs);
				var bExpected = Vector.CreateFromArray(SparsePosDef10by10.Rhs);
				IVector bComputed = A.Multiply(x, false);
				comparer.AssertEqual(bExpected, bComputed);

				// Multiply() - transposed
				x = Vector.CreateFromArray(SparsePosDef10by10.Lhs);
				bExpected = Vector.CreateFromArray(SparsePosDef10by10.Rhs); // same as before, since the matrix is symmetric
				bComputed = A.Multiply(x, true);
				comparer.AssertEqual(bExpected, bComputed);

				// MultiplyRight() - untransposed
				x = Vector.CreateFromArray(SparsePosDef10by10.Lhs);
				bExpected = Vector.CreateFromArray(SparsePosDef10by10.Rhs);
				Vector bDenseComputed = A.MultiplyRight(x, false);
				comparer.AssertEqual(bExpected, bDenseComputed);

				// MultiplyRight() - transposed
				x = Vector.CreateFromArray(SparsePosDef10by10.Lhs);
				bExpected = Vector.CreateFromArray(SparsePosDef10by10.Rhs); // same as before, since the matrix is symmetric
				bDenseComputed = A.MultiplyRight(x, true);
				comparer.AssertEqual(bExpected, bDenseComputed);
			});
		}

		[Theory]
		[MemberData(nameof(TestSettings.ProvidersToTest), MemberType = typeof(TestSettings))]
		public static void TestMatrixVectorMultiplicationIntoResult(IImplementationProvider provider)
		{
			TestSettings.RunMultiproviderTest(provider, delegate ()
			{
				// The result vectors will first be set to some non zero values to make sure that the result overwrites 
				// them instead of being added to them.
				var A = SymmetricCscMatrix.CreateFromArrays(
					SparsePosDef10by10.Order, SparsePosDef10by10.SymmetricCscValues,
					SparsePosDef10by10.SymmetricCscRowIndices, SparsePosDef10by10.SymmetricCscColOffsets,
					true);

				// MultiplyIntoResult() - untransposed
				var x = Vector.CreateFromArray(SparsePosDef10by10.Lhs);
				var bExpected = Vector.CreateFromArray(SparsePosDef10by10.Rhs);
				Vector bComputed = Vector.CreateWithValue(SparsePosDef10by10.Order, 1.0);
				A.MultiplyIntoResult(x, bComputed, false);
				comparer.AssertEqual(bExpected, bComputed);

				// MultiplyIntoResult() - transposed
				x = Vector.CreateFromArray(SparsePosDef10by10.Lhs);
				bExpected = Vector.CreateFromArray(SparsePosDef10by10.Rhs);
				bComputed = Vector.CreateWithValue(SparsePosDef10by10.Order, 1.0);
				A.MultiplyIntoResult(x, bComputed, true);
				comparer.AssertEqual(bExpected, bComputed);
			});
		}

		[Fact]
		public static void TestPermuteRowsAndCols()
		{
			var matrixA = SymmetricCscMatrix.CreateFromArrays(
					SparsePosDef10by10.Order, SparsePosDef10by10.SymmetricCscValues,
					SparsePosDef10by10.SymmetricCscRowIndices, SparsePosDef10by10.SymmetricCscColOffsets,
					true);

			int[] inversePermutationArray = SparsePosDef10by10.MatlabPermutationAMD;
			var permutation = Permutation.CreateWithInversePermutation(inversePermutationArray);
			SymmetricCscMatrix matrixBComputed = matrixA.PermuteRowsAndCols(permutation);

			var matrixBExpected = Matrix.CreateFromArray(new double[,]
			{
				{ 21.0,  1.0,  0.0,  0.0,  0.0,  0.0,  4.0,  0.0,  0.0,  0.0 },
				{  1.0, 22.0,  0.0,  0.0,  0.0,  2.0,  0.0,  0.0,  0.0,  1.0 },
				{  0.0,  0.0, 29.0,  0.0,  4.0,  0.0,  0.0,  0.0,  2.0,  0.0 },
				{  0.0,  0.0,  0.0, 30.0,  2.0,  0.0,  0.0,  1.0,  3.0,  0.0 },
				{  0.0,  0.0,  4.0,  2.0, 28.0,  1.0,  0.0,  0.0,  0.0,  3.0 },
				{  0.0,  2.0,  0.0,  0.0,  1.0, 23.0,  1.0,  3.0,  1.0,  0.0 },
				{  4.0,  0.0,  0.0,  0.0,  0.0,  1.0, 24.0,  2.0,  4.0,  0.0 },
				{  0.0,  0.0,  0.0,  1.0,  0.0,  3.0,  2.0, 25.0,  5.0,  2.0 },
				{  0.0,  0.0,  2.0,  3.0,  0.0,  1.0,  4.0,  5.0, 26.0,  0.0 },
				{  0.0,  1.0,  0.0,  0.0,  3.0,  0.0,  0.0,  2.0,  0.0, 27.0 }
			});

			double[] valuesExpected =
			{
				21.0,
				1.0, 22.0,
				29.0,
				30.0,
				4.0, 2.0, 28.0,
				2.0, 1.0, 23.0,
				4.0, 1.0, 24.0,
				1.0, 3.0, 2.0, 25.0,
				2.0, 3.0, 1.0, 4.0, 5.0, 26.0,
				1.0, 3.0, 2.0, 27.0
			};

			int[] rowIndicesExpected =
			{
				0,
				0, 1,
				2,
				3,
				2, 3, 4,
				1, 4, 5,
				0, 5, 6,
				3, 5, 6, 7,
				2, 3, 5, 6, 7, 8,
				1, 4, 7, 9
			};

			int[] colOffsetsExpected =
			{
				 0, 1, 3, 4, 5, 8, 11, 14, 18, 24, 28
			};

			double tol = 1E-20;
			var comparer = new MatrixComparer(tol);
			Assert.True(comparer.AreEqual(matrixBExpected, matrixBComputed));
			Assert.Equal(valuesExpected, matrixBComputed.RawValues);
			Assert.Equal(rowIndicesExpected, matrixBComputed.RawRowIndices);
			Assert.Equal(colOffsetsExpected, matrixBComputed.RawColOffsets);
		}
	}
}
