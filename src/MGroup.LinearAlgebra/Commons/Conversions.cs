using System;

using MGroup.LinearAlgebra.Matrices;
using MGroup.LinearAlgebra.Matrices.Builders;

//TODO: All the functions in this namespace serve to copy entries to other positions. They should be performed in C and Pinvoked.
//      Some might exist in MKL, thus I should use that one instead. In C# I should write the Pinvoke methods and wrap them in
//      classes, in order to group them and simplify the naming. Naming the functions in C code should be done used abbreviations
//      e.g. c=colMajor, p=packed, l=lower, 2=to etc. Optionally I could use OpenMP (CUDA is meaningless here) for some of these. 
//      This also serves as OpenMP practice.
//TODO: Have a separate conversions class for testing and use MKL (BLAS) routines.
//TODO: Too many methods that are difficult to find. Organize them somehow.
//TODO: See https://software.intel.com/en-us/mkl-developer-reference-c-lapack-auxiliary-routines "?tfttp" and beyond.
namespace MGroup.LinearAlgebra.Commons
{
	/// <summary>
	/// Low level array operations to convert between matrix storage formats.
	/// </summary>
	public static class Conversions
	{
		public static double[,] Array2DLowerToSymmetric(double[,] array2D)
		{
			if (array2D.GetLength(0) != array2D.GetLength(1))
			{
				throw new ArgumentException("The provided matrix is not square");
			}
			int n = array2D.GetLength(0);
			double[,] symm = new double[n, n];
			Array.Copy(array2D, symm, n * n);
			for (int i = 0; i < n; ++i)
			{
				for (int j = 0; j < i; ++j)
				{
					symm[j, i] = symm[i, j];
				}
			}
			return symm;
		}

		public static double[,] Array2DUpperToSymmetric(double[,] array2D)
		{
			if (array2D.GetLength(0) != array2D.GetLength(1))
			{
				throw new ArgumentException("The provided matrix is not square");
			}
			int n = array2D.GetLength(0);
			double[,] symm = new double[n, n];
			Array.Copy(array2D, symm, n * n);
			for (int i = 0; i < n; ++i)
			{
				for (int j = 0; j < i; ++j)
				{
					symm[i, j] = symm[j, i];
				}
			}
			return symm;
		}

		public static double[] Array2DToFullColMajor(double[,] array2D)
		{
			int numRows = array2D.GetLength(0);
			int numColumns = array2D.GetLength(1);
			double[] array1D = new double[numRows * numColumns];
			int idxCounter = -1;
			for (int j = 0; j < numColumns; ++j) //The order of loops is important
			{
				for (int i = 0; i < numRows; ++i)
				{
					array1D[++idxCounter] = array2D[i, j];
				}
			}
			return array1D;
		}

		public static double[] Array2DToFullRowMajor(double[,] array2D)
		{
			int numRows = array2D.GetLength(0);
			int numColumns = array2D.GetLength(1);
			double[] array1D = new double[numRows * numColumns];
			for (int i = 0; i < numRows; ++i)
			{
				for (int j = 0; j < numColumns; ++j)
				{
					array1D[i * numColumns + j] = array2D[i, j];
				}
			}
			return array1D;
		}

		public static double[] Array2DToPackedLowerColMajor(double[,] array2D)
		{
			if (array2D.GetLength(0) != array2D.GetLength(1))
			{
				throw new ArgumentException("The provided matrix is not square");
			}
			int n = array2D.GetLength(0);
			double[] array1D = new double[(n * (n + 1)) / 2];
			int counter = 0; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int j = 0; j < n; ++j)
			{
				for (int i = j; i < n; ++i)
				{
					array1D[counter] = array2D[i, j];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
			return array1D;
		}

		public static double[] Array2DToPackedLowerRowMajor(double[,] array2D)
		{
			if (array2D.GetLength(0) != array2D.GetLength(1))
			{
				throw new ArgumentException("The provided matrix is not square");
			}
			int n = array2D.GetLength(0);
			double[] array1D = new double[(n * (n + 1)) / 2];
			int counter = 0; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int i = 0; i < n; ++i)
			{
				for (int j = 0; j <= i; ++j)
				{
					array1D[counter] = array2D[i, j];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
			return array1D;
		}

		public static double[] Array2DToPackedUpperColMajor(double[,] array2D)
		{
			if (array2D.GetLength(0) != array2D.GetLength(1))
			{
				throw new ArgumentException("The provided matrix is not square");
			}
			int n = array2D.GetLength(0);
			double[] array1D = new double[(n * (n + 1)) / 2];
			int counter = 0; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i <= j; ++i)
				{
					array1D[counter] = array2D[i, j];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
			return array1D;
		}

		public static double[] Array2DToPackedUpperRowMajor(double[,] array2D)
		{
			if (array2D.GetLength(0) != array2D.GetLength(1))
			{
				throw new ArgumentException("The provided matrix is not square");
			}
			int n = array2D.GetLength(0);
			double[] array1D = new double[(n * (n + 1)) / 2];
			int counter = 0; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int i = 0; i < n; ++i)
			{
				for (int j = i; j < n; ++j)
				{
					array1D[counter] = array2D[i, j];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
			return array1D;
		}

		public static double[] ColumnMajorToRowMajor(double[] colMajor, int numRows, int numCols)
		{
			double[] rowMajor = new double[numRows * numCols];
			int idxCounter = -1;
			for (int i = 0; i < numRows; ++i) // The order of loops is important
			{
				for (int j = 0; j < numCols; ++j)
				{
					rowMajor[++idxCounter] = colMajor[j * numRows + i];
				}
			}
			return rowMajor;
		}

		// TODO: This is no longer a conversion per se. I need to organize these methods
		public static void CopyUpperToLowerColMajor(double[] squareFullMatrix, int order)
		{
			for (int j = 0; j < order; ++j)
			{
				for (int i = 0; i < j; ++i)
				{
					squareFullMatrix[i * order + j] = squareFullMatrix[j * order + i];
				}
			}
		}

		public static CscMatrix CsrToCsc(CsrMatrix csr)
		{
			int nnz = csr.NumNonZeros;
			var cscValues = new double[nnz];
			var cscRowIndices = new int[nnz];
			var cscColOffsets = new int[csr.NumColumns + 1];
			CsrToCsc(csr.NumRows, csr.NumColumns, csr.RawRowOffsets, csr.RawColIndices, csr.RawValues, cscColOffsets, cscRowIndices, cscValues);

			return CscMatrix.CreateFromArrays(csr.NumRows, csr.NumColumns, cscValues, cscRowIndices, cscColOffsets, false);
		}

		/// <summary>
		/// Copied from 
		/// https://github.com/scipy/scipy/blob/3b36a574dc657d1ca116f6e230be694f3de31afc/scipy/sparse/sparsetools/csr.h#L376.
		/// Compute B = A for CSR matrix A, CSC matrix B.
		/// Also, with the appropriate arguments can also be used to:
		///   - compute B = A ^ t for CSR matrix A, CSR matrix B
		///   - compute B = A ^ t for CSC matrix A, CSC matrix B
		///   - convert CSC->CSR
		/// Complexity: Linear.  Specifically O(nnz(A) + max(numRows,numColumns))
		/// </summary>
		/// <param name="numRows">Number of rows in A.</param>
		/// <param name="numColumns">Number of columns in A.</param>
		/// <param name="rowOffsetsA">Row pointers. Size = numRows+1.</param>
		/// <param name="colIndicesA">Column indices. Size = nnz(A). They are not assumed to be in sorted order.</param>
		/// <param name="valuesA">Non-zero values. Size = nnz(A).</param>
		/// <param name="colOffsetsB">Preallocated ouput argument. Column pointers. Size = numColumns+1</param>
		/// <param name="rowIndicesB">Preallocated ouput argument. Row indices. Size = nnz(A). They will be in sorted order.</param>
		/// <param name="valuesB">Preallocated ouput argument. Non-zero values. Size = nnz(A).</param>
		public static void CsrToCsc(int numRows, int numColumns, int[] rowOffsetsA, int[] colIndicesA, double[] valuesA, int[] colOffsetsB, int[] rowIndicesB, double[] valuesB)
		{
			int nnz = rowOffsetsA[numRows];

			// Count the number of non-zero entries per column of A
			for (int n = 0; n < nnz; n++)
			{
				colOffsetsB[colIndicesA[n]]++;
			}

			// Find colOffsetsB by accumulating the nnz per column
			for (int col = 0, cumsum = 0; col < numColumns; col++)
			{
				int temp = colOffsetsB[col];
				colOffsetsB[col] = cumsum;
				cumsum += temp;
			}
			colOffsetsB[numColumns] = nnz;

			// Find rowIndicesB and valuesB
			for (int row = 0; row < numRows; row++)
			{
				int start = rowOffsetsA[row];
				int end = rowOffsetsA[row + 1];
				for (int t = start; t < end; t++)
				{
					int col = colIndicesA[t];
					int dest = colOffsetsB[col];

					rowIndicesB[dest] = row;
					valuesB[dest] = valuesA[t];

					colOffsetsB[col]++; // This will point dest to the next entry of the column, but it changes colOffsetsB
				}
			}

			// Each entry of colOffsetsB now points to the start of the next column. Shift them back.
			for (int col = 0, last = 0; col <= numColumns; col++)
			{
				int temp = colOffsetsB[col];
				colOffsetsB[col] = last;
				last = temp;
			}
		}

		public static double[] CsrToPackedUpperColMajor(int numCols, double[] values, int[] rowOffsets, int[] colIndices)
		{
			var pck = new double[(numCols * (numCols + 1)) / 2];
			for (int i = 0; i < numCols; ++i)
			{
				int rowStart = rowOffsets[i];
				int rowEnd = rowOffsets[i + 1]; //exclusive
				for (int k = rowStart; k < rowEnd; ++k)
				{
					int j = colIndices[k];
					if (j >= i) //TODO: optimizations are possible. If the csr arrays are sorted, then locate diagonal first.
					{
						pck[i + ((j + 1) * j) / 2] = values[k];
					}
				}
			}
			return pck;
		}


		public static double[,] FullColMajorToArray2D(double[] array1D, int numRows, int numColumns)
		{
			double[,] array2D = new double[numRows, numColumns];
			for (int j = 0; j < numColumns; ++j)
			{
				for (int i = 0; i < numRows; ++i)
				{
					array2D[i, j] = array1D[j * numRows + i];
				}
			}
			return array2D;
		}

		public static SymmetricCscMatrix CsrToSymmetricCsc(CsrMatrix csr)
		{
			Preconditions.CheckSquare(csr);

			int numRows = csr.NumRows;
			int numColumns = csr.NumColumns;
			double[] valuesA = csr.RawValues;
			int[] colIndicesA = csr.RawColIndices;
			int[] rowOffsetsA = csr.RawRowOffsets;

			// Count the number of non-zero entries per column of A
			int[] upperOffsetsA = FindUpperTriangleOffsetsCsr(numRows, rowOffsetsA, colIndicesA);
			var colOffsetsB = new int[numColumns + 1];
			for (int row = 0; row < numRows; row++)
			{
				int start = upperOffsetsA[row];
				int end = rowOffsetsA[row + 1];
				for (int t = start; t < end; t++)
				{
					int col = colIndicesA[t];
					colOffsetsB[col]++;
				}
			}

			// Find colOffsetsB by accumulating the nnz of the upper triangle per column
			int nnzUpper = 0;
			for (int col = 0; col < numColumns; col++)
			{
				int temp = colOffsetsB[col];
				colOffsetsB[col] = nnzUpper;
				nnzUpper += temp;
			}
			colOffsetsB[numColumns] = nnzUpper;

			// Find rowIndicesB and valuesB
			var rowIndicesB = new int[nnzUpper];
			var valuesB = new double[nnzUpper];
			for (int row = 0; row < numRows; row++)
			{
				int start = upperOffsetsA[row];
				int end = rowOffsetsA[row + 1];
				for (int t = start; t < end; t++)
				{
					int col = colIndicesA[t];
					int dest = colOffsetsB[col];

					rowIndicesB[dest] = row;
					valuesB[dest] = valuesA[t];

					colOffsetsB[col]++; // This will point dest to the next entry of the column, but it changes colOffsetsB
				}
			}

			// Each entry of colOffsetsB now points to the start of the next column. Shift them back.
			for (int col = 0, last = 0; col <= numColumns; col++)
			{
				int temp = colOffsetsB[col];
				colOffsetsB[col] = last;
				last = temp;
			}

			return SymmetricCscMatrix.CreateFromArrays(numRows, valuesB, rowIndicesB, colOffsetsB, false);
		}

		/// <summary>
		/// Extract the lower part only. Both I/O are column major with full storage.
		/// </summary>
		/// <param name="full"></param>
		/// <param name="unitDiagonal"></param>
		/// <returns></returns>
		public static double[] FullColMajorToFullLowerRowMajor(double[] full, bool unitDiagonal)
		{
			int n = FullLengthToOrder(full.Length);
			double[] lower = new double[n * n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = j + 1; i < n; ++i)
				{
					lower[i * n + j] = full[j * n + i]; // lower is row major, full is col major
				}
			}
			if (unitDiagonal)
			{
				for (int d = 0; d < n; ++d) lower[d * n + d] = 1.0;
			}
			else
			{
				for (int d = 0; d < n; ++d) lower[d * n + d] = full[d * n + d];
			}
			return lower;
		}

		/// <summary>
		/// Extract the lower part only. Both I/O are column major with full storage.
		/// </summary>
		/// <param name="full"></param>
		/// <param name="unitDiagonal"></param>
		/// <returns></returns>
		public static double[] FullColMajorToFullLowerColMajor(double[] full, bool unitDiagonal)
		{
			int n = FullLengthToOrder(full.Length);
			double[] lower = new double[n * n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = j + 1; i < n; ++i)
				{
					lower[j * n + i] = full[j * n + i];
				}
			}
			if (unitDiagonal)
			{
				for (int d = 0; d < n; ++d) lower[d * n + d] = 1.0;
			}
			else
			{
				for (int d = 0; d < n; ++d) lower[d * n + d] = full[d * n + d];
			}
			return lower;
		}

		/// <summary>
		/// Extract the upper part only. Both I/O are column major with full storage.
		/// </summary>
		/// <param name="full"></param>
		/// <param name="unitDiagonal"></param>
		/// <returns></returns>
		public static double[] FullColMajorToFullUpperColMajor(double[] full, bool unitDiagonal)
		{
			int n = FullLengthToOrder(full.Length);
			double[] upper = new double[n * n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i < j; ++i)
				{
					upper[j * n + i] = full[j * n + i];
				}
			}
			if (unitDiagonal)
			{
				for (int d = 0; d < n; ++d) upper[d * n + d] = 1.0;
			}
			else
			{
				for (int d = 0; d < n; ++d) upper[d * n + d] = full[d * n + d];
			}
			return upper;
		}

		/// <summary>
		/// Extract the lower part only. Both I/O are column major with full storage.
		/// </summary>
		public static double[] FullColMajorToPackedLowerColMajor(int order, double[] full)
		{
			double[] packedLower = new double[(order * (order + 1)) / 2];
			FullColMajorToPackedLowerColMajor(order, full, packedLower, 0);
			return packedLower;
		}

		/// <summary>
		/// Extract the lower part only. Both I/O are column major with full storage.
		/// </summary>
		public static void FullColMajorToPackedLowerColMajor(int order, double[] full, double[] packedLower, int offsetLower)
		{
			int counter = offsetLower; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int j = 0; j < order; ++j)
			{
				for (int i = j; i < order; ++i) //TODO: this loop could be replaced by Array.Copy()
				{
					packedLower[counter] = full[j * order + i];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
		}

		/// <summary>
		/// Extract the upper part only. Both I/O are column major with full storage.
		/// </summary>
		public static double[] FullColMajorToPackedUpperColMajor(int order, double[] full)
		{
			double[] packedUpper = new double[(order * (order + 1)) / 2];
			FullColMajorToPackedUpperColMajor(order, full, packedUpper, 0);
			return packedUpper;
		}

		/// <summary>
		/// Extract the upper part only. Both I/O are column major with full storage.
		/// </summary>
		public static void FullColMajorToPackedUpperColMajor(int order, double[] full, double[] packedUpper, int offsetUpper)
		{
			int counter = offsetUpper; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int j = 0; j < order; ++j)
			{
				for (int i = 0; i <= j; ++i) //TODO: this loop could be replaced by Array.Copy()
				{
					packedUpper[counter] = full[j * order + i];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
		}

		public static double[,] FullRowMajorToArray2D(double[] array1D, int numRows, int numColumns)
		{
			double[,] array2D = new double[numRows, numColumns];
			for (int i = 0; i < numRows; ++i)
			{
				for (int j = 0; j < numColumns; ++j)
				{
					array2D[i, j] = array1D[i * numColumns + j];
				}
			}
			return array2D;
		}

		public static double[,] FullLowerColMajorToArray2D(double[] array1D, bool unitDiagonal)
		{
			int n = FullLengthToOrder(array1D.Length);
			double[,] array2D = new double[n, n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = j + 1; i < n; ++i)
				{
					array2D[i, j] = array1D[j * n + i];
				}
			}
			if (unitDiagonal)
			{
				for (int d = 0; d < n; ++d) array2D[d, d] = 1.0;
			}
			else
			{
				for (int d = 0; d < n; ++d) array2D[d, d] = array1D[d * n + d];
			}
			return array2D;
		}

		public static double[,] FullUpperColMajorToArray2D(double[] array1D, bool unitDiagonal)
		{
			int n = FullLengthToOrder(array1D.Length);
			double[,] array2D = new double[n, n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i < j; ++i)
				{
					array2D[i, j] = array1D[j * n + i];
				}
			}
			if (unitDiagonal)
			{
				for (int d = 0; d < n; ++d) array2D[d, d] = 1.0;
			}
			else
			{
				for (int d = 0; d < n; ++d) array2D[d, d] = array1D[d * n + d];
			}
			return array2D;
		}

		public static CscMatrix GeneralToCsc(IIndexable2D matrix, double zeroEntryTolerance)
		{
			// Unoptimized: 1 pass to find the number of non zero entries, then allocate arrays, then another pass to copy the non zero entries
			int m = matrix.NumRows;
			int n = matrix.NumColumns;
			int nnz = CountNonZeros(matrix, zeroEntryTolerance);

			var values = new double[nnz];
			var rowIndices = new int[nnz];
			var colOffsets = new int[n + 1];
			colOffsets[n] = nnz;

			int k = 0;
			for (int j = 0; j < n; j++)
			{
				colOffsets[j] = k;
				for (int i = 0; i < m; ++i)
				{
					double val = matrix[i, j];
					if (Math.Abs(val) > zeroEntryTolerance)
					{
						values[k] = val;
						rowIndices[k] = i;
						++k;
					}
				}
			}

			return CscMatrix.CreateFromArrays(m, n, values, rowIndices, colOffsets, false);
		}

		public static CscMatrix GeneralToCscSubmatrix(IIndexable2D matrix, int[] rowsToKeep, int[] colsToKeep,
			double zeroEntryTolerance)
		{
			int m = rowsToKeep.Length;
			int n = colsToKeep.Length;
			var dok = DokColMajor.CreateEmpty(m, n);
			for (int j = 0; j < n; j++)
			{
				int J = colsToKeep[j];
				for (int i = 0; i < m; i++)
				{
					int I = rowsToKeep[i];
					double val = matrix[I, J];
					if (Math.Abs(val) > zeroEntryTolerance)
					{
						dok[i, j] = val;
					}
				}
			}

			return dok.BuildCscMatrix(true);
		}

		public static CsrMatrix GeneralToCsr(IIndexable2D matrix, double zeroEntryTolerance)
		{
			// Unoptimized: 1 pass to find the number of non zero entries, then allocate arrays, then another pass to copy the non zero entries
			int m = matrix.NumRows;
			int n = matrix.NumColumns;
			int nnz = CountNonZeros(matrix, zeroEntryTolerance);

			var values = new double[nnz];
			var colIndices = new int[nnz];
			var rowOffsets = new int[m + 1];
			rowOffsets[m] = nnz;

			int k = 0;
			for (int i = 0; i < m; i++)
			{
				rowOffsets[i] = k;
				for (int j = 0; j < n; ++j)
				{
					double val = matrix[i, j];
					if (Math.Abs(val) > zeroEntryTolerance)
					{
						values[k] = val;
						colIndices[k] = j;
						++k;
					}
				}
			}

			return CsrMatrix.CreateFromArrays(m, n, values, colIndices, rowOffsets, false);
		}

		public static CsrMatrix GeneralToCsrSubmatrix(IIndexable2D matrix, int[] rowsToKeep, int[] colsToKeep,
			double zeroEntryTolerance)
		{
			int m = rowsToKeep.Length;
			int n = colsToKeep.Length;
			var dok = DokRowMajor.CreateEmpty(m, n);
			for (int i = 0; i < m; i++)
			{
				int I = rowsToKeep[i];
				for (int j = 0; j < n; j++)
				{
					int J = colsToKeep[j];
					double val = matrix[I, J];
					if (Math.Abs(val) > zeroEntryTolerance)
					{
						dok[i, j] = val;
					}
				}
			}

			return dok.BuildCsrMatrix(true);
		}

		public static double[,] PackedLowerColMajorToArray2D(double[] array1D)
		{
			int n = PackedLengthToOrder(array1D.Length);
			double[,] array2D = new double[n, n];
			int counter = 0; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int j = 0; j < n; ++j)
			{
				for (int i = j; i < n; ++i)
				{
					array2D[i, j] = array1D[counter];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
			return array2D;
		}

		public static double[,] PackedLowerRowMajorToArray2D(double[] array1D)
		{
			int n = PackedLengthToOrder(array1D.Length);
			double[,] array2D = new double[n, n];
			int counter = 0; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int i = 0; i < n; ++i)
			{
				for (int j = 0; j <= i; ++j)
				{
					array2D[i, j] = array1D[counter];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
			return array2D;
		}

		public static double[,] PackedUpperColMajorToArray2D(double[] array1D, int order = 0)
		{
			int n = (order == 0) ? PackedLengthToOrder(array1D.Length) : order;
			double[,] array2D = new double[n, n];
			int counter = 0; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i <= j; ++i)
				{
					array2D[i, j] = array1D[counter];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
			return array2D;
		}

		public static double[,] PackedUpperColMajorToArray2DSymm(double[] packed, int order = 0)
		{
			int n = (order == 0) ? PackedLengthToOrder(packed.Length) : order;
			double[,] array2D = new double[n, n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i < j; ++i)
				{
					double val = packed[i + (j * (j + 1)) / 2]; ;
					array2D[i, j] = val;
					array2D[j, i] = val;
				}
			}
			for (int i = 0; i < n; ++i) // The diagonal entries need to be proceessed only once.
			{
				array2D[i, i] = packed[i + (i * (i + 1)) / 2];
			}
			return array2D;
		}

		public static double[] PackedUpperColMajorToFullColMajor(double[] packed, int order = 0)
		{
			int n = (order == 0) ? PackedLengthToOrder(packed.Length) : order;
			double[] full = new double[n * n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i <= j; ++i)
				{
					double val = packed[i + (j * (j + 1)) / 2]; ;
					full[j * n + i] = val;
				}
			}
			return full;
		}

		/// <summary>
		/// Converts a symmetric matrix from packed column major format to full column major format.
		/// </summary>
		/// <param name="packed">The matrix entries in packed format. Its length must be n*(n+1)/2, where n is the order of the 
		///     matrix.</param>
		/// <param name="order">The order of the matrix. It must be positive and match the length of <see cref="packed"/>. If a 
		///     value is provided, these will not be checked. If no value is provided, the order will be calculated from 
		///     <see cref="packed"/> instead.</param>
		/// <returns></returns>
		public static double[] PackedUpperColMajorToFullSymmColMajor(double[] packed, int order = 0)
		{
			int n = (order == 0) ? PackedLengthToOrder(packed.Length) : order;
			double[] full = new double[n * n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i < j; ++i)
				{
					double val = packed[i + (j * (j + 1)) / 2]; ;
					full[j * n + i] = val;
					full[i * n + j] = val;
				}
			}
			for (int i = 0; i < n; ++i) // The diagonal entries need to be proceessed only once.
			{
				full[i * n + i] = packed[i + (i * (i + 1)) / 2];
			}
			return full;
		}

		public static double[,] PackedUpperRowMajorToArray2D(double[] array1D)
		{
			int n = PackedLengthToOrder(array1D.Length);
			double[,] array2D = new double[n, n];
			int counter = 0; // Simplifies indexing but the outer and inner loops cannot be interchanged
			for (int i = 0; i < n; ++i)
			{
				for (int j = i; j < n; ++j)
				{
					array2D[i, j] = array1D[counter];
					++counter; // Clearer than post-incrementing during indexing.
				}
			}
			return array2D;
		}

		public static double[] PackedUpperRowMajorPackedUpperColMajor(int order, double[] rowMajor)
		{
			int n = order;
			int numStored = rowMajor.Length;
			var colMajor = new double[numStored];
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i <= j; ++i)
				{
					colMajor[i + ((j + 1) * j) / 2] = rowMajor[numStored - ((n - i + 1) * (n - i) / 2) + j - i];
				}
			}
			return colMajor;
		}

		public static double[] PackedLowerRowMajorToFullColMajor(double[] packed, int order = 0)
		{
			int n = (order == 0) ? PackedLengthToOrder(packed.Length) : order;
			double[] full = new double[n * n];
			for (int j = 0; j < n; ++j)
			{
				for (int i = 0; i <= j; ++i)
				{
					double val = packed[j + ((i + 1) * i) / 2]; ;
					full[j * n + i] = val;
				}
			}
			return full;
		}

		public static int FullLengthToOrder(int length)
		{
			// length = n^2 => n = sqrt(length)
			double n = Math.Sqrt(length);
			int order = (int)Math.Round(n);
			if (order * order != length)
			{
				throw new ArgumentException("The length of the 1D array must be an integer L such that L=n*n");
			}
			return order;
		}

		public static int PackedLengthToOrder(int length)
		{
			// length = n*(n+1)/2 => n = ( -1+sqrt(1+8*length) )/2
			double n = (-1.0 + Math.Sqrt(1 + 8 * length)) / 2;
			int order = (int)Math.Round(n);
			if (order * (order + 1) / 2 != length)
			{
				throw new ArgumentException("The length of the 1D array must be an integer L such that L=n*(n+1)/2");
			}
			return order;
		}


		public static double[] RectColMajorToPackedLowerColMajor(int numRows, int numCols, double[] rect)
		{
			throw new NotImplementedException();
		}

		public static double[] RectColMajorToPackedUpperColMajor(int numRows, int numCols, double[] rect)
		{
			throw new NotImplementedException();

		}

		public static double[] RectColMajorToSquareFullLowerColMajor(int numRows, int numCols, double[] rect)
		{
			throw new NotImplementedException();

		}

		public static double[] RectColMajorToSquareFullUpperColMajor(int numRows, int numCols, double[] rect)
		{
			throw new NotImplementedException();

		}

		/// <summary>
		/// Extract the lower trapezoid (subdiagonal) part only. Both I/O are column major with full storage. Appropriate for 
		/// rectangular matrices.
		/// </summary>
		/// <param name="rect"></param>
		/// <returns></returns>
		public static double[] RectColMajorToRectLowerColMajor(int numRows, int numCols, double[] rect)
		{
			if (numRows > numCols) throw new NotImplementedException("For now: numRows <= numCols");
			double[] lower = new double[rect.Length];
			for (int j = 0; j < numRows; ++j) // numRows < numCols, so this will not scan past the square submatrix that contains the diagonal
			{
				for (int i = j; i < numRows; ++i) // this will scan all rows of the relevant columns
				{
					lower[j * numRows + i] = rect[j * numRows + i];
				}
			}
			return lower;
		}

		/// <summary>
		/// Extract the upper trapezoid (superdiagonal) part only. Both I/O are column major with full storage. Appropriate for 
		/// rectangular matrices.
		/// </summary>
		/// <param name="rect"></param>
		/// <returns></returns>
		public static double[] RectColMajorToRectUpperColMajor(int numRows, int numCols, double[] rect)
		{
			if (numCols > numRows) throw new NotImplementedException("For now: numRows >= numCols");
			double[] upper = new double[rect.Length];

			for (int j = 0; j < numCols; ++j) // numCols < numRows, so this will scan all columns
			{
				for (int i = 0; i <= j; ++i) // numCols < numRows, so this will not scan past the square submatrix that contains the diagonal
				{
					upper[j * numRows + i] = rect[j * numRows + i];
				}
			}
			return upper;
		}

		public static double[] RectColMajorToSquarePackedUpperColMajor(int numRows, int numCols, double[] rect)
		{
			if (numCols > numRows) throw new NotImplementedException("For now: numRows >= numCols");
			double[] upper = new double[(numCols * (numCols + 1)) / 2];

			int breakOff = 10; //TODO: this should be a parameter or constant
			if (numCols < breakOff) breakOff = numCols;

			// These columns are too short to use Array.Copy()
			for (int j = 0; j < breakOff; ++j) // numCols < numRows, so this will scan all columns
			{
				for (int i = 0; i <= j; ++i) // numCols < numRows, so this will not scan past the square submatrix that contains the diagonal
				{
					upper[i + ((j + 1) * j) / 2] = rect[j * numRows + i];
				}
			}

			for (int j = breakOff; j < numCols; ++j)
			{
				Array.Copy(rect, j * numRows, upper, ((j + 1) * j) / 2, j + 1);
			}

			return upper;
		}

		private static int CountNonZeros(IIndexable2D matrix, double zeroEntryTolerance)
		{
			int m = matrix.NumRows;
			int n = matrix.NumColumns;
			int nnz = 0;
			for (int i = 0; i < m; i++)
			{
				for (int j = 0; j < n; ++j)
				{
					if (Math.Abs(matrix[i, j]) > zeroEntryTolerance)
					{
						++nnz;
					}
				}
			}

			return nnz;
		}

		private static int[] FindUpperTriangleOffsetsCsr(int numRows, int[] rowOffsets, int[] colIndices)
		{
			var upperOffsets = new int[numRows];
			for (int row = 0; row < numRows; row++)
			{
				for (int k = rowOffsets[row]; k < rowOffsets[row + 1]; k++)
				{
					int col = colIndices[k];
					if (col >= row)
					{
						upperOffsets[row] = k;
						break;
					}
				}
			}
			return upperOffsets;
		}
	}
}
