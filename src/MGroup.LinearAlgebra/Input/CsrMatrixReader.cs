namespace MGroup.LinearAlgebra.Input
{
	using System;
	using System.Collections.Generic;
	using System.Globalization;
	using System.IO;
	using System.Linq;
	using System.Text;

	using MGroup.LinearAlgebra.Matrices;

	public static class CsrMatrixReader
	{
		public static CsrMatrix ReadFromFile(string path)
		{
			using var reader = new StreamReader(path);

			// Read dimensions and number of nonzeros.
			string header = reader.ReadLine()
				?? throw new InvalidDataException("Missing matrix header.");

			int numRows, numColumns, nnz;

			try
			{
				string[] dimensions = header.Split(',');

				if (dimensions.Length != 3)
				{
					throw new FormatException();
				}

				numRows = ParseHeaderValue(dimensions[0], "m");
				numColumns = ParseHeaderValue(dimensions[1], "n");
				nnz = ParseHeaderValue(dimensions[2], "nnz");
			}
			catch (Exception ex) when (ex is FormatException || ex is OverflowException)
			{
				throw new InvalidDataException($"Invalid matrix header: '{header}'. Expected m=..., n=..., nnz=...", ex);
			}

			if (numRows < 0 || numColumns < 0 || nnz < 0)
			{
				throw new InvalidDataException("Matrix dimensions and nnz must be non-negative.");
			}

			// Read and validate the values array.
			ExpectLabel(reader, "values:");
			double[] values = ReadDoubleArray(reader, nnz, "values");

			// Read and validate the column indices array.
			ExpectLabel(reader, "column indices:");
			int[] colIndices = ReadIntArray(reader, nnz, "column indices");

			// Read and validate the row offsets array.
			ExpectLabel(reader, "row offsets:");
			int[] rowOffsets = ReadIntArray(reader, numRows + 1, "row offsets");

			// Validate CSR structure.
			if (rowOffsets[0] != 0)
			{
				throw new InvalidDataException("The first row offset must be zero.");
			}

			if (rowOffsets[numRows] != nnz)
			{
				throw new InvalidDataException($"The last row offset must equal nnz ({nnz}).");
			}


			for (int i = 0; i < numRows; i++)
			{
				if (rowOffsets[i] > rowOffsets[i + 1])
				{
					throw new InvalidDataException($"Row offsets are not non-decreasing at row {i}.");
				}
			}

			for (int i = 0; i < colIndices.Length; i++)
			{
				if (colIndices[i] < 0 || colIndices[i] >= numColumns)
				{
					throw new InvalidDataException($"Column index {colIndices[i]} at position {i} is out of range.");
				}
			}

			return CsrMatrix.CreateFromArrays(numRows, numColumns, values, colIndices, rowOffsets, checkInput: true);
		}

		private static int ParseHeaderValue(string text, string expectedName)
		{
			text = text.Trim();

			string prefix = expectedName + "=";

			if (!text.StartsWith(prefix, StringComparison.Ordinal))
			{
				throw new FormatException($"Expected '{prefix}' in header.");

			}

			return int.Parse(
				text.Substring(prefix.Length).Trim(),
				NumberStyles.Integer,
				CultureInfo.InvariantCulture);
		}

		private static void ExpectLabel(StreamReader reader, string expectedLabel)
		{
			string line = reader.ReadLine();

			if (line == null || line.Trim() != expectedLabel)
			{
				throw new InvalidDataException($"Expected '{expectedLabel}', but found '{line ?? "<end of file>"}'.");
			}
		}

		private static double[] ReadDoubleArray(StreamReader reader, int expectedLength, string arrayName)
		{
			string line = reader.ReadLine()
				?? throw new InvalidDataException($"Missing {arrayName} array.");

			string[] tokens = line.Split(',');

			if (tokens.Length != expectedLength)
			{
				throw new InvalidDataException($"{arrayName} array has {tokens.Length} elements; expected {expectedLength}.");
			}

			double[] result = new double[expectedLength];

			for (int i = 0; i < expectedLength; i++)
			{
				if (!double.TryParse(
						tokens[i].Trim(),
						NumberStyles.Float,
						CultureInfo.InvariantCulture,
						out result[i]))
				{
					throw new InvalidDataException($"Invalid floating-point value at position {i} in {arrayName}: '{tokens[i]}'.");
				}
			}

			return result;
		}

		private static int[] ReadIntArray(StreamReader reader, int expectedLength, string arrayName)
		{
			string line = reader.ReadLine()
				?? throw new InvalidDataException($"Missing {arrayName} array.");

			string[] tokens = line.Split(',');

			if (tokens.Length != expectedLength)
			{
				throw new InvalidDataException($"{arrayName} array has {tokens.Length} elements; expected {expectedLength}.");
			}

			int[] result = new int[expectedLength];

			for (int i = 0; i < expectedLength; i++)
			{
				if (!int.TryParse(
						tokens[i].Trim(),
						NumberStyles.Integer,
						CultureInfo.InvariantCulture,
						out result[i]))
				{
					throw new InvalidDataException($"Invalid integer at position {i} in {arrayName}: '{tokens[i]}'.");
				}
			}

			return result;
		}
	}
}
