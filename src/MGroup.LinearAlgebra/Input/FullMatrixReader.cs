namespace MGroup.LinearAlgebra.Input
{
	using System;
	using System.Collections.Generic;
	using System.Globalization;
	using System.IO;
	using System.Text;

	using MGroup.LinearAlgebra.Matrices;

	public class FullMatrixReader
	{
		private readonly char[] colSeparators;
		private readonly bool firstLineIsDimensions;

		/// <summary>
		/// Initializes a new instance of the <see cref="FullMatrixReader"/> class, with the provided settings.
		/// </summary>
		/// <param name="firstLineIsDimensions">
		/// If true, the first line contains the number of rows followed by the number of columns.
		/// </param>
		/// <param name="colSeparators">
		/// Characters used to separate columns. If none are provided, whitespace is used.
		/// </param>
		public FullMatrixReader(bool firstLineIsDimensions, params char[] colSeparators)
		{
			this.firstLineIsDimensions = firstLineIsDimensions;
			this.colSeparators = colSeparators;
		}

		/// <summary>
		/// Reads the file at <paramref name="path"/> and returns a matrix.
		/// </summary>
		public Matrix ReadFile(string path)
		{
			if (firstLineIsDimensions)
			{
				return ReadKnownSize(path);
			}
			else
			{
				return ReadUnknownSize(path);
			}
		}

		private Matrix ReadKnownSize(string path)
		{
			using (var reader = new StreamReader(path))
			{
				string firstLine = reader.ReadLine();

				if (firstLine == null)
				{
					throw new IOException("Empty file.");
				}

				string[] subStrings = firstLine.Split(new char[] { ' ', '\t', ',' }, StringSplitOptions.RemoveEmptyEntries);

				if (subStrings.Length != 2)
				{
					throw new IOException($"There must be 2 dimensions in the first line, but there were {subStrings.Length}.");
				}

				int numRows = ParseDimension(subStrings[0]);
				int numCols = ParseDimension(subStrings[1]);

				return ReadArrayWithDimensions(reader, numRows, numCols);
			}
		}

		private Matrix ReadUnknownSize(string path)
		{
			int numRows = 0;
			int numCols = -1;

			using (var reader = new StreamReader(path))
			{
				string line;

				while ((line = reader.ReadLine()) != null)
				{
					if (string.IsNullOrWhiteSpace(line))
					{
						continue;
					}

					string[] columns = SplitColumns(line);

					if (numCols == -1)
					{
						numCols = columns.Length;
					}
					else if (columns.Length != numCols)
					{
						throw new IOException($"There must be {numCols} columns, but {columns.Length} were found in row {numRows}.");
					}

					++numRows;
				}
			}

			if (numRows == 0)
			{
				throw new IOException("Empty file.");
			}

			using (var reader = new StreamReader(path))
			{
				return ReadArrayWithDimensions(reader, numRows, numCols);
			}
		}

		private Matrix ReadArrayWithDimensions(StreamReader reader, int numRows, int numCols)
		{
			var matrix = Matrix.CreateZero(numRows, numCols);

			for (int i = 0; i < numRows; ++i)
			{
				string line = ReadNextNonEmptyLine(reader);

				if (line == null)
				{
					throw new IOException($"Expected {numRows} rows, but the file ended after {i} rows.");
				}

				string[] colStrings = SplitColumns(line);

				if (colStrings.Length != numCols)
				{
					throw new IOException($"There must be {numCols} columns in row {i}, but {colStrings.Length} were found.");
				}

				for (int j = 0; j < numCols; ++j)
				{
					matrix[i, j] = ParseDouble(colStrings[j], i, j);
				}
			}

			if (ReadNextNonEmptyLine(reader) != null)
			{
				throw new IOException($"The file contains more than the expected {numRows} rows.");
			}

			return matrix;
		}

		private string[] SplitColumns(string line)
		{
			if (colSeparators == null || colSeparators.Length == 0)
			{
				return line.Split((char[])null, StringSplitOptions.RemoveEmptyEntries);
			}

			return line.Split(colSeparators, StringSplitOptions.RemoveEmptyEntries);
		}

		private static string ReadNextNonEmptyLine(StreamReader reader)
		{
			string line;

			while ((line = reader.ReadLine()) != null)
			{
				if (!string.IsNullOrWhiteSpace(line))
				{
					return line;
				}
			}

			return null;
		}

		private static int ParseDimension(string text)
		{
			if (!int.TryParse(text, NumberStyles.Integer, CultureInfo.InvariantCulture, out int result))
			{
				throw new IOException($"Invalid matrix dimension: '{text}'.");
			}

			if (result < 0)
			{
				throw new IOException($"Matrix dimensions cannot be negative: {result}.");
			}

			return result;
		}

		private static double ParseDouble(string text, int row, int column)
		{
			if (!double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double result))
			{
				throw new IOException($"Invalid floating-point value at row {row}, column {column}: '{text}'.");
			}

			return result;
		}
	}
}
