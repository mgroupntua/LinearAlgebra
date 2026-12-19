namespace MGroup.LinearAlgebra.Input
{
	using System;
	using System.Globalization;
	using System.IO;

	public class IntArray1DReader
	{
		private readonly char[] separators;
		private readonly bool firstLineIsLength;

		/// <summary>
		/// Initializes a new instance of the <see cref="IntArray1DReader"/> class.
		/// </summary>
		/// <param name="firstLineIsLength">
		/// If true, the first line contains the number of array elements.
		/// </param>
		/// <param name="separators">
		/// Characters used to separate integers. If none are provided, whitespace is used.
		/// </param>
		public IntArray1DReader(bool firstLineIsLength, params char[] separators)
		{
			this.firstLineIsLength = firstLineIsLength;
			this.separators = separators;
		}

		/// <summary>
		/// Reads the file at <paramref name="path"/> and returns an integer array.
		/// </summary>
		public int[] ReadFile(string path)
		{
			if (firstLineIsLength)
			{
				return ReadKnownSize(path);
			}
			else
			{
				return ReadUnknownSize(path);
			}
		}

		private int[] ReadKnownSize(string path)
		{
			using (var reader = new StreamReader(path))
			{
				string firstLine = ReadNextNonEmptyLine(reader);

				if (firstLine == null)
				{
					throw new IOException("Empty file.");
				}

				string[] subStrings = SplitValues(firstLine);

				if (subStrings.Length != 1)
				{
					throw new IOException($"There must be 1 array length in the first line, but there were {subStrings.Length}.");
				}

				int length = ParseInteger(subStrings[0]);

				if (length < 0)
				{
					throw new IOException($"Array length cannot be negative: {length}.");
				}

				return ReadArrayWithLength(reader, length);
			}
		}

		private int[] ReadUnknownSize(string path)
		{
			int length = 0;

			using (var reader = new StreamReader(path))
			{
				string line;

				while ((line = reader.ReadLine()) != null)
				{
					if (string.IsNullOrWhiteSpace(line))
					{
						continue;
					}

					length += SplitValues(line).Length;
				}
			}

			if (length == 0)
			{
				throw new IOException("Empty file.");
			}

			using (var reader = new StreamReader(path))
			{
				return ReadArrayWithLength(reader, length);
			}
		}

		private int[] ReadArrayWithLength(StreamReader reader, int length)
		{
			var array = new int[length];
			int index = 0;
			string line;

			while ((line = reader.ReadLine()) != null)
			{
				if (string.IsNullOrWhiteSpace(line))
				{
					continue;
				}

				string[] valueStrings = SplitValues(line);

				foreach (string valueString in valueStrings)
				{
					if (index >= length)
					{
						throw new IOException($"The file contains more than the expected {length} values.");
					}

					array[index] = ParseInteger(valueString);
					++index;
				}
			}

			if (index != length)
			{
				throw new IOException($"Expected {length} values, but the file contained {index}.");
			}

			return array;
		}

		private string[] SplitValues(string line)
		{
			if (separators == null || separators.Length == 0)
			{
				return line.Split((char[])null, StringSplitOptions.RemoveEmptyEntries);
			}

			return line.Split(separators, StringSplitOptions.RemoveEmptyEntries);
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

		private static int ParseInteger(string text)
		{
			if (!int.TryParse(text, NumberStyles.Integer, CultureInfo.InvariantCulture, out int result))
			{
				throw new IOException($"Invalid integer value: '{text}'.");
			}

			return result;
		}
	}
}
