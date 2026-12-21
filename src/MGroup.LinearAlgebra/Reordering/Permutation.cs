namespace MGroup.LinearAlgebra.Reordering
{
	using System;
	using System.Collections.Generic;
	using System.Diagnostics;
	using System.Text;

	using CSparse;

	using MGroup.LinearAlgebra.Commons;
	using MGroup.LinearAlgebra.Vectors;

	public class Permutation
	{
		private readonly object syncLock = new();

		private int[]? permutationArray;
		private int[]? inversePermutationArray;

		public Permutation(int order)
		{
			this.Order = order;
		}

		public int Order { get; }

		public int[] InversePermutationArrayLazy
		{
			get
			{
				lock (syncLock)
				{
					if (inversePermutationArray is null)
					{
						Debug.Assert(permutationArray is not null);
						inversePermutationArray = InvertArray(permutationArray);
					}
				}

				return inversePermutationArray;
			}
		}

		public int[] PermutationArrayLazy
		{
			get
			{
				lock (syncLock)
				{
					if (permutationArray is null)
					{
						Debug.Assert(inversePermutationArray is not null);
						permutationArray = InvertArray(inversePermutationArray);
					}
				}

				return permutationArray;
			}
		}

		public static Permutation CreateWithForwardPermutation(int[] permutationArray)
		{
			var permutation = new Permutation(permutationArray.Length);
			permutation.permutationArray = permutationArray;
			return permutation;
		}

		public static Permutation CreateWithInversePermutation(int[] inversePermutationArray)
		{
			var permutation = new Permutation(inversePermutationArray.Length);
			permutation.inversePermutationArray = inversePermutationArray;
			return permutation;
		}

		public Permutation Invert()
		{
			if (permutationArray is null)
			{
				Debug.Assert(inversePermutationArray is not null, "Either the direct or the inverse permutation array must be available at this point.");
				permutationArray = InvertArray(inversePermutationArray);
			}
			else
			{
				inversePermutationArray = InvertArray(permutationArray);
			}

			var inverse = new Permutation(Order);
			inverse.permutationArray = inversePermutationArray;
			inverse.inversePermutationArray = permutationArray;
			return inverse;
		}

		public int[] PermuteIntArray(int[] original)
		{
			var result = new int[Order];
			PermuteIntArrayIntoResult(original, result);
			return result;
		}

		public void PermuteIntArrayIntoResult(int[] original, int[] result)
		{
			int numEntries = this.Order;
			Preconditions.CheckVectorDimensions(original.Length, numEntries);
			Preconditions.CheckVectorDimensions(result.Length, numEntries);
			if (permutationArray is null)
			{
				Debug.Assert(inversePermutationArray is not null, "Either the direct or the inverse permutation array must be available at this point.");
				for (int i = 0; i < numEntries; ++i)
				{
					result[i] = original[inversePermutationArray[i]]; // i is new index
				}
			}
			else
			{
				for (int i = 0; i < numEntries; ++i)
				{
					result[permutationArray[i]] = original[i]; // i is old index
				}
			}
		}

		public Vector PermuteVector(Vector original)
		{
			Preconditions.CheckVectorDimensions(original.Length, this.Order);
			var result = Vector.CreateZero(original.Length);
			int[] inversePermutation = this.InversePermutationArrayLazy;
			Permutations.PermuteVector(original.RawData, inversePermutation, result.RawData);
			return result;
		}

		public void PermuteVectorIntoResult(Vector original, Vector result)
		{
			Preconditions.CheckVectorDimensions(original, result);
			Preconditions.CheckVectorDimensions(original.Length, this.Order);
			int[] inversePermutation = this.InversePermutationArrayLazy;
			Permutations.PermuteVector(original.RawData, inversePermutation, result.RawData);
		}

		private static int[] InvertArray(int[] permutation)
		{
			int length = permutation.Length;
			var result = new int[length];
			for (int i = 0; i < length; i++)
			{
				result[permutation[i]] = i;
			}

			return result;
		}
	}
}
