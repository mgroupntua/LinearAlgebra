namespace MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient.Logging
{
	using System;
	using System.Collections.Generic;
	using System.Text;

	using MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient;
	using MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient.Logging;

	/// <summary>
	/// Logs the value of ||r_t|| = ||r_{t-1} - a_{t-1} * A * p_{t-1}||, where: 
	/// r = residual vector, A = system matrix, a is the scalar coefficient from line search, p is the direction vector.
	/// Conjugate gradient uses this estimator to conserve matrix-vector multiplications. In exact arithmetic it gives the same result as r_t = b - A * x_t
	/// </summary>
	public class ResidualNormLogger : IPcgLogger
	{
		private readonly List<double> residualNorms = [];

		public IReadOnlyList<double> ResidualNorms => residualNorms;

		public void Clear()
		{
			residualNorms.Clear();
		}

		public void Log(PcgAlgorithmBase pcg)
		{
			if (pcg.ConvergenceStrategy is PureResidualConvergence residualConvergence)
			{
				residualNorms.Add(residualConvergence.ResidualNorm);
			}
			else
			{
				residualNorms.Add(pcg.Residual.Norm2());
			}
		}

		public string Report()
		{
			var output = new StringBuilder();
			output.AppendLine("Values of norm(r), where r = residual");
			for (int t = 0; t < residualNorms.Count; t++)
			{
				output.AppendLine($"Iteration {t}: {residualNorms[t]}");
			}

			return output.ToString();
		}
	}
}
