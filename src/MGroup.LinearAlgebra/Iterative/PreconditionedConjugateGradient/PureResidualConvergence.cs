namespace MGroup.LinearAlgebra.Iterative.PreconditionedConjugateGradient
{
	public class PureResidualConvergence : IPcgResidualConvergence
	{
		public double Denominator { get; private set; } = double.NaN;

		public double ResidualNorm { get; private set; } = double.NaN;

		public IPcgResidualConvergence CopyWithInitialSettings() => new PureResidualConvergence();

		public double EstimateResidualNormRatio(PcgAlgorithmBase pcg)
		{
			ResidualNorm = pcg.Residual.Norm2();
			return ResidualNorm / Denominator;
		}

		public void Initialize(PcgAlgorithmBase pcg)
		{
			Denominator = pcg.Rhs.Norm2();
			ResidualNorm = Denominator;
		}
	}
}
