namespace MGroup.LinearAlgebra.Distributed.MpiTests
{
	using System;
	using System.Collections.Generic;
	using System.Text;

	using MGroup.Environments.Mpi;

	public static class DistributedOverlappingVectorTests
	{
		public static void RunMpiTests()
		{
			// Launch 3 processes
			using (var mpiEnvironment = new MpiEnvironment(new MasterSlavesGlobalOperationStrategy()))
			{
				MpiDebugUtilities.AssistDebuggerAttachment();

				Tests.Overlapping.DistributedOverlappingVectorTests.TestAxpyVectors(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingVectorTests.TestDotProduct(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingVectorTests.TestEqualVectors(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingVectorTests.TestLinearCombinationVectors(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingVectorTests.TestScaleVector(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingVectorTests.TestSumOverlappingEntries(mpiEnvironment);

				MpiDebugUtilities.DoSerially(MPI.Communicator.world,
					() => Console.WriteLine($"Process {MPI.Communicator.world.Rank}: All tests passed"));
			}
		}
	}
}
