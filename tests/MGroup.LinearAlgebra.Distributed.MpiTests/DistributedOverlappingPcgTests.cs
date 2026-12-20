namespace MGroup.LinearAlgebra.Distributed.MpiTests
{
	using System;
	using System.Collections.Generic;
	using System.Text;

	using MGroup.Environments.Mpi;

	public static class DistributedOverlappingPcgTests
	{
		public static void RunMpiTests()
		{
			// Launch 3 processes
			using (var mpiEnvironment = new MpiEnvironment(new MasterSlavesGlobalOperationStrategy()))
			{
				MpiDebugUtilities.AssistDebuggerAttachment();

				Tests.Overlapping.DistributedOverlappingPcgTests.TestBlockPcg(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingPcgTests.TestPcg(mpiEnvironment);

				MpiDebugUtilities.DoSerially(MPI.Communicator.world,
					() => Console.WriteLine($"Process {MPI.Communicator.world.Rank}: All tests passed"));
			}
		}
	}
}
