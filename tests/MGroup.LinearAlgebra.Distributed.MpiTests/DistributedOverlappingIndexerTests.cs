namespace MGroup.LinearAlgebra.Distributed.MpiTests
{
	using System;
	using System.Collections.Generic;
	using System.Text;

	using MGroup.Environments.Mpi;

	public static class DistributedOverlappingIndexerTests
	{
		public static void RunMpiTests()
		{
			// Launch 3 processes
			using (var mpiEnvironment = new MpiEnvironment(new MasterSlavesGlobalOperationStrategy()))
			{
				MpiDebugUtilities.AssistDebuggerAttachment();

				Tests.Overlapping.DistributedOverlappingIndexerTests.TestCountCommonEntries(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingIndexerTests.TestCreateAllToAllBuffers(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingIndexerTests.TestLocalCommonEntries(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingIndexerTests.TestLocalNeighbors(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingIndexerTests.TestNumLocalEntries(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingIndexerTests.TestLocalMultiplicities(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingIndexerTests.TestGlobalToLocalIndices(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingIndexerTests.TestLocalToGlobalIndex(mpiEnvironment);
				Tests.Overlapping.DistributedOverlappingIndexerTests.TestReuseAsBasisForNewIndexer(mpiEnvironment);

				MpiDebugUtilities.DoSerially(MPI.Communicator.world,
					() => Console.WriteLine($"Process {MPI.Communicator.world.Rank}: All tests passed"));
			}
		}
	}
}
