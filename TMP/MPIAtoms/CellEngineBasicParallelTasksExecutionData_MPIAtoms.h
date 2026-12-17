// =====================================================================================================================
// CellEngineBasicParallelTasksExecutionData.h - three changed structs (used by the Symmetrical MPI exchange).
// Replace the three structs ParticleSenderStructForMPIExchange, MPIExchangeBuffersStruct and MPIExchangeRequestsStruct.
// ParticleSenderStructForMPIExchange stays 56 bytes: the new 4-byte field uses the padding at the end of the struct.
// =====================================================================================================================

struct ParticleSenderStructForMPIExchange
{
    UniqueIdUInt64Type ParticleUniqueId{ 0 };
    UniqueIdUInt32Type ParticleKindId{ 0 };
    int SenderParallelTaskIndex{ 0 };
    int ReceiverParallelTaskIndex{ 0 };
    vector3_16 ReceiverSectorPos{ .X = 0, .Y = 0, .Z = 0 };
    vector3_Real32 NewParticleCenter{ .X = 0, .Y = 0, .Z = 0 };
    vector3_Real32 Vector{ .X = 0, .Y = 0, .Z = 0 };
    //START OF CHANGE
    UniqueIdUInt32Type NumberOfAtoms{ 0 };      // how many atoms of this particle are in the atoms message to the same neighbor (they come right after the atoms of the particles before it)
    //END OF CHANGE
};

struct MPIExchangeBuffersStruct
{
    std::vector<ParticleSenderStructForMPIExchange> ParticlesToSend[NumberOfAllNeighbors];
    std::vector<ParticleSenderStructForMPIExchange> ReceivedParticles[NumberOfAllNeighbors];
    //START OF CHANGE
    std::vector<CellEngineAtom> AtomsToSend[NumberOfAllNeighbors];          // atoms of all particles in ParticlesToSend[NeighborIndex], one particle after another, in the same order
    std::vector<CellEngineAtom> ReceivedAtoms[NumberOfAllNeighbors];        // atoms of all particles in ReceivedParticles[NeighborIndex], in the same order
    //END OF CHANGE
    std::vector<std::uint8_t> InsertedFlagsToSend[NumberOfAllNeighbors];
    std::vector<std::uint8_t> InsertedFlagsReceived[NumberOfAllNeighbors];
    int NumberOfParticlesSent[NumberOfAllNeighbors]{};
};

struct MPIExchangeRequestsStruct
{
    MPI_Request ReceiveParticlesRequests[NumberOfAllNeighbors]{};
    MPI_Request ReceiveInsertedFlagsRequests[NumberOfAllNeighbors]{};
    MPI_Request SendParticlesRequests[NumberOfAllNeighbors]{};
    MPI_Request SendInsertedFlagsRequests[NumberOfAllNeighbors]{};
    //START OF CHANGE
    MPI_Request SendAtomsRequests[NumberOfAllNeighbors]{};
    //END OF CHANGE

    MPIExchangeRequestsStruct()
    {
        SetAllRequestsToNull();
    }

    void SetAllRequestsToNull()
    {
        for (UnsignedInt NeighborIndex = 0; NeighborIndex < NumberOfAllNeighbors; NeighborIndex++)
        {
            ReceiveParticlesRequests[NeighborIndex] = MPI_REQUEST_NULL;
            ReceiveInsertedFlagsRequests[NeighborIndex] = MPI_REQUEST_NULL;
            SendParticlesRequests[NeighborIndex] = MPI_REQUEST_NULL;
            SendInsertedFlagsRequests[NeighborIndex] = MPI_REQUEST_NULL;
            //START OF CHANGE
            SendAtomsRequests[NeighborIndex] = MPI_REQUEST_NULL;
            //END OF CHANGE
        }
    }
};
