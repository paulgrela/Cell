// =====================================================================================================================
// CellEngineSimulationParallelTasksExecutionManager.cpp - transport of the atoms of particles between MPI processes
//
// Only the changed (and the two new) functions are here, each one complete, in the order they have in the file.
// Every change is between //START OF CHANGE and //END OF CHANGE.
// Functions not listed here stay as they are (ExchangeParticlesBetweenMPIProcessesNotSymmetrical, ExchangeParticlesBetweenMPIProcessesSymmetrical,
// ...StartReceivingParticlesFromAllNeighbors, ...Phase2RemoveOwnParticlesInsertedByNeighbors, RemoveParticlesInsertedByNeighborMPIProcess, ...).
//
// Also add at the top of the file, next to the other includes:
//     #include <limits>
// =====================================================================================================================


// ----- NEW: put these two functions right BEFORE ExchangeParticlesBetweenMPIProcessesGroup1 -----

//START OF CHANGE - two new helper functions, used by both MPI exchanges (NotSymmetrical and Symmetrical)

// One atom = one MPI element made of the bytes of CellEngineAtom. All MPI processes run the same program on the same kind of machine,
// so CellEngineAtom has the same layout everywhere and its bytes can be sent as they are.
static MPI_Datatype GetMPIDatatypeForCellEngineAtom()
{
    static const MPI_Datatype AtomMPIDatatype = []()
    {
        static_assert(std::is_trivially_copyable_v<CellEngineAtom>, "CellEngineAtom is sent between MPI processes as raw bytes, so it must stay a plain struct (no std::string, no pointers)");

        MPI_Datatype Datatype;
        MPI_Type_contiguous(static_cast<int>(sizeof(CellEngineAtom)), MPI_BYTE, &Datatype);
        MPI_Type_commit(&Datatype);

        return Datatype;
    }();

    return AtomMPIDatatype;
}

// Size of the buffer for one message of ExchangeParticlesBetweenMPIProcessesGroup1 - the same MPI_Pack calls, counted with MPI_Pack_size.
// The message holds atoms now, so it is usually much bigger than MaxMPIMessageSize.
static int GetPackedSizeOfParticlesWithAtomsToSend(const vector<ParticleSenderStructForParallelMultiTaskingExecution>& ParticlesToSend)
{
    const auto PackSize = [](const int Count, const MPI_Datatype Datatype)
    {
        int Size = 0;
        MPI_Pack_size(Count, Datatype, MPI_COMM_WORLD, &Size);
        return static_cast<UnsignedInt>(Size);
    };

    const UnsignedInt PackSizeOfFieldsOfOneParticle = PackSize(1, MPI_UINT64_T) + PackSize(1, MPI_UNSIGNED) + 2 * PackSize(1, MPI_INT) + 3 * PackSize(1, MPI_UNSIGNED_SHORT) + 6 * PackSize(1, MPI_FLOAT) + PackSize(1, MPI_UINT64_T);

    UnsignedInt PackedSize = PackSize(1, MPI_UNSIGNED);
    for (const auto& ParticleToSend : ParticlesToSend)
        PackedSize += PackSizeOfFieldsOfOneParticle + PackSize(static_cast<int>(ParticleToSend.ParticleObject.ListOfAtoms.size()), GetMPIDatatypeForCellEngineAtom());

    return static_cast<int>(std::min<UnsignedInt>(PackedSize, std::numeric_limits<int>::max()));      // one MPI message can hold at most 2 GB
}
//END OF CHANGE


// ----- CHANGED (NotSymmetrical version): ExchangeParticlesBetweenMPIProcessesGroup1 -----

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesGroup1()
{
    CellEngineUseful::SwitchOnLogs();

    try
    {
        MainMapType<UniqueIdUInt64Type, SectorPosType> AllParticlesSentToAnotherProcess;

        //START OF CHANGE
        const MPI_Datatype AtomMPIDatatype = GetMPIDatatypeForCellEngineAtom();
        //END OF CHANGE

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
            if (NeighborParallelTasksIndexes[NeighborProcessIndex] != -1)
            {
                if (VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].empty() == true)
                {
                    VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].emplace_back(ParticleSenderStructForParallelMultiTaskingExecution{ 0, 0, static_cast<int>(MPIProcessDataObject.CurrentMPIProcessIndex), static_cast<int>(NeighborParallelTasksIndexes[NeighborProcessIndex]), 0, 0, 0, 0, 0, 0 });

                    DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("MPI Process Index to EMPTY send = " << NeighborParallelTasksIndexes[NeighborProcessIndex] << " " << VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex][0].ReceiverParallelTaskIndex << " " << NeighborProcessIndex << " " << MPIProcessDataObject.CurrentMPIProcessIndex));)
                }
                else
                {
                    DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("MPI Process Index to send = " << NeighborParallelTasksIndexes[NeighborProcessIndex] << " " << VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex][0].ReceiverParallelTaskIndex << " " << NeighborProcessIndex << " " << MPIProcessDataObject.CurrentMPIProcessIndex));)
                }

                DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("MPI Process Length Message SEND = " << VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].size() << " " << VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].size() * sizeof(ParticleSenderStructForParallelMultiTaskingExecution) << " " << NeighborParallelTasksIndexes[NeighborProcessIndex] << " " << VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex][0].ReceiverParallelTaskIndex << " " << NeighborProcessIndex << " " << MPIProcessDataObject.CurrentMPIProcessIndex));)

                //START OF CHANGE - the buffer is a vector with the exact size (it holds atoms now), so every MPI_Pack below gets BufferToSend.data() and BufferSize instead of BufferToSend and MaxMPIMessageSize
                const int BufferSize = GetPackedSizeOfParticlesWithAtomsToSend(VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex]);
                vector<char> BufferToSend(BufferSize);
                int PositionInBuffer = 0;
                unsigned int NumberOfPackedStructures = VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].size();

                DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("MPI PACKED SIZE = " << NumberOfPackedStructures << " " << MPIProcessDataObject.CurrentMPIProcessIndex));)

                MPI_Pack(&NumberOfPackedStructures, 1, MPI_UNSIGNED, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);

                for (const auto& ParticleToSendElement : VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex])
                {
                    MPI_Pack(&ParticleToSendElement.ParticleUniqueId, 1, MPI_UINT64_T, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.ParticleKindId, 1, MPI_UNSIGNED, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.SenderParallelTaskIndex, 1, MPI_INT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.ReceiverParallelTaskIndex, 1, MPI_INT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.ReceiverSectorPos.X, 1, MPI_UNSIGNED_SHORT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.ReceiverSectorPos.Y, 1, MPI_UNSIGNED_SHORT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.ReceiverSectorPos.Z, 1, MPI_UNSIGNED_SHORT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.NewParticleCenter.X, 1, MPI_FLOAT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.NewParticleCenter.Y, 1, MPI_FLOAT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.NewParticleCenter.Z, 1, MPI_FLOAT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.Vector.X, 1, MPI_FLOAT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.Vector.Y, 1, MPI_FLOAT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    MPI_Pack(&ParticleToSendElement.Vector.Z, 1, MPI_FLOAT, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);

                    // atoms of the particle - the copy made when the particle was queued, so they are at the position before the move, like NewParticleCenter
                    const auto& AtomsOfParticle = ParticleToSendElement.ParticleObject.ListOfAtoms;
                    const UnsignedInt NumberOfAtomsOfParticle = AtomsOfParticle.size();
                    MPI_Pack(&NumberOfAtomsOfParticle, 1, MPI_UINT64_T, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    if (NumberOfAtomsOfParticle > 0)
                        MPI_Pack(AtomsOfParticle.data(), static_cast<int>(NumberOfAtomsOfParticle), AtomMPIDatatype, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);

                    AllParticlesSentToAnotherProcess.insert(make_pair(ParticleToSendElement.ParticleUniqueId, SectorPosType(ParticleToSendElement.SenderSectorPos.X, ParticleToSendElement.SenderSectorPos.Y, ParticleToSendElement.SenderSectorPos.Z)));
                }

                MPI_Send(BufferToSend.data(), PositionInBuffer, MPI_PACKED, static_cast<int>(NeighborParallelTasksIndexes[NeighborProcessIndex]), 0, MPI_COMM_WORLD);
                //END OF CHANGE

                VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].clear();
            }

        int NumberOfReceivedMessages = 0;
        while (NumberOfReceivedMessages < NumberOfActiveNeighbors)
        {
            MPI_Status MPIMessageStatus;

            MPI_Probe(MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &MPIMessageStatus);

            int NumberOfBytesReceived;
            MPI_Get_count(&MPIMessageStatus, MPI_UNSIGNED, &NumberOfBytesReceived);

            vector<UniqueIdUInt64Type> ReceivedConfirmationOfParticlesToRemove;

            char ReceivedParticlesToInsert1[MaxMPIMessageSize];
            MPI_Recv(&ReceivedParticlesToInsert1, MaxMPIMessageSize, MPI_PACKED, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &MPIMessageStatus);

            int PositionInBuffer = 0;
            unsigned int NumberOfUnpackedParticleStructures;
            MPI_Unpack(ReceivedParticlesToInsert1, MaxMPIMessageSize, &PositionInBuffer, &NumberOfUnpackedParticleStructures, 1, MPI_UNSIGNED, MPI_COMM_WORLD);

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("MPI UNPACKED SIZE TO REMOVE = " << NumberOfUnpackedParticleStructures << " " << MPIProcessDataObject.CurrentMPIProcessIndex));)

            for (UnsignedInt UnpackedParticleStructureIndex = 0; UnpackedParticleStructureIndex < NumberOfUnpackedParticleStructures; UnpackedParticleStructureIndex++)
            {
                UniqueIdUInt64Type MPIParticleSenderStructElementLocalObject;
                MPI_Unpack(ReceivedParticlesToInsert1, MaxMPIMessageSize, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject, 1, MPI_UINT64_T, MPI_COMM_WORLD);
                ReceivedConfirmationOfParticlesToRemove.emplace_back(MPIParticleSenderStructElementLocalObject);
            }

            if (ReceivedConfirmationOfParticlesToRemove[0] != 0)
                for (const auto& ParticleToRemoveConfirmedIndex : ReceivedConfirmationOfParticlesToRemove)
                {
                    SetCurrentSectorPos(AllParticlesSentToAnotherProcess.find(ParticleToRemoveConfirmedIndex)->second);

                    RemoveParticle(ParticleToRemoveConfirmedIndex, true, false);

                    NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask++;
                }

            NumberOfReceivedMessages++;
        }
    }
    CATCH("exchange particles between mpi processes")

    CellEngineUseful::SwitchOffLogs();
}


// ----- CHANGED (NotSymmetrical version): ExchangeParticlesBetweenMPIProcessesGroup2 -----

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesGroup2()
{
    CellEngineUseful::SwitchOnLogs();

    try
    {
        int NumberOfReceivedMessages = 0;

        vector<ParticleSenderStructForParallelMultiTaskingExecution> ReceivedParticlesToInsertFromAllNeigbhours[NumberOfAllNeighbors];

        //START OF CHANGE
        const MPI_Datatype AtomMPIDatatype = GetMPIDatatypeForCellEngineAtom();
        vector<char> ReceivedParticlesToInsert1;
        //END OF CHANGE

        while (NumberOfReceivedMessages < NumberOfActiveNeighbors)
        {
            MPI_Status MPIMessageStatus;

            MPI_Probe(MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &MPIMessageStatus);

            //START OF CHANGE - the message holds atoms now, so it can be much bigger than MaxMPIMessageSize: the buffer gets the exact size of the probed message,
            // the probed message is received (its source and tag), and every MPI_Unpack below gets ReceivedParticlesToInsert1.data() and NumberOfBytesReceived
            int NumberOfBytesReceived = 0;
            MPI_Get_count(&MPIMessageStatus, MPI_PACKED, &NumberOfBytesReceived);

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("MPI Process Length Message RECEIVE = " << NumberOfBytesReceived << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << NumberOfBytesReceived / sizeof(ParticleSenderStructForParallelMultiTaskingExecution)));)

            ReceivedParticlesToInsert1.resize(NumberOfBytesReceived);

            MPI_Recv(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, MPI_PACKED, MPIMessageStatus.MPI_SOURCE, MPIMessageStatus.MPI_TAG, MPI_COMM_WORLD, &MPIMessageStatus);

            int PositionInBuffer = 0;
            unsigned int NumberOfUnpackedParticleStructures;
            MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &NumberOfUnpackedParticleStructures, 1, MPI_UNSIGNED, MPI_COMM_WORLD);

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("MPI UNPACKED SIZE = " << NumberOfUnpackedParticleStructures << " " << MPIProcessDataObject.CurrentMPIProcessIndex));)

            for (UnsignedInt UnpackedParticleStructureIndex = 0; UnpackedParticleStructureIndex < NumberOfUnpackedParticleStructures; UnpackedParticleStructureIndex++)
            {
                ParticleSenderStructForParallelMultiTaskingExecution MPIParticleSenderStructElementLocalObject;
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.ParticleUniqueId, 1, MPI_UINT64_T, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.ParticleKindId, 1, MPI_UNSIGNED, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.SenderParallelTaskIndex, 1, MPI_INT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.ReceiverParallelTaskIndex, 1, MPI_INT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.ReceiverSectorPos.X, 1, MPI_UNSIGNED_SHORT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.ReceiverSectorPos.Y, 1, MPI_UNSIGNED_SHORT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.ReceiverSectorPos.Z, 1, MPI_UNSIGNED_SHORT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.NewParticleCenter.X, 1, MPI_FLOAT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.NewParticleCenter.Y, 1, MPI_FLOAT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.NewParticleCenter.Z, 1, MPI_FLOAT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.Vector.X, 1, MPI_FLOAT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.Vector.Y, 1, MPI_FLOAT, MPI_COMM_WORLD);
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &MPIParticleSenderStructElementLocalObject.Vector.Z, 1, MPI_FLOAT, MPI_COMM_WORLD);

                // atoms of the particle (at the position before the move) - they go into ParticleObject.ListOfAtoms, where CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMPIMultiProcessDiffusion takes them from
                UnsignedInt NumberOfAtomsOfParticle = 0;
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &NumberOfAtomsOfParticle, 1, MPI_UINT64_T, MPI_COMM_WORLD);
                auto& AtomsOfParticle = MPIParticleSenderStructElementLocalObject.ParticleObject.ListOfAtoms;
                AtomsOfParticle.resize(NumberOfAtomsOfParticle);
                if (NumberOfAtomsOfParticle > 0)
                    MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, AtomsOfParticle.data(), static_cast<int>(NumberOfAtomsOfParticle), AtomMPIDatatype, MPI_COMM_WORLD);
                //END OF CHANGE

                bool Found = false;
                UnsignedInt NeighborProcessIndex = 0;
                for (NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
                    if (NeighborParallelTasksIndexes[NeighborProcessIndex] == MPIParticleSenderStructElementLocalObject.SenderParallelTaskIndex)
                    {
                        //START OF CHANGE - moved, not copied (the atoms are not copied again)
                        ReceivedParticlesToInsertFromAllNeigbhours[NeighborProcessIndex].emplace_back(std::move(MPIParticleSenderStructElementLocalObject));
                        //END OF CHANGE
                        Found = true;
                        break;
                    }

                #ifdef SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION
                if (Found == false)
                    LoggersManagerObject.Log(STREAM("GET PROCESS INDEX FROM = " << NeighborProcessIndex << " " << NeighborParallelTasksIndexes[NeighborProcessIndex] << " " << MPIParticleSenderStructElementLocalObject.SenderParallelTaskIndex << " TO = " << MPIParticleSenderStructElementLocalObject.ReceiverParallelTaskIndex << " " << MPIProcessDataObject.CurrentMPIProcessIndex << endl));
                #endif
            }

            NumberOfReceivedMessages++;
        }

        #ifdef SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION
        int Counter = 0;
        for (const auto& ReceivedParticlesToInsert : ReceivedParticlesToInsertFromAllNeigbhours)
            if (ReceivedParticlesToInsert.empty() == false)
                Counter++;
        LoggersManagerObject.Log(STREAM("FROM NeighborS = " << Counter << " " << MPIProcessDataObject.CurrentMPIProcessIndex));
        #endif

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
            if (NeighborParallelTasksIndexes[NeighborProcessIndex] != -1)
            {
                vector<UniqueIdUInt64Type> ConfirmationOfParticlesToRemoveToSent;

                if (ReceivedParticlesToInsertFromAllNeigbhours[NeighborProcessIndex].empty() == false)
                {
                    //START OF CHANGE - reference, not a copy (a copy would copy all atoms of all particles)
                    const auto& ReceivedParticlesToInsert = ReceivedParticlesToInsertFromAllNeigbhours[NeighborProcessIndex];
                    //END OF CHANGE

                    DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("SENDING CONFIRMATION TO Neighbor = " << ReceivedParticlesToInsert[0].SenderParallelTaskIndex << " " << MPIProcessDataObject.CurrentMPIProcessIndex));)

                    for (const auto& ReceivedParticleUniqueIdToInsert : ReceivedParticlesToInsert)
                        if (ReceivedParticleUniqueIdToInsert.ParticleUniqueId != 0)
                        {
                            SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.X), .PosY = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.Y), .PosZ = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.Z) });

                            UniqueIdUInt64Type UniqueIdOfNewCreatedParticle;
                            if (CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMPIMultiProcessDiffusion(ReceivedParticleUniqueIdToInsert, UniqueIdOfNewCreatedParticle) == true)
                            {
                                auto& ParticleObject = GetParticleFromUniqueId(UniqueIdOfNewCreatedParticle);
                                ParticleObject.SetCenterCoordinates(ParticleObject.Center.X + ReceivedParticleUniqueIdToInsert.Vector.X, ParticleObject.Center.Y + ReceivedParticleUniqueIdToInsert.Vector.Y, ParticleObject.Center.Z + ReceivedParticleUniqueIdToInsert.Vector.Z);
                                CellEngineUseful::MoveAllAtomsInParticleAtomsListByVector(ParticleObject, ReceivedParticleUniqueIdToInsert.Vector.X, ReceivedParticleUniqueIdToInsert.Vector.Y, ReceivedParticleUniqueIdToInsert.Vector.Z);

                                ConfirmationOfParticlesToRemoveToSent.emplace_back(ReceivedParticleUniqueIdToInsert.ParticleUniqueId);

                                NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask++;
                            }
                            else
                            {
                                NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask++;

                                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("NOT SENDING CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ")(" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << MPIProcessDataObject.CurrentMPIProcessIndex << ") NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)
                                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("PARTCLE_INDEX TO NOT SEND CONFIRMATION = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId));)
                            }
                        }
                }

                if (ConfirmationOfParticlesToRemoveToSent.empty() == true)
                    ConfirmationOfParticlesToRemoveToSent.emplace_back(0);

                char BufferToSend[MaxMPIMessageSize];
                int PositionInBuffer = 0;
                unsigned int NumberOfPackedStructures = ConfirmationOfParticlesToRemoveToSent.size();

                MPI_Pack(&NumberOfPackedStructures, 1, MPI_UNSIGNED, BufferToSend, MaxMPIMessageSize, &PositionInBuffer, MPI_COMM_WORLD);
                for (const auto& ParticleToSendElement : ConfirmationOfParticlesToRemoveToSent)
                    MPI_Pack(&ParticleToSendElement, 1, MPI_UINT64_T, BufferToSend, MaxMPIMessageSize, &PositionInBuffer, MPI_COMM_WORLD);
                MPI_Send(BufferToSend, PositionInBuffer, MPI_PACKED, NeighborParallelTasksIndexes[NeighborProcessIndex], 0, MPI_COMM_WORLD);
            }
    }
    CATCH("exchange particles between mpi processes ver 2")

    CellEngineUseful::SwitchOffLogs();
}


// ----- CHANGED (Symmetrical version): the MPI tags - one new tag for the atoms message -----

constexpr int MPITagParticlesForNeighborMPIProcess = 1001;
constexpr int MPITagInsertedFlagsForNeighborMPIProcess = 1002;
//START OF CHANGE
constexpr int MPITagAtomsForNeighborMPIProcess = 1003;
//END OF CHANGE


// ----- CHANGED (Symmetrical version): GetMPIDatatypeForParticleSenderStructForMPIExchange -----

static MPI_Datatype GetMPIDatatypeForParticleSenderStructForMPIExchange()
{
    static const MPI_Datatype ParticleMPIDatatype = []()
    {
        using StructType = ParticleSenderStructForMPIExchange;

        static_assert(std::is_trivially_copyable_v<StructType> && std::is_standard_layout_v<StructType>, "ParticleSenderStructForMPIExchange must stay a plain struct");
        static_assert(std::is_same_v<UniqueIdUInt64Type, std::uint64_t> && std::is_same_v<UniqueIdUInt32Type, std::uint32_t> && std::is_same_v<RealType, float>, "MPI types below must match the C++ types");
        static_assert(sizeof(vector3_16) == 3 * sizeof(std::uint16_t) && sizeof(vector3_Real32) == 3 * sizeof(float), "vector3 must contain exactly X, Y, Z");

        //START OF CHANGE - 8 fields: NumberOfAtoms added at the end
        constexpr int BlockLengths[8] = { 1, 1, 1, 1, 3, 3, 3, 1 };
        constexpr MPI_Aint Displacements[8] = { offsetof(StructType, ParticleUniqueId), offsetof(StructType, ParticleKindId), offsetof(StructType, SenderParallelTaskIndex), offsetof(StructType, ReceiverParallelTaskIndex), offsetof(StructType, ReceiverSectorPos), offsetof(StructType, NewParticleCenter), offsetof(StructType, Vector), offsetof(StructType, NumberOfAtoms) };
        const MPI_Datatype Types[8] = { MPI_UINT64_T, MPI_UINT32_T, MPI_INT, MPI_INT, MPI_UINT16_T, MPI_FLOAT, MPI_FLOAT, MPI_UINT32_T };

        MPI_Datatype FieldsOnlyDatatype;
        MPI_Datatype WholeStructDatatype;
        MPI_Type_create_struct(8, BlockLengths, Displacements, Types, &FieldsOnlyDatatype);
        //END OF CHANGE
        MPI_Type_create_resized(FieldsOnlyDatatype, 0, sizeof(StructType), &WholeStructDatatype);
        MPI_Type_commit(&WholeStructDatatype);
        MPI_Type_free(&FieldsOnlyDatatype);

        return WholeStructDatatype;
    }();

    return ParticleMPIDatatype;
}


// ----- CHANGED (Symmetrical version): ExchangeParticlesBetweenMPIProcessesSendParticlesToAllNeighbors -----

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesSendParticlesToAllNeighbors()
{
    try
    {
        const MPI_Datatype ParticleMPIDatatype = GetMPIDatatypeForParticleSenderStructForMPIExchange();
        const UnsignedInt MaxNumberOfParticlesInOneMessage = GetMaxNumberOfParticlesInOneMPIMessage();

        for (UnsignedInt NeighborIndex = 0; NeighborIndex < NumberOfAllNeighbors; NeighborIndex++)
            if (NeighborParallelTasksIndexes[NeighborIndex] != -1)
            {
                const int NeighborRank = static_cast<int>(NeighborParallelTasksIndexes[NeighborIndex]);
                const int NumberOfParticlesToSend = PrepareParticlesToSendToNeighborMPIProcess(NeighborIndex, MaxNumberOfParticlesInOneMessage);
                MPIExchangeBuffers.NumberOfParticlesSent[NeighborIndex] = NumberOfParticlesToSend;

                if (NumberOfParticlesToSend > 0)
                {
                    MPIExchangeBuffers.InsertedFlagsReceived[NeighborIndex].resize(NumberOfParticlesToSend);
                    MPI_Irecv(MPIExchangeBuffers.InsertedFlagsReceived[NeighborIndex].data(), NumberOfParticlesToSend, MPI_UINT8_T, NeighborRank, MPITagInsertedFlagsForNeighborMPIProcess, MPI_COMM_WORLD, &MPIExchangeRequests.ReceiveInsertedFlagsRequests[NeighborIndex]);
                }

                MPI_Isend(MPIExchangeBuffers.ParticlesToSend[NeighborIndex].data(), NumberOfParticlesToSend, ParticleMPIDatatype, NeighborRank, MPITagParticlesForNeighborMPIProcess, MPI_COMM_WORLD, &MPIExchangeRequests.SendParticlesRequests[NeighborIndex]);

                //START OF CHANGE
                // Second message to the same neighbor: the atoms of all particles above, one particle after another (PrepareParticlesToSendToNeighborMPIProcess put them there).
                // The neighbor knows how many atoms come from the NumberOfAtoms fields, so the message is sent only when there is at least one atom.
                const auto& AtomsToSend = MPIExchangeBuffers.AtomsToSend[NeighborIndex];
                if (AtomsToSend.empty() == false)
                    MPI_Isend(AtomsToSend.data(), static_cast<int>(AtomsToSend.size()), GetMPIDatatypeForCellEngineAtom(), NeighborRank, MPITagAtomsForNeighborMPIProcess, MPI_COMM_WORLD, &MPIExchangeRequests.SendAtomsRequests[NeighborIndex]);
                //END OF CHANGE
            }
    }
    CATCH("sending particles to all neighbor mpi processes")
}


// ----- CHANGED (Symmetrical version): ExchangeParticlesBetweenMPIProcessesPhase1InsertReceivedParticlesAndSendAnswers -----

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesPhase1InsertReceivedParticlesAndSendAnswers()
{
    try
    {
        const MPI_Datatype ParticleMPIDatatype = GetMPIDatatypeForParticleSenderStructForMPIExchange();

        for (UnsignedInt NeighborIndex = 0; NeighborIndex < NumberOfAllNeighbors; NeighborIndex++)
            if (NeighborParallelTasksIndexes[NeighborIndex] != -1)
            {
                MPI_Status Status;
                MPI_Wait(&MPIExchangeRequests.ReceiveParticlesRequests[NeighborIndex], &Status);

                int NumberOfReceivedParticles = 0;
                MPI_Get_count(&Status, ParticleMPIDatatype, &NumberOfReceivedParticles);

                if (NumberOfReceivedParticles > 0)
                {
                    //START OF CHANGE
                    // The atoms of these particles come in the second message from the same neighbor - their number is the sum of NumberOfAtoms.
                    // The neighbor started sending them (MPI_Isend) before its own phase 1, so this receive always finishes.
                    UnsignedInt NumberOfReceivedAtoms = 0;
                    for (int ParticleIndex = 0; ParticleIndex < NumberOfReceivedParticles; ParticleIndex++)
                        NumberOfReceivedAtoms += MPIExchangeBuffers.ReceivedParticles[NeighborIndex][ParticleIndex].NumberOfAtoms;

                    auto& ReceivedAtoms = MPIExchangeBuffers.ReceivedAtoms[NeighborIndex];
                    ReceivedAtoms.resize(NumberOfReceivedAtoms);
                    if (NumberOfReceivedAtoms > 0)
                        MPI_Recv(ReceivedAtoms.data(), static_cast<int>(NumberOfReceivedAtoms), GetMPIDatatypeForCellEngineAtom(), static_cast<int>(NeighborParallelTasksIndexes[NeighborIndex]), MPITagAtomsForNeighborMPIProcess, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    //END OF CHANGE

                    InsertParticlesReceivedFromNeighborMPIProcess(NeighborIndex, NumberOfReceivedParticles);

                    const auto& InsertedFlagsToSend = MPIExchangeBuffers.InsertedFlagsToSend[NeighborIndex];
                    MPI_Isend(InsertedFlagsToSend.data(), static_cast<int>(InsertedFlagsToSend.size()), MPI_UINT8_T, static_cast<int>(NeighborParallelTasksIndexes[NeighborIndex]), MPITagInsertedFlagsForNeighborMPIProcess, MPI_COMM_WORLD, &MPIExchangeRequests.SendInsertedFlagsRequests[NeighborIndex]);
                }
            }
    }
    CATCH("phase 1 of exchange between mpi processes - inserting received particles and sending answers")
}


// ----- CHANGED (Symmetrical version): ExchangeParticlesBetweenMPIProcessesWaitForAllSendsAndClearParticlesToSend -----

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesWaitForAllSendsAndClearParticlesToSend()
{
    try
    {
        MPI_Waitall(static_cast<int>(NumberOfAllNeighbors), MPIExchangeRequests.SendParticlesRequests, MPI_STATUSES_IGNORE);
        //START OF CHANGE
        MPI_Waitall(static_cast<int>(NumberOfAllNeighbors), MPIExchangeRequests.SendAtomsRequests, MPI_STATUSES_IGNORE);
        //END OF CHANGE
        MPI_Waitall(static_cast<int>(NumberOfAllNeighbors), MPIExchangeRequests.SendInsertedFlagsRequests, MPI_STATUSES_IGNORE);

        for (auto& ParticlesToSendToNeighbor : VectorOfParticlesToSendToNeighborParallelTasks)
            ParticlesToSendToNeighbor.clear();
    }
    CATCH("waiting for all sends to neighbor mpi processes and clearing particles to send")
}


// ----- CHANGED (Symmetrical version): PrepareParticlesToSendToNeighborMPIProcess -----

int CellEngineSimulationParallelTasksExecutionManager::PrepareParticlesToSendToNeighborMPIProcess(const UnsignedInt NeighborIndex, const UnsignedInt MaxNumberOfParticlesInOneMessage)
{
    auto& ParticlesToSend = MPIExchangeBuffers.ParticlesToSend[NeighborIndex];
    ParticlesToSend.clear();
    //START OF CHANGE
    auto& AtomsToSend = MPIExchangeBuffers.AtomsToSend[NeighborIndex];
    AtomsToSend.clear();
    //END OF CHANGE

    try
    {
        const auto& ParticlesWaitingToBeSent = VectorOfParticlesToSendToNeighborParallelTasks[NeighborIndex];

        UnsignedInt NumberOfParticlesToSend = ParticlesWaitingToBeSent.size();
        if (NumberOfParticlesToSend > MaxNumberOfParticlesInOneMessage)
        {
            LoggersManagerObject.LogUnconditional(STREAM("ERROR in MPI exchange: process " << MPIProcessDataObject.CurrentMPIProcessIndex << " has " << NumberOfParticlesToSend << " particles for process " << NeighborParallelTasksIndexes[NeighborIndex] << " but one message holds only " << MaxNumberOfParticlesInOneMessage << " - the rest stay where they are in this step. Increase MaxMPIMessageSize."));
            ErrorCounter++;
            NumberOfParticlesToSend = MaxNumberOfParticlesInOneMessage;
        }

        ParticlesToSend.reserve(NumberOfParticlesToSend);
        for (UnsignedInt ParticleIndex = 0; ParticleIndex < NumberOfParticlesToSend; ParticleIndex++)
        {
            const auto& ParticleWaiting = ParticlesWaitingToBeSent[ParticleIndex];
            //START OF CHANGE
            // atoms of the particle - the copy made when the particle was queued, so they are at the position before the move, like NewParticleCenter
            const auto& AtomsOfParticle = ParticleWaiting.ParticleObject.ListOfAtoms;
            ParticlesToSend.emplace_back(ParticleSenderStructForMPIExchange{ .ParticleUniqueId = ParticleWaiting.ParticleUniqueId, .ParticleKindId = ParticleWaiting.ParticleKindId, .SenderParallelTaskIndex = ParticleWaiting.SenderParallelTaskIndex, .ReceiverParallelTaskIndex = ParticleWaiting.ReceiverParallelTaskIndex, .ReceiverSectorPos = ParticleWaiting.ReceiverSectorPos, .NewParticleCenter = ParticleWaiting.NewParticleCenter, .Vector = ParticleWaiting.Vector, .NumberOfAtoms = static_cast<UniqueIdUInt32Type>(AtomsOfParticle.size()) });
            AtomsToSend.insert(AtomsToSend.end(), AtomsOfParticle.begin(), AtomsOfParticle.end());
            //END OF CHANGE
        }
    }
    CATCH("preparing particles to send to neighbor mpi process")

    return static_cast<int>(ParticlesToSend.size());
}


// ----- CHANGED (Symmetrical version): InsertParticlesReceivedFromNeighborMPIProcess -----

void CellEngineSimulationParallelTasksExecutionManager::InsertParticlesReceivedFromNeighborMPIProcess(const UnsignedInt NeighborIndex, const int NumberOfReceivedParticles)
{
    auto& InsertedFlags = MPIExchangeBuffers.InsertedFlagsToSend[NeighborIndex];
    InsertedFlags.clear();

    try
    {
        const auto& ReceivedParticles = MPIExchangeBuffers.ReceivedParticles[NeighborIndex];
        InsertedFlags.assign(NumberOfReceivedParticles, 0);

        //START OF CHANGE
        const auto& ReceivedAtoms = MPIExchangeBuffers.ReceivedAtoms[NeighborIndex];
        UnsignedInt PositionOfFirstAtomOfNextParticle = 0;
        //END OF CHANGE

        ParticleSenderStructForParallelMultiTaskingExecution ParticleToInsert;

        for (int ParticleIndex = 0; ParticleIndex < NumberOfReceivedParticles; ParticleIndex++)
        {
            const auto& ReceivedParticle = ReceivedParticles[ParticleIndex];

            //START OF CHANGE
            // atoms of this particle = the next NumberOfAtoms atoms of the atoms message (counted before "continue", so the position always moves on)
            const auto FirstAtomOfParticle = ReceivedAtoms.begin() + static_cast<std::ptrdiff_t>(PositionOfFirstAtomOfNextParticle);
            PositionOfFirstAtomOfNextParticle += ReceivedParticle.NumberOfAtoms;
            //END OF CHANGE

            if (ReceivedParticle.ParticleUniqueId == 0)
                continue;

            ParticleToInsert.ParticleUniqueId = ReceivedParticle.ParticleUniqueId;
            ParticleToInsert.ParticleKindId = ReceivedParticle.ParticleKindId;
            ParticleToInsert.SenderParallelTaskIndex = ReceivedParticle.SenderParallelTaskIndex;
            ParticleToInsert.ReceiverParallelTaskIndex = ReceivedParticle.ReceiverParallelTaskIndex;
            ParticleToInsert.ReceiverSectorPos = ReceivedParticle.ReceiverSectorPos;
            ParticleToInsert.NewParticleCenter = ReceivedParticle.NewParticleCenter;
            ParticleToInsert.Vector = ReceivedParticle.Vector;
            //START OF CHANGE
            ParticleToInsert.ParticleObject.ListOfAtoms.assign(FirstAtomOfParticle, FirstAtomOfParticle + ReceivedParticle.NumberOfAtoms);
            //END OF CHANGE

            SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(ReceivedParticle.ReceiverSectorPos.X), .PosY = static_cast<SignedInt>(ReceivedParticle.ReceiverSectorPos.Y), .PosZ = static_cast<SignedInt>(ReceivedParticle.ReceiverSectorPos.Z) });

            UniqueIdUInt64Type UniqueIdOfNewCreatedParticle = 0;
            if (CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMPIMultiProcessDiffusion(ParticleToInsert, UniqueIdOfNewCreatedParticle) == true)
            {
                auto& ParticleObject = GetParticleFromUniqueId(UniqueIdOfNewCreatedParticle);
                ParticleObject.SetCenterCoordinates(ParticleObject.Center.X + ReceivedParticle.Vector.X, ParticleObject.Center.Y + ReceivedParticle.Vector.Y, ParticleObject.Center.Z + ReceivedParticle.Vector.Z);
                CellEngineUseful::MoveAllAtomsInParticleAtomsListByVector(ParticleObject, ReceivedParticle.Vector.X, ReceivedParticle.Vector.Y, ReceivedParticle.Vector.Z);

                InsertedFlags[ParticleIndex] = 1;
                NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask++;
            }
            else
                NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask++;
        }
    }
    CATCH("inserting particles received from neighbor mpi process")
}
