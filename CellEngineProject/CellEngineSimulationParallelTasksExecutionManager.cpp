
#include <mpi.h>
#include <chrono>
#include <cstddef>
#include <algorithm>
#include <type_traits>
#include <numeric>    // [VOXEL THREADS 2026-12] NEW: std::iota, std::accumulate
#include <random>     // [VOXEL THREADS 2026-12] NEW: std::random_device (random seed of an execution)
#include <thread>     // [VOXEL THREADS 2026-12] NEW: std::jthread

#include "DateTimeUtils.h"

#include "CellEngineDataFile.h"
#include "CellEngineImGuiMenu.h"
#include "CellEngineSimulationSpace.h"
#include "CellEngineParticlesKindsManager.h"
#include "CellEngineParticlesPhysicalSizesInVoxelSpace.h"
#include "CellEngineThreadPinningToRealCPUCore.h"
#include "CellEngineVoxelSimulationSpace.h"        // [VOXEL THREADS 2026-12] NEW: objects of worker threads are CellEngineVoxelSimulationSpace objects
#include "CellEngineChemicalReactionsManager.h"    // [VOXEL THREADS 2026-12] NEW: levels required by chemical reactions
#include "CellEngineSimulationParallelTasksExecutionManager.h"

#ifdef USE_OPENGL
#include "CellEngineOpenGLVisualiserOfVoxelSimulationSpace.h"
#endif

constexpr bool PrintAdditionalInformationAboutSectorsInMPI = false;
constexpr bool PrintAdditionalInformation = true;
constexpr bool ColdStartMPISimulation = false;

using namespace std;

static int GetCPUOfThread(const vector<int>& CPUsForThreads, const UnsignedInt ThreadIndex)
{
    return CPUsForThreads[(ThreadIndex - 1) % CPUsForThreads.size()];
}

static void MoveBuffersOfParticleToMemoryOfCurrentThread(Particle& ParticleObject)
{
    ListOfAtomsType(ParticleObject.ListOfAtoms).swap(ParticleObject.ListOfAtoms);
    ListOfVoxelsType(ParticleObject.ListOfVoxels).swap(ParticleObject.ListOfVoxels);
    decltype(ParticleObject.BondsBetweenAtomsToDraw)(ParticleObject.BondsBetweenAtomsToDraw).swap(ParticleObject.BondsBetweenAtomsToDraw);
    decltype(ParticleObject.LinkedParticlesPointersList)(ParticleObject.LinkedParticlesPointersList).swap(ParticleObject.LinkedParticlesPointersList);
    decltype(ParticleObject.LinkedParticlesPointersListTemporary)(ParticleObject.LinkedParticlesPointersListTemporary).swap(ParticleObject.LinkedParticlesPointersListTemporary);
    string(ParticleObject.SequenceStr).swap(ParticleObject.SequenceStr);
}

template <class ParticlesInSectorContainerType>
static void MoveParticlesOfSectorToMemoryOfCurrentThread(ParticlesInSectorContainerType& ParticlesInSector, const unordered_set<const Particle*>& ParticlesPointedToByOtherParticles)
{
    ParticlesInSectorContainerType LocalParticlesInSector;
    if constexpr (requires { LocalParticlesInSector.reserve(ParticlesInSector.size()); })
        LocalParticlesInSector.reserve(ParticlesInSector.size());

    for (auto ParticleIterator = ParticlesInSector.begin(); ParticleIterator != ParticlesInSector.end(); )
    {
        const auto NextParticleIterator = next(ParticleIterator);
        Particle& ParticleObject = ParticleIterator->second;

        if (CellEngineUseful::IsDNAorRNA(ParticleObject.ParticleKindId) == false && ParticlesPointedToByOtherParticles.contains(&ParticleObject) == false)
            LocalParticlesInSector.emplace(ParticleIterator->first, ParticleObject);
        else
        {
            MoveBuffersOfParticleToMemoryOfCurrentThread(ParticleObject);
            LocalParticlesInSector.insert(ParticlesInSector.extract(ParticleIterator));
        }

        ParticleIterator = NextParticleIterator;
    }

    ParticlesInSector.swap(LocalParticlesInSector);
}

CellEngineSimulationParallelTasksExecutionManager::CellEngineSimulationParallelTasksExecutionManager() : SimulationSpaceDataForThreads(CellEngineDataFileObjectPointer->CellEngineSimulationSpaceForThreadsObjectsPointer)
{
}

template void CellEngineSimulationParallelTasksExecutionManager::CreateSimulationSpaceForParallelExecution<CellEngineVoxelSimulationSpace>(SimulationSpaceForParallelExecutionContainer<CellEngineSimulationSpace>& CellEngineSimulationSpaceForThreadsObjectsPointer, ParticlesContainer<Particle>& Particles);
template void CellEngineSimulationParallelTasksExecutionManager::CreateSimulationSpaceForParallelExecution<CellEngineFullAtomSimulationSpace>(SimulationSpaceForParallelExecutionContainer<CellEngineSimulationSpace>& CellEngineSimulationSpaceForThreadsObjectsPointer, ParticlesContainer<Particle>& Particles);

template <class SimulationSpaceType>
void CellEngineSimulationParallelTasksExecutionManager::CreateSimulationSpaceForParallelExecution(SimulationSpaceForParallelExecutionContainer<CellEngineSimulationSpace>& CellEngineSimulationSpaceForThreadsObjectsPointer, ParticlesContainer<Particle>& Particles)
{
    try
    {
        CellEngineSimulationSpaceForThreadsObjectsPointer.clear();
        CellEngineSimulationSpaceForThreadsObjectsPointer.resize(CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation);
        for (auto& ThreadLocalParticlesInProximityXPos : CellEngineSimulationSpaceForThreadsObjectsPointer)
        {
            ThreadLocalParticlesInProximityXPos.resize(CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation);
            for (auto& ThreadLocalParticlesInProximityYPos : ThreadLocalParticlesInProximityXPos)
                ThreadLocalParticlesInProximityYPos.resize(CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation);
        }

        const bool CreateInPinnedThreads = (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == false);
        const vector<int> CPUsForThreads = CellEngineThreadPinning::GetCPUsForThreads();
        mutex ConstructorMutex;

        vector<jthread> Threads;
        UnsignedInt ThreadIndexPos = 0;
        FOR_EACH_THREAD_IN_XYZ
        {
            auto CreateSimulationSpaceForOneThread = [&CellEngineSimulationSpaceForThreadsObjectsPointer, &Particles, &CPUsForThreads, &ConstructorMutex, CreateInPinnedThreads, ThreadIndexPos, ThreadXIndex, ThreadYIndex, ThreadZIndex]()
            {
                try
                {
                    if (CreateInPinnedThreads == true)
                        CellEngineThreadPinning::BindCurrentThreadToCPU(GetCPUOfThread(CPUsForThreads, ThreadIndexPos + 1));

                    lock_guard<mutex> LockGuardObject(ConstructorMutex);

                    LoggersManagerObject.Log(STREAM("THREAD INDEXES = " << ThreadIndexPos << " (" << ThreadXIndex << ", " << ThreadYIndex << ", " << ThreadZIndex << ")"));

                    CellEngineSimulationSpaceForThreadsObjectsPointer[ThreadXIndex][ThreadYIndex][ThreadZIndex] = make_shared<SimulationSpaceType>(Particles, false, ThreadIndexPos, ParallelTaskPosType{ .PosX = static_cast<SignedInt>(ThreadXIndex), .PosY = static_cast<SignedInt>(ThreadYIndex), .PosZ = static_cast<SignedInt>(ThreadZIndex) });
                }
                CATCH("creating simulation space for one thread")
            };

            if (CreateInPinnedThreads == true)
                Threads.emplace_back(CreateSimulationSpaceForOneThread);
            else
                CreateSimulationSpaceForOneThread();

            ThreadIndexPos++;
        }

        Threads.clear();
    }
    CATCH("creating simulation space for parallel execution")
}

void CellEngineSimulationParallelTasksExecutionManager::MoveParticlesOfEveryThreadToMemoryOfItsNUMANode(ParticlesContainer<Particle>& Particles)
{
    try
    {
        const auto start_time = chrono::high_resolution_clock::now();

        unordered_set<const Particle*> ParticlesPointedToByOtherParticles;
        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
        {
            const Particle& ParticleWithLinks = ParticleObject.second;
            if (ParticleWithLinks.Prev != nullptr)
                ParticlesPointedToByOtherParticles.insert(ParticleWithLinks.Prev);
            if (ParticleWithLinks.Next != nullptr)
                ParticlesPointedToByOtherParticles.insert(ParticleWithLinks.Next);
            if (ParticleWithLinks.PairedNucleotidePtr != nullptr)
                ParticlesPointedToByOtherParticles.insert(ParticleWithLinks.PairedNucleotidePtr);
            for (const Particle* LinkedParticle : ParticleWithLinks.LinkedParticlesPointersList)
                if (LinkedParticle != nullptr)
                    ParticlesPointedToByOtherParticles.insert(LinkedParticle);
        }

        const vector<int> CPUsForThreads = CellEngineThreadPinning::GetCPUsForThreads();

        vector<jthread> Threads;
        UnsignedInt ThreadIndex = 1;
        FOR_EACH_THREAD_IN_XYZ
        {
            Threads.emplace_back([&Particles, &CPUsForThreads, &ParticlesPointedToByOtherParticles, ThreadIndex, ThreadXIndex, ThreadYIndex, ThreadZIndex]()
            {
                try
                {
                    CellEngineThreadPinning::BindCurrentThreadToCPU(GetCPUOfThread(CPUsForThreads, ThreadIndex));

                    const UnsignedInt EndSectorXIndex = min((ThreadXIndex + 1) * CellEngineConfigDataObject.NumberOfXSectorsInOneParallelTasksInSimulation, CellEngineConfigDataObject.NumberOfParticlesSectorsInX);
                    const UnsignedInt EndSectorYIndex = min((ThreadYIndex + 1) * CellEngineConfigDataObject.NumberOfYSectorsInOneParallelTasksInSimulation, CellEngineConfigDataObject.NumberOfParticlesSectorsInY);
                    const UnsignedInt EndSectorZIndex = min((ThreadZIndex + 1) * CellEngineConfigDataObject.NumberOfZSectorsInOneParallelTasksInSimulation, CellEngineConfigDataObject.NumberOfParticlesSectorsInZ);

                    for (UnsignedInt ParticleSectorXIndex = ThreadXIndex * CellEngineConfigDataObject.NumberOfXSectorsInOneParallelTasksInSimulation; ParticleSectorXIndex < EndSectorXIndex; ParticleSectorXIndex++)
                        for (UnsignedInt ParticleSectorYIndex = ThreadYIndex * CellEngineConfigDataObject.NumberOfYSectorsInOneParallelTasksInSimulation; ParticleSectorYIndex < EndSectorYIndex; ParticleSectorYIndex++)
                            for (UnsignedInt ParticleSectorZIndex = ThreadZIndex * CellEngineConfigDataObject.NumberOfZSectorsInOneParallelTasksInSimulation; ParticleSectorZIndex < EndSectorZIndex; ParticleSectorZIndex++)
                                MoveParticlesOfSectorToMemoryOfCurrentThread(Particles[ParticleSectorXIndex][ParticleSectorYIndex][ParticleSectorZIndex].Particles, ParticlesPointedToByOtherParticles);
                }
                CATCH("moving particles of one thread to memory of its numa node")
            });

            ThreadIndex++;
        }

        Threads.clear();

        const auto stop_time = chrono::high_resolution_clock::now();
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, "Moving particles of every thread to memory of its NUMA node has taken time: ", "Execution in threads")));
    }
    CATCH("moving particles of every thread to memory of its numa node")
}

void CellEngineSimulationParallelTasksExecutionManager::SetProperParallelTasksPositionsAndProperParallelTasksIndexesForEveryParticlesSector(ParticlesContainer<Particle>& ParticlesSectors)
{
    try
    {
        FOR_EACH_SECTOR_IN_XYZ_ONLY
        {
            const ParallelTaskPosType ParallelTaskPos = { .PosX = static_cast<SignedInt>(ParticleSectorXIndex / CellEngineConfigDataObject.NumberOfXSectorsInOneParallelTasksInSimulation), .PosY = static_cast<SignedInt>(ParticleSectorYIndex / CellEngineConfigDataObject.NumberOfYSectorsInOneParallelTasksInSimulation), .PosZ = static_cast<SignedInt>(ParticleSectorZIndex / CellEngineConfigDataObject.NumberOfZSectorsInOneParallelTasksInSimulation) };

            ParticlesSectors[ParticleSectorXIndex][ParticleSectorYIndex][ParticleSectorZIndex].ParallelTaskPos = ParallelTaskPos;

            ParticlesSectors[ParticleSectorXIndex][ParticleSectorYIndex][ParticleSectorZIndex].ParallelTaskIndex = CellEngineDataFileObjectPointer->CellEngineSimulationSpaceForThreadsObjectsPointer[ParallelTaskPos.PosX][ParallelTaskPos.PosY][ParallelTaskPos.PosZ]->CurrentParallelTaskIndex;

            #ifdef SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION
            if constexpr (PrintAdditionalInformation == true)
                LoggersManagerObject.Log(STREAM("ThreadPos = " << ParallelTaskPos.PosX << "'" << ParallelTaskPos.PosY << "'" << ParallelTaskPos.PosZ << " ProcessIndex = " << ParticlesSectors[ParticleSectorXIndex][ParticleSectorYIndex][ParticleSectorZIndex].ParallelTaskIndex));
            #endif
        }
    }
    CATCH("setting proper thread index for every particles sector")
}

static UnsignedInt GetParallelTaskGroupNumber(const UnsignedInt ThreadXIndex, const UnsignedInt ThreadYIndex, const UnsignedInt ThreadZIndex)
{
    if (ThreadZIndex % 2 == 0)
        return ThreadXIndex % 2 != ThreadYIndex % 2;
    else
        return ThreadXIndex % 2 == ThreadYIndex % 2;
}

SignedInt CellEngineSimulationParallelTasksExecutionManager::GetProcessPrevNeighbor(const SignedInt ThreadXIndex, const SignedInt ThreadYIndex, const SignedInt ThreadZIndex) const
{
    if (ThreadXIndex >= 0 && ThreadYIndex >= 0 && ThreadZIndex >= 0)
        return SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->CurrentParallelTaskIndex;
    else
        return -1;
}

SignedInt CellEngineSimulationParallelTasksExecutionManager::GetProcessNextNeighbor(const SignedInt ThreadXIndex, const SignedInt ThreadYIndex, const SignedInt ThreadZIndex) const
{
    if (static_cast<SignedInt>(ThreadXIndex) < CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation && static_cast<SignedInt>(ThreadYIndex) < CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation && static_cast<SignedInt>(ThreadZIndex) < CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation)
        return SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->CurrentParallelTaskIndex;
    else
        return -1;
}

void CellEngineSimulationParallelTasksExecutionManager::CreateDataForEveryMPIProcessForParallelExecution()
{
    try
    {
        SignedInt MPIProcessIndex = 0;

        for (UnsignedInt MPIProcessXIndex = 0; MPIProcessXIndex < CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation; MPIProcessXIndex++)
            for (UnsignedInt MPIProcessYIndex = 0; MPIProcessYIndex < CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation; MPIProcessYIndex++)
                for (UnsignedInt MPIProcessZIndex = 0; MPIProcessZIndex < CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation; MPIProcessZIndex++)
                {
                    if (MPIProcessIndex == MPIProcessDataObject.CurrentMPIProcessIndex)
                    {
                        SimulationSpaceSectorsRangesForCurrentParallelTask.SetParameters(MPIProcessXIndex * CellEngineConfigDataObject.NumberOfXSectorsInOneParallelTasksInSimulation, MPIProcessYIndex * CellEngineConfigDataObject.NumberOfYSectorsInOneParallelTasksInSimulation, MPIProcessZIndex * CellEngineConfigDataObject.NumberOfZSectorsInOneParallelTasksInSimulation, (MPIProcessXIndex + 1) * CellEngineConfigDataObject.NumberOfXSectorsInOneParallelTasksInSimulation, (MPIProcessYIndex + 1) * CellEngineConfigDataObject.NumberOfYSectorsInOneParallelTasksInSimulation, (MPIProcessZIndex + 1) * CellEngineConfigDataObject.NumberOfZSectorsInOneParallelTasksInSimulation);

                        LoggersManagerObject.Log(STREAM("MPIProcessIndex Bounds = " << MPIProcessDataObject.CurrentMPIProcessIndex << " (" << SimulationSpaceSectorsRangesForCurrentParallelTask.StartXPos << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.StartYPos << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.StartZPos << ") (" << SimulationSpaceSectorsRangesForCurrentParallelTask.EndXPos << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.EndYPos << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.EndZPos << ")"));

                        ParallelTaskGroupNumber = GetParallelTaskGroupNumber(MPIProcessXIndex, MPIProcessYIndex, MPIProcessZIndex);

                        LoggersManagerObject.Log(STREAM("ParallelTaskGroupNumber = " << ParallelTaskGroupNumber << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " (" << MPIProcessXIndex << "," << MPIProcessYIndex << "," << MPIProcessZIndex << ")"));

                        NeighborParallelTasksIndexes[0] = GetProcessPrevNeighbor(static_cast<SignedInt>(MPIProcessXIndex) - 1, static_cast<SignedInt>(MPIProcessYIndex), static_cast<SignedInt>(MPIProcessZIndex));
                        NeighborParallelTasksIndexes[1] = GetProcessPrevNeighbor(static_cast<SignedInt>(MPIProcessXIndex), static_cast<SignedInt>(MPIProcessYIndex) - 1, static_cast<SignedInt>(MPIProcessZIndex));
                        NeighborParallelTasksIndexes[2] = GetProcessPrevNeighbor(static_cast<SignedInt>(MPIProcessXIndex), static_cast<SignedInt>(MPIProcessYIndex), static_cast<SignedInt>(MPIProcessZIndex) - 1);

                        NeighborParallelTasksIndexes[3] = GetProcessNextNeighbor(static_cast<SignedInt>(MPIProcessXIndex) + 1, static_cast<SignedInt>(MPIProcessYIndex), static_cast<SignedInt>(MPIProcessZIndex));
                        NeighborParallelTasksIndexes[4] = GetProcessNextNeighbor(static_cast<SignedInt>(MPIProcessXIndex), static_cast<SignedInt>(MPIProcessYIndex) + 1, static_cast<SignedInt>(MPIProcessZIndex));
                        NeighborParallelTasksIndexes[5] = GetProcessNextNeighbor(static_cast<SignedInt>(MPIProcessXIndex), static_cast<SignedInt>(MPIProcessYIndex), static_cast<SignedInt>(MPIProcessZIndex) + 1);

                        ListOfParticlesToChangeSectors.reserve(65536);

                        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
                            if (NeighborParallelTasksIndexes[NeighborProcessIndex] != -1)
                            {
                                VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].reserve(16384);
                                VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].reserve(16384);
                            }

                        LoggersManagerObject.Log(STREAM("MPIProcessIndex Neighbors = " <<  MPIProcessDataObject.CurrentMPIProcessIndex << " " << NeighborParallelTasksIndexes[0] << " " << NeighborParallelTasksIndexes[1] << " " << NeighborParallelTasksIndexes[2] << " " << NeighborParallelTasksIndexes[3] << " " << NeighborParallelTasksIndexes[4] << " " << NeighborParallelTasksIndexes[5]));
                    }

                    MPIProcessIndex++;
                }

        NumberOfActiveNeighbors = count_if(NeighborParallelTasksIndexes, NeighborParallelTasksIndexes + NumberOfAllNeighbors, [](const auto& Element){ return Element != -1; });

        LoggersManagerObject.Log(STREAM("NumberOfActiveNeighbors = " << NumberOfActiveNeighbors));
    }
    CATCH("creating data for every mpi process for parallel execution")
}

constexpr SignedInt NeighborOffsetX[NumberOfAllNeighbors] = { -1,  0,  0, +1,  0,  0 };
constexpr SignedInt NeighborOffsetY[NumberOfAllNeighbors] = {  0, -1,  0,  0, +1,  0 };
constexpr SignedInt NeighborOffsetZ[NumberOfAllNeighbors] = {  0,  0, -1,  0,  0, +1 };

SignedInt CellEngineSimulationParallelTasksExecutionManager::GetProcessNeighbor(const SignedInt ThreadXIndex, const SignedInt ThreadYIndex, const SignedInt ThreadZIndex) const
{
    if (ThreadXIndex >= 0 && ThreadXIndex < static_cast<SignedInt>(CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation) && ThreadYIndex >= 0 && ThreadYIndex < static_cast<SignedInt>(CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation) && ThreadZIndex >= 0 && ThreadZIndex < static_cast<SignedInt>(CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation))
        return static_cast<SignedInt>(SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->CurrentParallelTaskIndex);
    else
        return -1;
}

void CellEngineSimulationParallelTasksExecutionManager::CreateDataForEveryThreadForParallelExecution()
{
    try
    {
        LoggersManagerObject.Log(STREAM("STEP 1"));

        SignedInt ThreadIndex = 0;

        FOR_EACH_THREAD_IN_XYZ
        {
            const auto& ThreadData = SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex];

            ThreadData->SimulationSpaceSectorsRangesForCurrentParallelTask.SetParameters(ThreadXIndex * CellEngineConfigDataObject.NumberOfXSectorsInOneParallelTasksInSimulation, ThreadYIndex * CellEngineConfigDataObject.NumberOfYSectorsInOneParallelTasksInSimulation, ThreadZIndex * CellEngineConfigDataObject.NumberOfZSectorsInOneParallelTasksInSimulation, (ThreadXIndex + 1) * CellEngineConfigDataObject.NumberOfXSectorsInOneParallelTasksInSimulation, (ThreadYIndex + 1) * CellEngineConfigDataObject.NumberOfYSectorsInOneParallelTasksInSimulation, (ThreadZIndex + 1) * CellEngineConfigDataObject.NumberOfZSectorsInOneParallelTasksInSimulation);

            ThreadData->ParallelTaskGroupNumber = GetParallelTaskGroupNumber(ThreadXIndex, ThreadYIndex, ThreadZIndex);

            for (UnsignedInt DirectionIndex = 0; DirectionIndex < NumberOfAllNeighbors; DirectionIndex++)
                ThreadData->TwoThreadsWallSychronizationBarriersIndexes[DirectionIndex] = -1;

            if constexpr (PrintAdditionalInformation == true)
            {
                LoggersManagerObject.Log(STREAM("Current Thread Index = " << ThreadData->CurrentParallelTaskIndex << " Thread Bounds = (" << SimulationSpaceSectorsRangesForCurrentParallelTask.StartXPos << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.StartYPos << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.StartZPos << ") (" << SimulationSpaceSectorsRangesForCurrentParallelTask.EndXPos << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.EndYPos << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.EndZPos << ")"));
                LoggersManagerObject.Log(STREAM("ParallelTaskGroupNumber = " << ThreadData->ParallelTaskGroupNumber << " Thread Position = (" << ThreadXIndex << "," << ThreadYIndex << "," << ThreadZIndex << ")"));
            }

            ThreadIndex++;
        }

        LoggersManagerObject.Log(STREAM("STEP 2"));

        FOR_EACH_THREAD_IN_XYZ
        {
            const auto& ThreadData = SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex];

            ThreadData->NumberOfActiveNeighbors = 0;

            for (UnsignedInt DirectionIndex = 0; DirectionIndex < NumberOfAllNeighbors; DirectionIndex++)
            {
                const SignedInt NeighborXIndex = ThreadXIndex + NeighborOffsetX[DirectionIndex];
                const SignedInt NeighborYIndex = ThreadYIndex + NeighborOffsetY[DirectionIndex];
                const SignedInt NeighborZIndex = ThreadZIndex + NeighborOffsetZ[DirectionIndex];

                ThreadData->NeighborParallelTasksIndexes[DirectionIndex] = GetProcessNeighbor(NeighborXIndex, NeighborYIndex, NeighborZIndex);
                #ifdef NEIGHBOR_PARALLEL_TASKS_POSITIONS
                ThreadData->NeighborParallelTasksPositions[DirectionIndex] = ParallelTaskPosType{ .PosX = NeighborXIndex, .PosY = NeighborYIndex, .PosZ = NeighborZIndex };
                #endif

                if (ThreadData->NeighborParallelTasksIndexes[DirectionIndex] != -1)
                    ThreadData->NumberOfActiveNeighbors++;
            }

            if constexpr (PrintAdditionalInformation == true)
            {
                const auto NPI = ThreadData->NeighborParallelTasksIndexes;
                LoggersManagerObject.Log(STREAM("Thread Neighbors = " << ThreadData->CurrentParallelTaskIndex << " " << NPI[0] << " " << NPI[1] << " " << NPI[2] << " " << NPI[3] << " " << NPI[4] << " " << NPI[5]));
                #ifdef NEIGHBOR_PARALLEL_TASKS_POSITIONS
                const auto NTI = ThreadData->NeighborParallelTasksPositions;
                LoggersManagerObject.Log(STREAM("Thread Neighbors Indexes = " << ThreadData->CurrentParallelTaskIndex << " (" << NTI[0].PosX << " " << NTI[0].PosY << " " << NTI[0].PosZ << ") (" << NTI[1].PosX << " " << NTI[1].PosY << " " << NTI[1].PosZ << ") (" << NTI[2].PosX << " " << NTI[2].PosY << " " << NTI[2].PosZ << ") (" << NTI[3].PosX << " " << NTI[3].PosY << " " << NTI[3].PosZ << ") (" << NTI[4].PosX << " " << NTI[4].PosY << " " << NTI[4].PosZ << ") (" << NTI[5].PosX << " " << NTI[5].PosY << " " << NTI[5].PosZ << ")"));
                #endif
            }

            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ListOfParticlesToChangeSectors.reserve(65536);

            for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
                if (ThreadData->NeighborParallelTasksIndexes[NeighborProcessIndex] != -1)
                {
                    ThreadData->VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].reserve(16384);
                    ThreadData->VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].reserve(16384);
                }
        }

        LoggersManagerObject.Log(STREAM("STEP 3"));

        TwoThreadsWallChannels.clear();
        TwoThreadsWallSychronizationBarriers.clear();
        UnsignedInt TwoThreadsWallSychronizationBarriersNumber = 0;

        FOR_EACH_THREAD_IN_XYZ
        {
            if (ThreadXIndex + 1 < CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation)
            {
                TwoThreadsWallChannels.emplace_back(make_unique<WallChannel>());
                TwoThreadsWallSychronizationBarriers.emplace_back(make_unique<barrier<>>(2));

                SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->TwoThreadsWallSychronizationBarriersIndexes[3] = TwoThreadsWallSychronizationBarriersNumber;
                SimulationSpaceDataForThreads[ThreadXIndex + 1][ThreadYIndex][ThreadZIndex]->TwoThreadsWallSychronizationBarriersIndexes[0] = TwoThreadsWallSychronizationBarriersNumber;

                LoggersManagerObject.Log(STREAM("THE WALL " << TwoThreadsWallSychronizationBarriersNumber << " CONNECTS CUBE (" << ThreadXIndex << "," << ThreadYIndex << "," << ThreadZIndex << ") with CUBE (" << ThreadXIndex + 1 << "," << ThreadYIndex << "," << ThreadZIndex << ")"));
                ++TwoThreadsWallSychronizationBarriersNumber;
            }
            if (ThreadYIndex + 1 < CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation)
            {
                TwoThreadsWallChannels.emplace_back(make_unique<WallChannel>());
                TwoThreadsWallSychronizationBarriers.emplace_back(make_unique<barrier<>>(2));

                SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->TwoThreadsWallSychronizationBarriersIndexes[4] = TwoThreadsWallSychronizationBarriersNumber;
                SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex + 1][ThreadZIndex]->TwoThreadsWallSychronizationBarriersIndexes[1] = TwoThreadsWallSychronizationBarriersNumber;

                LoggersManagerObject.Log(STREAM("THE WALL " << TwoThreadsWallSychronizationBarriersNumber << " CONNECTS CUBE (" << ThreadXIndex << "," << ThreadYIndex << "," << ThreadZIndex << ") with CUBE (" << ThreadXIndex << "," << ThreadYIndex + 1 << "," << ThreadZIndex << ")"));
                ++TwoThreadsWallSychronizationBarriersNumber;
            }
            if (ThreadZIndex + 1 < CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation)
            {
                TwoThreadsWallChannels.emplace_back(make_unique<WallChannel>());
                TwoThreadsWallSychronizationBarriers.emplace_back(make_unique<barrier<>>(2));

                SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->TwoThreadsWallSychronizationBarriersIndexes[5] = TwoThreadsWallSychronizationBarriersNumber;
                SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex + 1]->TwoThreadsWallSychronizationBarriersIndexes[2] = TwoThreadsWallSychronizationBarriersNumber;

                LoggersManagerObject.Log(STREAM("THE WALL " << TwoThreadsWallSychronizationBarriersNumber << " CONNECTS CUBE (" << ThreadXIndex << "," << ThreadYIndex << "," << ThreadZIndex << ") with CUBE (" << ThreadXIndex << "," << ThreadYIndex << "," << ThreadZIndex + 1 << ")"));
                ++TwoThreadsWallSychronizationBarriersNumber;
            }
        }

        LoggersManagerObject.Log(STREAM("WALLS NUMBER 2 = " << TwoThreadsWallSychronizationBarriersNumber));
    }
    CATCH("creating data for every mpi process for parallel execution")
}

#ifdef SHORTER_CODE
void CellEngineSimulationParallelTasksExecutionManager::JoinReactionsStatisticsFromThreads(vector<map<UnsignedInt, ChemicalReactionStatistics>>& SavedReactionsMap, const UnsignedInt SimulationStepNumber) const
{
    try
    {
        if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
        {
            if (CellEngineConfigDataObject.OpenGLGraphicsSwitchedOff == false && MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber)
            {
                int ValueToSend = 3;
                MPI_Bcast(&ValueToSend, 1, MPI_INT, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);
            }

            for (const auto& [ReactionStatisticsDataFirst, ReactionStatisticsDataSecond] : SavedReactionsMap.back())
            {
                LoggersManagerObject.Log(STREAM("ReactionStatisticsData S = " << ReactionStatisticsDataFirst << " " << ReactionStatisticsDataSecond.Counter << " " << MPIProcessDataObject.CurrentMPIProcessIndex));

                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMapForMPI[SimulationStepNumber - 1].emplace_back(ReactionStatisticsDataFirst, ReactionStatisticsDataSecond.Counter);
            }

            if (CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMapForMPI[SimulationStepNumber - 1].empty() == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMapForMPI[SimulationStepNumber - 1].emplace_back(10001, 1);

            const int SavedReactionsMapForMPILength = CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMapForMPI[SimulationStepNumber - 1].size();
            int SavedReactionsMapForMPILengths[MPIProcessDataObject.NumberOfMPIProcesses];
            MPI_Gather(&SavedReactionsMapForMPILength, 1, MPI_INT, SavedReactionsMapForMPILengths, 1, MPI_INT, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);

            LoggersManagerObject.Log(STREAM("SavedReactionsMapForMPILength = " << SavedReactionsMapForMPILength << " " << MPIProcessDataObject.CurrentMPIProcessIndex));

            int MaximumOfAllSavedReactionsMapForMPILengths;
            if (MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber)
                MaximumOfAllSavedReactionsMapForMPILengths = *max_element(SavedReactionsMapForMPILengths, SavedReactionsMapForMPILengths + MPIProcessDataObject.NumberOfMPIProcesses);

            MPI_Bcast(&MaximumOfAllSavedReactionsMapForMPILengths, 1, MPI_INT, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);

            LoggersManagerObject.Log(STREAM("MaximumOfAllSavedReactionsMapForMPILengths = " << MaximumOfAllSavedReactionsMapForMPILengths << " " << MPIProcessDataObject.CurrentMPIProcessIndex));

            const unique_ptr<ChemicalReactionStatistics[]> ReactionStatisticsVectorGatheringFromAllMPIProcessPointer(new ChemicalReactionStatistics[MaximumOfAllSavedReactionsMapForMPILengths * MPIProcessDataObject.NumberOfMPIProcesses + 1]);

            const int NumberOfBytesToGatherFromEveryProcess = static_cast<int>(MaximumOfAllSavedReactionsMapForMPILengths * sizeof(ChemicalReactionStatistics));
            MPI_Gather(CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMapForMPI[SimulationStepNumber - 1].data(), NumberOfBytesToGatherFromEveryProcess, MPI_BYTE, ReactionStatisticsVectorGatheringFromAllMPIProcessPointer.get(), NumberOfBytesToGatherFromEveryProcess, MPI_BYTE, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);

            if (MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber)
            {
                SavedReactionsMap[SimulationStepNumber - 1].clear();
                for (UniqueIdUInt64Type LocalMPIProcessIndex = 0; LocalMPIProcessIndex < MPIProcessDataObject.NumberOfMPIProcesses; LocalMPIProcessIndex++)
                    for (UnsignedInt ReactionStatisticsDataIndex = MaximumOfAllSavedReactionsMapForMPILengths * LocalMPIProcessIndex; ReactionStatisticsDataIndex < MaximumOfAllSavedReactionsMapForMPILengths * LocalMPIProcessIndex + SavedReactionsMapForMPILengths[LocalMPIProcessIndex]; ReactionStatisticsDataIndex++)
                    {
                        const auto& [ReactionId, Counter] = ReactionStatisticsVectorGatheringFromAllMPIProcessPointer.get()[ReactionStatisticsDataIndex];
                        LoggersManagerObject.Log(STREAM("ReactionStatisticsData 1 = " << ReactionStatisticsDataIndex << " " << ReactionId << " " << Counter << " LocalMPIProcessIndex = " << LocalMPIProcessIndex << " " << MPIProcessDataObject.CurrentMPIProcessIndex));
                        if (ReactionId != 0 && Counter != 0)
                        {
                            LoggersManagerObject.Log(STREAM("ReactionStatisticsData 2 = " << ReactionId << " " << ReactionStatisticsDataIndex << " " << Counter << " LocalMPIProcessIndex = " << LocalMPIProcessIndex << " " << MPIProcessDataObject.CurrentMPIProcessIndex));
                            SavedReactionsMap[SimulationStepNumber - 1][ReactionId] = { ReactionId, SavedReactionsMap[SimulationStepNumber - 1][ReactionId].Counter += Counter };
                        }
                    }
            }
        }
        else
            FOR_EACH_THREAD_IN_XYZ
                for (const auto& [ReactionStatisticsDataFirst, ReactionStatisticsDataSecond] : SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->SavedReactionsMap.back())
                    SavedReactionsMap[SimulationStepNumber - 1][ReactionStatisticsDataFirst].Counter += ReactionStatisticsDataSecond.Counter;
    }
    CATCH("joining statistics from threads")
}
#else
void CellEngineSimulationParallelTasksExecutionManager::JoinStatisticsFromThreads(vector<map<UnsignedInt, ChemicalReactionStatistics>>& SavedReactionsMap, const UnsignedInt SimulationStepNumber) const
{
    try
    {
        FOR_EACH_THREAD_IN_XYZ
            for (const auto& ReactionData : SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->SavedReactionsMap[SimulationStepNumber - 1])
                if (SavedReactionsMap[SimulationStepNumber - 1].contains(ReactionData.second.ChemicalReactionId))
                    SavedReactionsMap[SimulationStepNumber - 1].find(ReactionData.second.ChemicalReactionId)->second.Counter += ReactionData.second.Counter;
                else
                    SavedReactionsMap[SimulationStepNumber - 1].insert(ReactionData);
    }
    CATCH("joining statistics from threads extended")
}
#endif

static void LogCenterOfParticleWithThreadIndex(const Particle& ParticleObject, const ThreadIdType ThreadXIndex, const ThreadIdType ThreadYIndex, const ThreadIdType ThreadZIndex)
{
    LoggersManagerObject.Log(STREAM("Center: " << ParticleObject.Center.X << " " << ParticleObject.Center.Y << " " << ParticleObject.Center.Z << endl));
    LoggersManagerObject.Log(STREAM("THREAD POS = " << ThreadXIndex << ", " << ThreadYIndex << ", " << ThreadZIndex << endl));
    LoggersManagerObject.Log(STREAM(endl));
}

void CellEngineSimulationParallelTasksExecutionManager::FirstSendParticlesForThreads(const bool PrintCenterOfParticleWithThreadIndex, const bool PrintTime)
{
    try
    {
        LoggersManagerObject.LogStatistics(STREAM("THREAD = " << CurrentParallelTaskIndex << " X = " << CellEngineConfigDataObject.NumberOfParticlesSectorsInX << " Y = " << CellEngineConfigDataObject.NumberOfParticlesSectorsInY << " Z = " << CellEngineConfigDataObject.NumberOfParticlesSectorsInZ));

        UnsignedInt GoodParticlesCounter = 0;
        UnsignedInt BadParticlesCounter = 0;

        SaveFormerParticlesAsVectorElements();

        const auto start_time = chrono::high_resolution_clock::now();

        FOR_EACH_THREAD_IN_XYZ
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.clear();

        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
            if (ParticleObject.second.Center.X < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension && ParticleObject.second.Center.Y < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension && ParticleObject.second.Center.Z < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension)
            {
                const UnsignedInt ThreadXIndex = floor(ParticleObject.second.Center.X / CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace);
                const UnsignedInt ThreadYIndex = floor(ParticleObject.second.Center.Y / CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace);
                const UnsignedInt ThreadZIndex = floor(ParticleObject.second.Center.Z / CellEngineConfigDataObject.SizeOfZInOneParallelTasksInSimulationSpace);

                if (PrintCenterOfParticleWithThreadIndex == true)
                    LogCenterOfParticleWithThreadIndex(ParticleObject.second, ThreadXIndex, ThreadYIndex, ThreadZIndex);

                SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.insert(ParticleObject);

                GoodParticlesCounter++;
            }
            else
                BadParticlesCounter++;

        FOR_EACH_THREAD_IN_XYZ
            if (PrintCenterOfParticleWithThreadIndex == true)
                LoggersManagerObject.Log(STREAM("THREAD[" << ThreadXIndex << "," << ThreadYIndex << "," << ThreadZIndex << "] SIZE = " << SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.size()));

        const auto stop_time = chrono::high_resolution_clock::now();

        if (PrintTime == true)
            LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, "First sending particles to threads has taken time = ","Execution in threads")));

        LoggersManagerObject.Log(STREAM("All particles counter = " << GoodParticlesCounter << " Bad particles counter = " << BadParticlesCounter));
    }
    CATCH("first sending particles for threads")
}

static void PrintThreadIndexes(const Particle& ParticleObject, const ThreadIdType CurrentThreadIndex, const UnsignedInt ThreadXIndex, const UnsignedInt ThreadYIndex, const UnsignedInt ThreadZIndex, const UnsignedInt ThreadXIndexNew, const UnsignedInt ThreadYIndexNew, const UnsignedInt ThreadZIndexNew)
{
    LoggersManagerObject.Log(STREAM("Particle Center: " << ParticleObject.ParticleUniqueId << " " << ParticleObject.Center.X << " " << ParticleObject.Center.Y << " " << ParticleObject.Center.Z << " " << ParticlesKindsManagerObject.ConvertParticleTypeToString(ParticlesKindsManagerObject.GetParticleKind(ParticleObject.ParticleKindId).ParticleKindSpecialDataSector[0].ParticleType)));
    LoggersManagerObject.Log(STREAM("THREAD POS NEW = " << ThreadXIndexNew << ", " << ThreadYIndexNew << ", " << ThreadZIndexNew));
    LoggersManagerObject.Log(STREAM("THREAD POS = " << ThreadXIndex << ", " << ThreadYIndex << ", " << ThreadZIndex));
    LoggersManagerObject.Log(STREAM(endl));
}

static void PrintDataAboutParticlesExchange(const bool PrintInfo, const chrono::time_point<chrono::system_clock, chrono::system_clock::duration>& start_time, const chrono::time_point<chrono::system_clock, chrono::system_clock::duration>& stop_time, const UnsignedInt ExchangedParticleCounter, const bool StateOfSimulationSpaceDivisionForThreads)
{
    if (PrintInfo == true)
    {
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, "Exchanging particles between threads has taken time = ","Execution in threads")));
        LoggersManagerObject.Log(STREAM("Number of exchanged particles: " << ExchangedParticleCounter));
        LoggersManagerObject.Log(STREAM("StateOfSimulationSpaceDivisionForThreads: " << StateOfSimulationSpaceDivisionForThreads));
    }
}

vector<vector<vector<ParticlesContainerInternal<Particle>>>> CellEngineSimulationParallelTasksExecutionManager::GatherParticlesToExchangeBetweenThreads(const UnsignedInt TypeOfGet, const UnsignedInt ThreadXIndex, const UnsignedInt ThreadYIndex, const UnsignedInt ThreadZIndex, UnsignedInt& ExchangedParticleCounter, const bool StateOfSimulationSpaceDivisionForThreads, const bool PrintInfo) const
{
    vector<vector<vector<ParticlesContainerInternal<Particle>>>> ParticlesToExchange(CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation, vector<vector<ParticlesContainerInternal<Particle>>>(CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation, vector<ParticlesContainerInternal<Particle>>(CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation)));

    try
    {
        auto ParticleIter = SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.begin();

        while (ParticleIter != SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.end())
        {
            const UnsignedInt SizeOfXInOneThreadInSimulationSpaceDiv2 = (StateOfSimulationSpaceDivisionForThreads == false ? 0 : (CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace / 2));
            const UnsignedInt SizeOfYInOneThreadInSimulationSpaceDiv2 = (StateOfSimulationSpaceDivisionForThreads == false ? 0 : (CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace / 2));
            const UnsignedInt SizeOfZInOneThreadInSimulationSpaceDiv2 = (StateOfSimulationSpaceDivisionForThreads == false ? 0 : (CellEngineConfigDataObject.SizeOfZInOneParallelTasksInSimulationSpace / 2));

            if (StateOfSimulationSpaceDivisionForThreads == true)
                if (ParticleIter->second.Center.X < SizeOfXInOneThreadInSimulationSpaceDiv2 || ParticleIter->second.Center.Y < SizeOfYInOneThreadInSimulationSpaceDiv2 || ParticleIter->second.Center.Z < SizeOfZInOneThreadInSimulationSpaceDiv2)
                {
                    if (PrintInfo == true)
                        LogCenterOfParticleWithThreadIndex(ParticleIter->second, ThreadXIndex, ThreadYIndex, ThreadZIndex);
                    ++ParticleIter;
                    continue;
                }

            const UnsignedInt ThreadXIndexNew = floor((ParticleIter->second.Center.X - SizeOfXInOneThreadInSimulationSpaceDiv2) / CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace);
            const UnsignedInt ThreadYIndexNew = floor((ParticleIter->second.Center.Y - SizeOfYInOneThreadInSimulationSpaceDiv2) / CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace);
            const UnsignedInt ThreadZIndexNew = floor((ParticleIter->second.Center.Z - SizeOfZInOneThreadInSimulationSpaceDiv2) / CellEngineConfigDataObject.SizeOfZInOneParallelTasksInSimulationSpace);

            if (PrintInfo == true)
                PrintThreadIndexes(ParticleIter->second, CurrentParallelTaskIndex, ThreadXIndex, ThreadYIndex, ThreadZIndex, ThreadXIndexNew, ThreadYIndexNew, ThreadZIndexNew);

            if ((ThreadXIndex != ThreadXIndexNew) || (ThreadYIndex != ThreadYIndexNew) || (ThreadZIndex != ThreadZIndexNew))
            {
                switch (TypeOfGet)
                {
                    case 0 : SimulationSpaceDataForThreads[ThreadXIndexNew][ThreadYIndexNew][ThreadZIndexNew]->ParticlesForThreads.insert(SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.extract(ParticleIter++)); break;
                    case 1 : ParticlesToExchange[ThreadXIndexNew][ThreadYIndexNew][ThreadZIndexNew].Particles.insert(SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.extract(ParticleIter++)); break;
                    default : break;
                }

                ExchangedParticleCounter++;
            }
            else
                ++ParticleIter;
        }
    }
    CATCH("gathering particles to exchange between threads")

    return ParticlesToExchange;
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreads(const UnsignedInt StepOutside, const bool StateOfSimulationSpaceDivisionForThreads, const bool PrintInfo) const
{
    try
    {
        const auto start_time = chrono::high_resolution_clock::now();

        UnsignedInt ExchangedParticleCounter = 0;

        FOR_EACH_THREAD_IN_XYZ
            GatherParticlesToExchangeBetweenThreads(0, ThreadXIndex, ThreadYIndex, ThreadZIndex, ExchangedParticleCounter, StateOfSimulationSpaceDivisionForThreads, PrintInfo);

        const auto stop_time = chrono::high_resolution_clock::now();

        PrintDataAboutParticlesExchange(PrintInfo, start_time, stop_time, ExchangedParticleCounter, StateOfSimulationSpaceDivisionForThreads);
    }
    CATCH("exchanging particles between threads")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsParallelInsert(const UnsignedInt StepOutside, const bool StateOfSimulationSpaceDivisionForThreads, const bool PrintInfo) const
{
    try
    {
        UnsignedInt ExchangedParticleCounter = 0;

        const auto start_time = chrono::high_resolution_clock::now();

        vector<vector<vector<ParticlesContainerInternal<Particle>>>> ParticlesToExchange;

        {
            lock_guard LockGuardObject1{ SimulationSpaceDataForThreads[CurrentParallelTaskPos.PosX][CurrentParallelTaskPos.PosY][CurrentParallelTaskPos.PosZ]->MainExchangeParticlesMutexObject };

            ParticlesToExchange = GatherParticlesToExchangeBetweenThreads(1, CurrentParallelTaskPos.PosX, CurrentParallelTaskPos.PosY, CurrentParallelTaskPos.PosZ, ExchangedParticleCounter, StateOfSimulationSpaceDivisionForThreads, PrintInfo);
        }

        FOR_EACH_THREAD_IN_XYZ
            if (ParticlesToExchange[ThreadXIndex][ThreadYIndex][ThreadZIndex].Particles.empty() == false)
            {
                lock_guard LockGuardObject2{ SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->MainExchangeParticlesMutexObject };

                for (const auto& ParticleToExchange : ParticlesToExchange[ThreadXIndex][ThreadYIndex][ThreadZIndex].Particles)
                    SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.insert(ParticleToExchange);
            }

        const auto stop_time = chrono::high_resolution_clock::now();

        PrintDataAboutParticlesExchange(PrintInfo, start_time, stop_time, ExchangedParticleCounter, StateOfSimulationSpaceDivisionForThreads);
    }
    CATCH("exchanging particles between threads")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsParallelExtract(const UnsignedInt StepOutside, const bool StateOfSimulationSpaceDivisionForThreads, const bool PrintInfo) const
{
    try
    {
        UnsignedInt ExchangedParticleCounter = 0;

        const auto start_time = chrono::high_resolution_clock::now();

        vector<vector<vector<ParticlesContainerInternal<Particle>>>> ParticlesToExchange;

        {
            lock_guard LockGuardObject1{ SimulationSpaceDataForThreads[CurrentParallelTaskPos.PosX][CurrentParallelTaskPos.PosY][CurrentParallelTaskPos.PosZ]->MainExchangeParticlesMutexObject };

            ParticlesToExchange = GatherParticlesToExchangeBetweenThreads(1, CurrentParallelTaskPos.PosX, CurrentParallelTaskPos.PosY, CurrentParallelTaskPos.PosZ, ExchangedParticleCounter, StateOfSimulationSpaceDivisionForThreads, PrintInfo);
        }

        FOR_EACH_THREAD_IN_XYZ
            if (ParticlesToExchange[ThreadXIndex][ThreadYIndex][ThreadZIndex].Particles.empty() == false)
            {
                lock_guard LockGuardObject2{ SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->MainExchangeParticlesMutexObject };

                auto ParticleIterLocalInside = ParticlesToExchange[ThreadXIndex][ThreadYIndex][ThreadZIndex].Particles.begin();
                while (ParticleIterLocalInside != ParticlesToExchange[ThreadXIndex][ThreadYIndex][ThreadZIndex].Particles.end())
                    SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads.insert(ParticlesToExchange[ThreadXIndex][ThreadYIndex][ThreadZIndex].Particles.extract(ParticleIterLocalInside++));
            }

        const auto stop_time = chrono::high_resolution_clock::now();

        PrintDataAboutParticlesExchange(PrintInfo, start_time, stop_time, ExchangedParticleCounter, StateOfSimulationSpaceDivisionForThreads);
    }
    CATCH("exchanging particles between threads")
}

void CellEngineSimulationParallelTasksExecutionManager::GatherParticlesFromThreads()
{
    try
    {
        GetParticles().clear();
        FOR_EACH_THREAD_IN_XYZ
            for (const auto& ParticleObject : SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ParticlesForThreads)
                GetParticles().insert(ParticleObject);
    }
    CATCH("gathering cancelled from threads")
}

void CellEngineSimulationParallelTasksExecutionManager::GatherCancelledParticlesIndexesFromThreads()
{
    try
    {
        CancelledParticlesIndexes.clear();

        FOR_EACH_THREAD_IN_XYZ
        {
            for (const auto& CancelledParticleUniqueId : SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->CancelledParticlesIndexes)
                CancelledParticlesIndexes.insert(CancelledParticleUniqueId);

            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->CancelledParticlesIndexes.clear();
        }

        LoggersManagerObject.Log(STREAM("NUMBER OF CANCELLED PARTICLES IN CANCELLED REACTIONS = " << CancelledParticlesIndexes.size()));
    }
    CATCH("gathering particles from threads")
}

void CellEngineSimulationParallelTasksExecutionManager::GatherParticlesFromThreadsToParticlesInMainThread()
{
    try
    {
        const auto start_time = chrono::high_resolution_clock::now();

        sleep(1);
        {
            GatherParticlesFromThreads();

            GatherCancelledParticlesIndexesFromThreads();
        }

        const auto stop_time = chrono::high_resolution_clock::now();

        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, "Gathering particles from threads to main thread has taken time = ","Execution in threads")));
    }
    CATCH("gathering particles from threads to particles in main thread")
}

void CellEngineSimulationParallelTasksExecutionManager::SychronizeSimulationExecutedInThreads(barrier<>* SyncPoint, const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData)
{
    try
    {
        switch (CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInThreads)
        {
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByOneGlobalBarrier : SyncPoint->arrive_and_wait(); break;
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByLocalBarriersOnWallsBetweenThreads : SyncPoint->arrive_and_wait(); break;
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByConditionalVariableWithTwoMutexes : SyncPoint->arrive_and_wait(); break;
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByConditionalVariableWithOneMutex : SyncPoint->arrive_and_wait(); break;
            default : break;
        };
    }
    CATCH("synchronize simulation executed in threads")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInThreadsInFullAtomSimulationSpace(barrier<>* SyncPoint, const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam) const
{
    try
    {
        switch (CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInThreads)
        {
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByOneGlobalBarrier : ExchangeParticlesBetweenThreadsOneGlobalBarrier(SyncPoint, CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam); break;
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByLocalBarriersOnWallsBetweenThreads : ExchangeParticlesBetweenThreadsLocalBarrier(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam); break;
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByConditionalVariableWithTwoMutexes : ExchangeParticlesBetweenThreadsConditionalVariableTwoMutexes(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam); break;
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByConditionalVariableWithOneMutex : ExchangeParticlesBetweenThreadsConditionalVariableOneMutex(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam); break;
            default : break;
        }
    }
    CATCH("exchange particles and synchronize simulation executed in threads")
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateOneStepOfSimulationForWholeCellSpaceInOneThreadInVoxelSimulationSpace(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const UnsignedInt ThreadXIndex, const UnsignedInt ThreadYIndex, const UnsignedInt ThreadZIndex, const bool StateOfSimulationSpaceDivisionForThreads, const UnsignedInt Step2)
{
    try
    {
        DEBUG_LOG_DIFFUSION_OR_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("STEP INSIDE = " << Step2 << " ThreadX = " << ThreadXIndex << " ThreadX = " << ThreadYIndex << " ThreadX = " << ThreadZIndex));)

        SimulationSpaceSectorBounds SimulationSpaceSectorBoundsObject;

        SimulationSpaceSectorBoundsObject.SetParametersForParallelExecutionSectors({ .PosX = static_cast<SignedInt>(ThreadXIndex), .PosY = static_cast<SignedInt>(ThreadYIndex), .PosZ = static_cast<SignedInt>(ThreadZIndex) }, CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfZInOneParallelTasksInSimulationSpace);


        if (StateOfSimulationSpaceDivisionForThreads == true)
            SimulationSpaceSectorBoundsObject.AddToStartParameters(CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace / 2, CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace / 2, CellEngineConfigDataObject.SizeOfZInOneParallelTasksInSimulationSpace / 2);

        for (UnsignedInt ParticleSectorXIndex = SimulationSpaceSectorBoundsObject.StartXPos; ParticleSectorXIndex < SimulationSpaceSectorBoundsObject.EndXPos; ParticleSectorXIndex += CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace)
            for (UnsignedInt ParticleSectorYIndex = SimulationSpaceSectorBoundsObject.StartYPos; ParticleSectorYIndex < SimulationSpaceSectorBoundsObject.EndYPos; ParticleSectorYIndex += CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace)
                for (UnsignedInt ParticleSectorZIndex = SimulationSpaceSectorBoundsObject.StartZPos; ParticleSectorZIndex < SimulationSpaceSectorBoundsObject.EndZPos; ParticleSectorZIndex += CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace)
                {
                    DEBUG_LOG_DIFFUSION_OR_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("XStart = " << SimulationSpaceSectorBoundsObject.StartXPos << " YStart = " << SimulationSpaceSectorBoundsObject.StartYPos << " ZStart = " << SimulationSpaceSectorBoundsObject.StartZPos << " XEnd = " << SimulationSpaceSectorBoundsObject.EndXPos << " YEnd = " << SimulationSpaceSectorBoundsObject.EndYPos << " ZEnd = " << SimulationSpaceSectorBoundsObject.EndZPos << " ParticleSectorXIndex  = " << ParticleSectorXIndex  << " ParticleSectorYIndex  = " << ParticleSectorYIndex  << " ParticleSectorZIndex  = " << ParticleSectorZIndex));)

                    if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion, CellEngineConfigData::TypesOfSimulation::OnlyDiffusion }))
                        GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInThreads(CurrentThreadLocalSimulationSpaceData, true, ParticleSectorXIndex, ParticleSectorYIndex, ParticleSectorZIndex, SimulationSpaceSectorBoundsObject.StartXPos, SimulationSpaceSectorBoundsObject.StartYPos, SimulationSpaceSectorBoundsObject.StartZPos, CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace);
                    if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion }))
                        GenerateOneRandomReactionForSelectedSpace(ParticleSectorXIndex, ParticleSectorYIndex, ParticleSectorZIndex, CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace, false);
                    if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::OnlyReactions }))
                        GenerateOneRandomReactionForSelectedSpace(ParticleSectorXIndex, ParticleSectorYIndex, ParticleSectorZIndex, CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace, true);
                }
    }
    CATCH("")
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateOneStepOfSimulationForWholeCellSpaceInOneThreadInFullAtomSimulationSpace(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const UnsignedInt ThreadXIndex, const UnsignedInt ThreadYIndex, const UnsignedInt ThreadZIndex, const UnsignedInt NumberOfStepsInside, const UnsignedInt StepOutside, barrier<>* SyncPoint, const UnsignedInt Step2)
{
    try
    {
        CurrentThreadLocalSimulationSpaceData->CurrentDiffusionStepStamp = FirstDiffusionStepStampOfCurrentRun + (StepOutside - 1) * NumberOfStepsInside + (Step2 - 1);

        DEBUG_LOG_DIFFUSION_OR_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("STEP INSIDE = " << Step2 << " ThreadX = " << ThreadXIndex << " ThreadX = " << ThreadYIndex << " ThreadX = " << ThreadZIndex));)

        if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion, CellEngineConfigData::TypesOfSimulation::OnlyReactions }))
        {
            FOR_RANGE_OF_SECTORS_IN_XYZ_ONLY(CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask)
            {
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("XStart = " << ThreadXIndex * CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace << " YStart = " << ThreadYIndex * CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace << " ZStart = " << (ThreadZIndex) * CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace << " XEnd = " << (ThreadXIndex + 1) * CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace << " YEnd = " << (ThreadZIndex + 1)  * CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace << " ZEnd = " << (ThreadZIndex + 1) * CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace << " PosX = " << ParticleSectorXIndex << " PosY = " << ParticleSectorYIndex << " PosZ = " << ParticleSectorZIndex));)

                GenerateOneRandomReactionForSelectedSpace(ParticleSectorXIndex, ParticleSectorYIndex, ParticleSectorZIndex, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, false);
            }

            SychronizeSimulationExecutedInThreads(SyncPoint, CurrentThreadLocalSimulationSpaceData);
        }

        if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion, CellEngineConfigData::TypesOfSimulation::OnlyDiffusion }))
        {
            FOR_RANGE_OF_SECTORS_IN_XYZ_ONLY(CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask)
            {
                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("RANGE1 -> START = (" << ThreadXIndex * CellEngineConfigDataObject.NumberOfXSectorsInOneThreadInSimulation * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterX << "," <<  ThreadYIndex * CellEngineConfigDataObject.NumberOfYSectorsInOneThreadInSimulation * CellEngineConfigDataObject.SizeOfYInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterY << "," <<  (ThreadZIndex) * CellEngineConfigDataObject.NumberOfZSectorsInOneThreadInSimulation * CellEngineConfigDataObject.SizeOfZInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterZ << ") END = (" <<  (ThreadXIndex + 1) * CellEngineConfigDataObject.NumberOfXSectorsInOneThreadInSimulation * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterX << "," << (ThreadYIndex + 1) * CellEngineConfigDataObject.NumberOfYSectorsInOneThreadInSimulation * CellEngineConfigDataObject.SizeOfYInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterY << "," << (ThreadZIndex + 1) * CellEngineConfigDataObject.NumberOfZSectorsInOneThreadInSimulation * CellEngineConfigDataObject.SizeOfZInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterZ << ") PosX = " << ParticleSectorXIndex << " PosY = " << ParticleSectorYIndex << " PosZ = " << ParticleSectorZIndex));)
                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("RANGE2 -> START = (" << CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.StartXPos * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterX << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.StartYPos * CellEngineConfigDataObject.SizeOfYInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterY << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.StartZPos * CellEngineConfigDataObject.SizeOfYInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterZ << ") END = (" << SimulationSpaceSectorsRangesForCurrentParallelTask.EndXPos * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterX << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.EndYPos * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterY << "," << SimulationSpaceSectorsRangesForCurrentParallelTask.EndZPos * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace - CellEngineConfigDataObject.ShiftCenterZ << ") PosX = " << ParticleSectorXIndex << " PosY = " << ParticleSectorYIndex << " PosZ = " << ParticleSectorZIndex));)
                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("RANGE3 -> START = (" << CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.StartXPos << "," << CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.StartYPos << "," << CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.StartZPos << ") END = (" << CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.EndXPos << "," << CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.EndYPos << "," << CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.EndZPos << ") PosX = " << ParticleSectorXIndex << " PosY = " << ParticleSectorYIndex << " PosZ = " << ParticleSectorZIndex));)
                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("RANGE4 -> XStart = " << ThreadXIndex * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace << " YStart = " << ThreadYIndex * CellEngineConfigDataObject.SizeOfYInOneSectorInOneThreadInSimulationSpace << " ZStart = " << (ThreadZIndex) * CellEngineConfigDataObject.SizeOfZInOneSectorInOneThreadInSimulationSpace << " XEnd = " << (ThreadXIndex + 1) * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace << " YEnd = " << (ThreadYIndex + 1) * CellEngineConfigDataObject.SizeOfYInOneSectorInOneThreadInSimulationSpace << " ZEnd = " << (ThreadZIndex + 1) * CellEngineConfigDataObject.SizeOfXInOneSectorInOneThreadInSimulationSpace << " PosX = " << ParticleSectorXIndex << " PosY = " << ParticleSectorYIndex << " PosZ = " << ParticleSectorZIndex));)

                GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInThreads(CurrentThreadLocalSimulationSpaceData, true, ParticleSectorXIndex, ParticleSectorYIndex, ParticleSectorZIndex, CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.StartXPos * CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterX, CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.StartYPos * CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterY, CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.StartZPos * CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterZ, CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.EndXPos * CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterX, CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.EndYPos * CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterY, CurrentThreadLocalSimulationSpaceData->SimulationSpaceSectorsRangesForCurrentParallelTask.EndZPos * CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterZ);
            }

            SychronizeSimulationExecutedInThreads(SyncPoint, CurrentThreadLocalSimulationSpaceData);
        }
    }
    CATCH("")
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateOneStepOfSimulationForWholeCellSpaceInOneThread(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const UnsignedInt NumberOfStepsInside, const UnsignedInt StepOutside, const UnsignedInt ThreadXIndex, const UnsignedInt ThreadYIndex, const UnsignedInt ThreadZIndex, const bool StateOfSimulationSpaceDivisionForThreads, barrier<>* SyncPoint)
{
    try
    {
        if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
            for (UnsignedInt Step2 = 1; Step2 <= NumberOfStepsInside; Step2++)
                GenerateOneStepOfSimulationForWholeCellSpaceInOneThreadInVoxelSimulationSpace(CurrentThreadLocalSimulationSpaceData, ThreadXIndex, ThreadYIndex, ThreadZIndex, StateOfSimulationSpaceDivisionForThreads, Step2);
        else
        if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
            for (UnsignedInt Step2 = 1; Step2 <= NumberOfStepsInside; Step2++)
                GenerateOneStepOfSimulationForWholeCellSpaceInOneThreadInFullAtomSimulationSpace(CurrentThreadLocalSimulationSpaceData, ThreadXIndex, ThreadYIndex, ThreadZIndex, NumberOfStepsInside, StepOutside, SyncPoint, Step2);
    }
    CATCH("generating n steps simulation for whole cell space in threads")
}

static inline UnsignedInt StepToChangeSimulationSpaceDivisionForThreads(const UnsignedInt StepOutside, const bool StateOfSimulationSpaceDivisionForThreads)
{
    return ((StepOutside % CellEngineConfigDataObject.StepToChangeSpaceDivisionForThreads == 0) ? !StateOfSimulationSpaceDivisionForThreads : StateOfSimulationSpaceDivisionForThreads);
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateNStepsOfSimulationForWholeCellSpaceInOneThread(barrier<>* SyncPoint, bool* StateOfSimulationSpaceDivisionForThreads, const UnsignedInt NumberOfStepsOutside, const UnsignedInt NumberOfStepsInside, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam, const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, latch* AllThreadsReady)
{
    try
    {
        CellEngineThreadPinning::BindCurrentThreadToCPU(CPUsForThreads[(CurrentThreadIndexParam - 1) % CPUsForThreads.size()]);

        AllThreadsReady->count_down();
        StartGatesForThreads[CurrentThreadIndexParam - 1].acquire();

        for (UnsignedInt StepOutside = 1; StepOutside <= NumberOfStepsOutside; StepOutside++)
        {
            CurrentThreadLocalSimulationSpaceData->GenerateOneStepOfSimulationForWholeCellSpaceInOneThread(CurrentThreadLocalSimulationSpaceData, NumberOfStepsInside, StepOutside, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam, *StateOfSimulationSpaceDivisionForThreads, SyncPoint);

            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
                ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInThreadsInVoxelSimulationSpace(SyncPoint, StateOfSimulationSpaceDivisionForThreads, CurrentThreadIndexParam, CurrentThreadLocalSimulationSpaceData, StepOutside);
            else
                ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInThreadsInFullAtomSimulationSpace(SyncPoint, CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam);
        }
    }
    CATCH("generating n steps of simulation for whole cell space in one thread")
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateNStepsOfSimulationForWholeCellSpaceInThreads(const UnsignedInt NumberOfStepsOutside, const UnsignedInt NumberOfStepsInside)
{
    try
    {
        CPUsForThreads = CellEngineThreadPinning::GetCPUsForThreads();

        CellEngineConfigDataObject.MultiThreaded = true;

        SetZeroForAllParallelExecutionVariables();

        bool StateOfSimulationSpaceDivisionForThreads = false;

        std::barrier SyncPoint(CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation * CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation * CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation);

        vector<vector<vector<jthread*>>> Threads(CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation, vector<vector<jthread*>>(CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation, vector<jthread*>(CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation)));

        const UnsignedInt NumberOfAllParticlesBeforeSimulation = CellEngineDataFileObjectPointer->GetNumberOfAllParticles();
        LoggersManagerObject.Log(STREAM(""));
        LoggersManagerObject.Log(STREAM(""));
        LoggersManagerObject.Log(STREAM("NUMBER OF ALL PARTICLES BEFORE SIMULATION = " << NumberOfAllParticlesBeforeSimulation));
        LoggersManagerObject.Log(STREAM("START SIMULATION IN THREADS"));

        CellEngineUseful::SwitchOffLogs();

        std::latch AllThreadsReady{ static_cast<ptrdiff_t>(CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation * CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation * CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation) };

        StartGatesForThreads.clear();
        FOR_EACH_THREAD_IN_XYZ
            StartGatesForThreads.emplace_back(0);

        ThreadIdType ThreadIndex = 1;
        FOR_EACH_THREAD_IN_XYZ
        {
            Threads[ThreadXIndex][ThreadYIndex][ThreadZIndex] = new jthread(&CellEngineSimulationParallelTasksExecutionManager::GenerateNStepsOfSimulationForWholeCellSpaceInOneThread, this, &SyncPoint, &StateOfSimulationSpaceDivisionForThreads, NumberOfStepsOutside, NumberOfStepsInside, ThreadIndex, ThreadXIndex, ThreadYIndex, ThreadZIndex, SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex], &AllThreadsReady);
            ThreadIndex++;
        }

        AllThreadsReady.wait();

        const auto start_time = chrono::high_resolution_clock::now();
        const auto StartTime = std::chrono::steady_clock::now();

        ThreadIndex = 0;
        FOR_EACH_THREAD_IN_XYZ
        {
            StartGatesForThreads[ThreadIndex].release();
            ThreadIndex++;
        }

        FOR_EACH_THREAD_IN_XYZ
            Threads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->join();

        const auto StopTime = std::chrono::steady_clock::now();
        const auto stop_time = chrono::high_resolution_clock::now();

        FirstDiffusionStepStampOfCurrentRun += NumberOfStepsOutside * NumberOfStepsInside;

        FOR_EACH_THREAD_IN_XYZ
            delete Threads[ThreadXIndex][ThreadYIndex][ThreadZIndex];

        CellEngineUseful::SwitchOnLogs();

        const string ResultText = "Execution in threads for steps outside = " + to_string(NumberOfStepsOutside) + " and steps inside = " + to_string(NumberOfStepsInside) + " has taken time: ";
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, ResultText.c_str(),"Execution in threads")));
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(StartTime, StopTime, ResultText.c_str(),"Execution in threads")));

        const UnsignedInt NumberOfAllParticlesAfterSimulation = CellEngineDataFileObjectPointer->GetNumberOfAllParticles();
        LoggersManagerObject.Log(STREAM("END SIMULATION IN THREADS"));
        LoggersManagerObject.Log(STREAM("NUMBER OF ALL PARTICLES AFTER SIMULATION = " << NumberOfAllParticlesAfterSimulation));
        LoggersManagerObject.Log(STREAM("DIFFERENCE OF ALL PARTICLES BEFORE AND AFTER SIMULATION = " << NumberOfAllParticlesAfterSimulation - NumberOfAllParticlesBeforeSimulation));

        GatherAllParallelExecutionVariables();
    }
    CATCH("generating n steps simulation for whole cell space in threads")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInThreadsInVoxelSimulationSpace(barrier<>* SyncPoint, bool* StateOfSimulationSpaceDivisionForThreads, const ThreadIdType CurrentThreadIndexParam, const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const UnsignedInt StepOutside) const
{
    try
    {
        SyncPoint->arrive_and_wait();

        if (CellEngineConfigDataObject.TypeOfExchangeOfParticlesBetweenThreads == CellEngineConfigData::TypesOfExchangeOfParticlesBetweenThreads::ParallelInsert || CellEngineConfigDataObject.TypeOfExchangeOfParticlesBetweenThreads == CellEngineConfigData::TypesOfExchangeOfParticlesBetweenThreads::ParallelExtract)
        {
            if (CellEngineConfigDataObject.TypeOfExchangeOfParticlesBetweenThreads == CellEngineConfigData::TypesOfExchangeOfParticlesBetweenThreads::ParallelInsert)
                CurrentThreadLocalSimulationSpaceData->ExchangeParticlesBetweenThreadsParallelInsert(StepOutside, *StateOfSimulationSpaceDivisionForThreads, false);
            if (CellEngineConfigDataObject.TypeOfExchangeOfParticlesBetweenThreads == CellEngineConfigData::TypesOfExchangeOfParticlesBetweenThreads::ParallelExtract)
                CurrentThreadLocalSimulationSpaceData->ExchangeParticlesBetweenThreadsParallelExtract(StepOutside, *StateOfSimulationSpaceDivisionForThreads, false);

            SyncPoint->arrive_and_wait();

            if (CurrentThreadIndexParam == 1)
                *StateOfSimulationSpaceDivisionForThreads = StepToChangeSimulationSpaceDivisionForThreads(StepOutside, *StateOfSimulationSpaceDivisionForThreads);
        }
        else
            if (CellEngineConfigDataObject.TypeOfExchangeOfParticlesBetweenThreads == CellEngineConfigData::TypesOfExchangeOfParticlesBetweenThreads::InMainThread && CurrentThreadIndexParam == 1)
            {
                ExchangeParticlesBetweenThreads(StepOutside, *StateOfSimulationSpaceDivisionForThreads, false);

                *StateOfSimulationSpaceDivisionForThreads = StepToChangeSimulationSpaceDivisionForThreads(StepOutside, *StateOfSimulationSpaceDivisionForThreads);
            }

        SyncPoint->arrive_and_wait();
    }
    CATCH("")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsByBarrierPhase1(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam) const
{
    try
    {
        #ifdef SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION
        LoggersManagerObject.Log(STREAM("NumberOfActiveNeighbors = " << NumberOfActiveNeighbors));

        int Counter = 0;
        for (const auto& ReceivedParticlesToInsert : CurrentThreadLocalSimulationSpaceData->VectorOfParticlesToSendToNeighborParallelTasks)
            if (ReceivedParticlesToInsert.empty() == false)
                Counter++;

        LoggersManagerObject.Log(STREAM("NUMBER OF NEIGHBORS THAT SENT PARTCILES TO ACTUAL THREAD = " << Counter << " ACTUAL THREAD = " << CurrentThreadLocalSimulationSpaceData->CurrentParallelTaskIndex));
        #endif

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
            if (CurrentThreadLocalSimulationSpaceData->NeighborParallelTasksIndexes[NeighborProcessIndex] != -1)
            {
                #if defined(NEIGHBOR_PARALLEL_TASKS_POSITIONS) && defined(SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION)
                const auto [ThreadPosX, ThreadPosY, ThreadPosZ] = CurrentThreadLocalSimulationSpaceData->NeighborParallelTasksPositions[NeighborProcessIndex];
                DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("LocalNeighborThreadsIndexes = " << ThreadPosX << " , " << ThreadPosY << " , " << ThreadPosZ << " CurrentThreadIndex = [" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << "]"));)
                #endif

                if (CurrentThreadLocalSimulationSpaceData->VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].empty() == false)
                {
                    const auto& ReceivedParticlesToInsert = CurrentThreadLocalSimulationSpaceData->VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex];

                    DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("WANT SENDING CONFIRMATION TO NEIGHBOR = " << ReceivedParticlesToInsert[0].SenderParallelTaskIndex << " " << ReceivedParticlesToInsert[0].ReceiverParallelTaskIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << ")"));)

                    #if defined(NEIGHBOR_PARALLEL_TASKS_POSITIONS) && defined(SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION)
                    LoggersManagerObject.LogUnconditional(STREAM("WANT SENDING CONFIRMATION TO NEIGHBOR = (" << ThreadPosX << " " << ThreadPosY << " " << ThreadPosZ << ") SIZE = " << ReceivedParticlesToInsert.size()));
                    #endif

                    for (const auto& ReceivedParticleUniqueIdToInsert : ReceivedParticlesToInsert)
                        if (ReceivedParticleUniqueIdToInsert.ParticleUniqueId != 0)
                        {
                            DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("PARTCLE_KIND_ID TO CHECK = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId));)

                            CurrentThreadLocalSimulationSpaceData->SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.X), .PosY = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.Y), .PosZ = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.Z) });

                            if (CurrentThreadLocalSimulationSpaceData->CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMultiThreadedDiffusion(ReceivedParticleUniqueIdToInsert, ReceivedParticleUniqueIdToInsert.ParticleObject) == true)
                            {
                                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("SENDING CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ")(" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadIndexParam << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)

                                auto& ParticleObject = CurrentThreadLocalSimulationSpaceData->GetParticleFromUniqueId(ReceivedParticleUniqueIdToInsert.ParticleUniqueId);
                                ParticleObject.SetCenterCoordinates(ParticleObject.Center.X + ReceivedParticleUniqueIdToInsert.Vector.X, ParticleObject.Center.Y + ReceivedParticleUniqueIdToInsert.Vector.Y, ParticleObject.Center.Z + ReceivedParticleUniqueIdToInsert.Vector.Z);
                                CellEngineUseful::MoveAllAtomsInParticleAtomsListByVector(ParticleObject, ReceivedParticleUniqueIdToInsert.Vector.X, ReceivedParticleUniqueIdToInsert.Vector.Y, ReceivedParticleUniqueIdToInsert.Vector.Z);

                                bool FoundNeighbor = false;
                                UnsignedInt LocalNeighborProcessIndex = 0;
                                for (LocalNeighborProcessIndex = 0; LocalNeighborProcessIndex < NumberOfAllNeighbors; LocalNeighborProcessIndex++)
                                    if (SimulationSpaceDataForThreads[ReceivedParticleUniqueIdToInsert.SenderParallelTaskPos.PosX][ReceivedParticleUniqueIdToInsert.SenderParallelTaskPos.PosY][ReceivedParticleUniqueIdToInsert.SenderParallelTaskPos.PosZ]->NeighborParallelTasksIndexes[LocalNeighborProcessIndex] == CurrentThreadLocalSimulationSpaceData->CurrentParallelTaskIndex)
                                    {
                                        FoundNeighbor = true;
                                        break;
                                    }

                                if (FoundNeighbor == true)
                                {
                                    DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("EXPORT CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ") (" << ReceivedParticleUniqueIdToInsert.Vector.X << "," << ReceivedParticleUniqueIdToInsert.Vector.Y << "," << ReceivedParticleUniqueIdToInsert.Vector.Z << ") P = (" << ParticleObject.Center.X << ", " << ParticleObject.Center.Y << ", " << ParticleObject.Center.Z << ") PSHIFT = (" << ParticleObject.Center.X + ReceivedParticleUniqueIdToInsert.Vector.X << ", " << ParticleObject.Center.Y + ReceivedParticleUniqueIdToInsert.Vector.Y << ", " << ParticleObject.Center.Z + ReceivedParticleUniqueIdToInsert.Vector.Z << ")" << " (" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadIndexParam << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)

                                    SimulationSpaceDataForThreads[ReceivedParticleUniqueIdToInsert.SenderParallelTaskPos.PosX][ReceivedParticleUniqueIdToInsert.SenderParallelTaskPos.PosY][ReceivedParticleUniqueIdToInsert.SenderParallelTaskPos.PosZ]->ConfirmationOfParticlesToRemoveToSent[LocalNeighborProcessIndex].emplace_back(ConfirmationOfParticlesToRemoveToSentStruct{ .ParticleUniqueId = ReceivedParticleUniqueIdToInsert.ParticleUniqueId, .SenderSectorPos = { .X = ReceivedParticleUniqueIdToInsert.SenderSectorPos.X, .Y = ReceivedParticleUniqueIdToInsert.SenderSectorPos.Y, .Z = ReceivedParticleUniqueIdToInsert.SenderSectorPos.Z }});

                                    CurrentThreadLocalSimulationSpaceData->NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask++;
                                }
                                #ifdef SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION
                                else
                                {
                                    LoggersManagerObject.LogUnconditional(STREAM("ERROR SENDING CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ")(" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentParallelTaskIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentParallelTaskPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentParallelTaskPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentParallelTaskPos.PosZ << ")["  << CurrentThreadIndexParam << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));
                                }
                                #endif
                            }
                            else
                            {
                                CurrentThreadLocalSimulationSpaceData->NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask++;

                                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("NOT SENDING CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ")(" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadIndexParam << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)
                                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("PARTCLE_INDEX TO NOT SEND CONFIRMATION = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId));)
                            }
                        }

                    CurrentThreadLocalSimulationSpaceData->VectorOfParticlesToSendToNeighborParallelTasks[NeighborProcessIndex].clear();
                }
            }
    }
    CATCH("exchange particles between threads ver 2")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsByBarrierPhase2(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData)
{
    try
    {
        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
            if (CurrentThreadLocalSimulationSpaceData->NeighborParallelTasksIndexes[NeighborProcessIndex] != -1)
            {
                for (const auto& [ParticleUniqueId, SenderSectorPos] : CurrentThreadLocalSimulationSpaceData->ConfirmationOfParticlesToRemoveToSent[NeighborProcessIndex])
                {
                    CurrentThreadLocalSimulationSpaceData->SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(SenderSectorPos.X), .PosY = static_cast<SignedInt>(SenderSectorPos.Y), .PosZ = static_cast<SignedInt>(SenderSectorPos.Z) });

                    CurrentThreadLocalSimulationSpaceData->RemoveParticle(ParticleUniqueId, true, false, true);

                    CurrentThreadLocalSimulationSpaceData->NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask++;

                    DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("PARTCLE_INDEX TO REMOVE THIS PARTCILE = " << ParticleUniqueId << " (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")"));)
                }

                CurrentThreadLocalSimulationSpaceData->ConfirmationOfParticlesToRemoveToSent[NeighborProcessIndex].clear();
            }
    }
    CATCH("exchange particles threads processes group 3")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsOneGlobalBarrier(barrier<>* SyncPoint, const std::shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam) const
{
    try
    {
        ExchangeParticlesBetweenThreadsByBarrierPhase1(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam);

        SyncPoint->arrive_and_wait();

        ExchangeParticlesBetweenThreadsByBarrierPhase2(CurrentThreadLocalSimulationSpaceData);

        SyncPoint->arrive_and_wait();
    }
    CATCH("exchange particles between threads")
}

void CellEngineSimulationParallelTasksExecutionManager::SynchronizeWithNeighborByLocalBarrier(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData) const
{
    try
    {
        std::array<std::optional<std::barrier<>::arrival_token>, 6> Tokens;

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
        {
            const SignedInt WallIndex = CurrentThreadLocalSimulationSpaceData->TwoThreadsWallSychronizationBarriersIndexes[NeighborProcessIndex];
            if (WallIndex >= 0)
                Tokens[NeighborProcessIndex] = TwoThreadsWallSychronizationBarriers[WallIndex]->arrive();
        }

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
            if (Tokens[NeighborProcessIndex].has_value() == true)
            {
                const SignedInt WallIndex = CurrentThreadLocalSimulationSpaceData->TwoThreadsWallSychronizationBarriersIndexes[NeighborProcessIndex];
                TwoThreadsWallSychronizationBarriers[WallIndex]->wait(std::move(*Tokens[NeighborProcessIndex]));
            }
    }
    CATCH("synchronizing with neighbor by local barrier")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsLocalBarrier(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam) const
{
    try
    {
        ExchangeParticlesBetweenThreadsByBarrierPhase1(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam);

        SynchronizeWithNeighborByLocalBarrier(CurrentThreadLocalSimulationSpaceData);

        ExchangeParticlesBetweenThreadsByBarrierPhase2(CurrentThreadLocalSimulationSpaceData);

        SynchronizeWithNeighborByLocalBarrier(CurrentThreadLocalSimulationSpaceData);
    }
    CATCH("exchange particles between threads")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsGroup1ConditionalVariableTwoMutexes(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData) const
{
    try
    {
        const UnsignedInt SlotIndex = CurrentThreadLocalSimulationSpaceData->ParallelTaskGroupNumber;

        const ParallelTaskPosType& ThisThreadPos = CurrentThreadLocalSimulationSpaceData->CurrentParallelTaskPos;

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
        {
            const SignedInt WallIndex = CurrentThreadLocalSimulationSpaceData->TwoThreadsWallSychronizationBarriersIndexes[NeighborProcessIndex];

            if (WallIndex < 0)
                continue;

            WallChannel& Wall = *TwoThreadsWallChannels[WallIndex];

            auto& ParticlesSentToNeighbor = SimulationSpaceDataForThreads[ThisThreadPos.PosX + NeighborOffsetX[NeighborProcessIndex]][ThisThreadPos.PosY + NeighborOffsetY[NeighborProcessIndex]][ThisThreadPos.PosZ + NeighborOffsetZ[NeighborProcessIndex]]->VectorOfParticlesToSendToNeighborParallelTasks[(NeighborProcessIndex + NumberOfAllNeighbors / 2) % NumberOfAllNeighbors];

            {
                unique_lock<mutex> LockGuardScopedLock1(Wall.MutexNumber1, std::defer_lock);
                unique_lock<mutex> LockGuardScopedLock2(Wall.MutexNumber2, std::defer_lock);
                lock(LockGuardScopedLock1, LockGuardScopedLock2);

                Wall.Proposals[SlotIndex] = std::move(ParticlesSentToNeighbor);
                Wall.ProposalsReady[SlotIndex] = true;
            }

            ParticlesSentToNeighbor.clear();

            Wall.ProposalConditionalVariable.notify_all();
        }

        vector<ConfirmationOfParticlesToRemoveToSentStruct> ReceivedConfirmationOfParticlesToRemove;

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
        {
            const SignedInt WallIndex = CurrentThreadLocalSimulationSpaceData->TwoThreadsWallSychronizationBarriersIndexes[NeighborProcessIndex];

            if (WallIndex < 0)
                continue;

            WallChannel& Wall = *TwoThreadsWallChannels[WallIndex];
            unique_lock<mutex> LockGuardScopedLock2(Wall.MutexNumber2);

            Wall.VerdictConditionalVariable.wait(LockGuardScopedLock2, [&] { return Wall.VerdictsReady[SlotIndex]; });

            for (const auto& ConfirmationOfParticlesToRemoveToSentObject : Wall.Verdicts[SlotIndex])
                ReceivedConfirmationOfParticlesToRemove.emplace_back(ConfirmationOfParticlesToRemoveToSentObject);

            Wall.Verdicts[SlotIndex].clear();
            Wall.VerdictsReady[SlotIndex] = false;
        }

        for (const auto& [ParticleUniqueId, SenderSectorPos] : ReceivedConfirmationOfParticlesToRemove)
        {
            CurrentThreadLocalSimulationSpaceData->SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(SenderSectorPos.X), .PosY = static_cast<SignedInt>(SenderSectorPos.Y), .PosZ = static_cast<SignedInt>(SenderSectorPos.Z) });

            CurrentThreadLocalSimulationSpaceData->RemoveParticle(ParticleUniqueId, true, false, true);

            CurrentThreadLocalSimulationSpaceData->NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask++;

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("PARTCLE_INDEX TO REMOVE THIS PARTCILE = " << ParticleUniqueId << " (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")"));)
        }
    }
    CATCH("exchange particles threads processes")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsGroup2ConditionalVariableTwoMutexes(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam) const
{
    try
    {
        const UnsignedInt SlotIndex = 1 - CurrentThreadLocalSimulationSpaceData->ParallelTaskGroupNumber;

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
        {
            const SignedInt WallIndex = CurrentThreadLocalSimulationSpaceData->TwoThreadsWallSychronizationBarriersIndexes[NeighborProcessIndex];
            if (WallIndex < 0)
                continue;

            WallChannel& Wall = *TwoThreadsWallChannels[WallIndex];

            std::vector<ParticleSenderStructForParallelMultiTaskingExecution> ReceivedParticlesToInsert;
            {
                unique_lock<mutex> LockGuardScopedLock1(Wall.MutexNumber1);
                Wall.ProposalConditionalVariable.wait(LockGuardScopedLock1, [&] { return Wall.ProposalsReady[SlotIndex]; });

                ReceivedParticlesToInsert = std::move(Wall.Proposals[SlotIndex]);
                Wall.Proposals[SlotIndex].clear();
                Wall.ProposalsReady[SlotIndex] = false;
            }

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("SENDING CONFIRMATION TO Neighbor = " << ReceivedParticlesToInsert[0].SenderParallelTaskIndex << " " << MPIProcessDataObject.CurrentMPIProcessIndex));)

            std::vector<ConfirmationOfParticlesToRemoveToSentStruct> ConfirmationOfParticlesToRemoveToSent;

            try
            {
                for (const auto& ReceivedParticleUniqueIdToInsert : ReceivedParticlesToInsert)
                    if (ReceivedParticleUniqueIdToInsert.ParticleUniqueId != 0)
                    {
                        DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("PARTCLE_KIND_ID TO CHECK = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId));)

                        CurrentThreadLocalSimulationSpaceData->SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.X), .PosY = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.Y), .PosZ = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.Z) });

                        if (CurrentThreadLocalSimulationSpaceData->CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMultiThreadedDiffusion(ReceivedParticleUniqueIdToInsert, ReceivedParticleUniqueIdToInsert.ParticleObject) == true)
                        {
                            DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("SENDING CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ")(" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)

                            auto& ParticleObject = CurrentThreadLocalSimulationSpaceData->GetParticleFromUniqueId(ReceivedParticleUniqueIdToInsert.ParticleUniqueId);
                            ParticleObject.SetCenterCoordinates(ParticleObject.Center.X + ReceivedParticleUniqueIdToInsert.Vector.X, ParticleObject.Center.Y + ReceivedParticleUniqueIdToInsert.Vector.Y, ParticleObject.Center.Z + ReceivedParticleUniqueIdToInsert.Vector.Z);
                            CellEngineUseful::MoveAllAtomsInParticleAtomsListByVector(ParticleObject, ReceivedParticleUniqueIdToInsert.Vector.X, ReceivedParticleUniqueIdToInsert.Vector.Y, ReceivedParticleUniqueIdToInsert.Vector.Z);

                            ConfirmationOfParticlesToRemoveToSent.emplace_back(ConfirmationOfParticlesToRemoveToSentStruct{ .ParticleUniqueId = ReceivedParticleUniqueIdToInsert.ParticleUniqueId, .SenderSectorPos = { .X = ReceivedParticleUniqueIdToInsert.SenderSectorPos.X, .Y = ReceivedParticleUniqueIdToInsert.SenderSectorPos.Y, .Z = ReceivedParticleUniqueIdToInsert.SenderSectorPos.Z }});

                           DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("EXPORT CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ") (" << ReceivedParticleUniqueIdToInsert.Vector.X << "," << ReceivedParticleUniqueIdToInsert.Vector.Y << "," << ReceivedParticleUniqueIdToInsert.Vector.Z << ") P = (" << ParticleObject.Center.X << ", " << ParticleObject.Center.Y << ", " << ParticleObject.Center.Z << ") PSHIFT = (" << ParticleObject.Center.X + ReceivedParticleUniqueIdToInsert.Vector.X << ", " << ParticleObject.Center.Y + ReceivedParticleUniqueIdToInsert.Vector.Y << ", " << ParticleObject.Center.Z + ReceivedParticleUniqueIdToInsert.Vector.Z << ")" << " (" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadIndexParam << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)

                            CurrentThreadLocalSimulationSpaceData->NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask++;
                        }
                        else
                        {
                            CurrentThreadLocalSimulationSpaceData->NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask++;

                            DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("NOT SENDING CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ")(" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)
                            DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("PARTCLE_INDEX TO NOT SEND CONFIRMATION = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId));)
                        }
                    }
            }
            CATCH("inserting particles received from neighbor thread")

            {
                unique_lock<mutex> LockGuardScopedLock1(Wall.MutexNumber1, std::defer_lock);
                unique_lock<mutex> LockGuardScopedLock2(Wall.MutexNumber2, std::defer_lock);

                lock(LockGuardScopedLock1, LockGuardScopedLock2);
                Wall.Verdicts[SlotIndex] = std::move(ConfirmationOfParticlesToRemoveToSent);
                Wall.VerdictsReady[SlotIndex] = true;
            }

            Wall.VerdictConditionalVariable.notify_all();
        }
    }
    CATCH("exchange particles between threads ver 2")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsConditionalVariableTwoMutexes(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam) const
{
    try
    {
        if (CurrentThreadLocalSimulationSpaceData->ParallelTaskGroupNumber == 0)
        {
            ExchangeParticlesBetweenThreadsGroup1ConditionalVariableTwoMutexes(CurrentThreadLocalSimulationSpaceData);
            ExchangeParticlesBetweenThreadsGroup2ConditionalVariableTwoMutexes(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam);
        }
        else
        {
            ExchangeParticlesBetweenThreadsGroup2ConditionalVariableTwoMutexes(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam);
            ExchangeParticlesBetweenThreadsGroup1ConditionalVariableTwoMutexes(CurrentThreadLocalSimulationSpaceData);
        }
    }
    CATCH("exchange particles between threads")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsGroup1ConditionalVariableOneMutex(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData) const
{
    try
    {
        const UnsignedInt SlotIndex = CurrentThreadLocalSimulationSpaceData->ParallelTaskGroupNumber;

        const ParallelTaskPosType& ThisThreadPos = CurrentThreadLocalSimulationSpaceData->CurrentParallelTaskPos;

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
        {
            const SignedInt WallIndex = CurrentThreadLocalSimulationSpaceData->TwoThreadsWallSychronizationBarriersIndexes[NeighborProcessIndex];

            if (WallIndex < 0)
                continue;

            WallChannel& Wall = *TwoThreadsWallChannels[WallIndex];

            auto& ParticlesSentToNeighbor = SimulationSpaceDataForThreads[ThisThreadPos.PosX + NeighborOffsetX[NeighborProcessIndex]][ThisThreadPos.PosY + NeighborOffsetY[NeighborProcessIndex]][ThisThreadPos.PosZ + NeighborOffsetZ[NeighborProcessIndex]]->VectorOfParticlesToSendToNeighborParallelTasks[(NeighborProcessIndex + NumberOfAllNeighbors / 2) % NumberOfAllNeighbors];

            {
                lock_guard<mutex> LockGuardScopedLock1(Wall.MutexNumber1);

                Wall.Proposals[SlotIndex] = std::move(ParticlesSentToNeighbor);
                Wall.ProposalsReady[SlotIndex] = true;
            }

            ParticlesSentToNeighbor.clear();

            Wall.WallConditionalVariable.notify_all();
        }

        vector<ConfirmationOfParticlesToRemoveToSentStruct> ReceivedConfirmationOfParticlesToRemove;

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
        {
            const SignedInt WallIndex = CurrentThreadLocalSimulationSpaceData->TwoThreadsWallSychronizationBarriersIndexes[NeighborProcessIndex];
            if (WallIndex < 0)
                continue;

            WallChannel& Wall = *TwoThreadsWallChannels[WallIndex];

            unique_lock<mutex> LockGuardScopedLock1(Wall.MutexNumber1);
            Wall.WallConditionalVariable.wait(LockGuardScopedLock1, [&] { return Wall.VerdictsReady[SlotIndex]; });

            for (const auto& ConfirmationOfParticlesToRemoveToSentObject : Wall.Verdicts[SlotIndex])
                ReceivedConfirmationOfParticlesToRemove.emplace_back(ConfirmationOfParticlesToRemoveToSentObject);

            Wall.Verdicts[SlotIndex].clear();
            Wall.VerdictsReady[SlotIndex] = false;
        }

        for (const auto& [ParticleUniqueId, SenderSectorPos] : ReceivedConfirmationOfParticlesToRemove)
        {
            CurrentThreadLocalSimulationSpaceData->SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(SenderSectorPos.X), .PosY = static_cast<SignedInt>(SenderSectorPos.Y), .PosZ = static_cast<SignedInt>(SenderSectorPos.Z) });

            CurrentThreadLocalSimulationSpaceData->RemoveParticle(ParticleUniqueId, true, false, true);

            CurrentThreadLocalSimulationSpaceData->NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask++;

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("PARTCLE_INDEX TO REMOVE THIS PARTCILE = " << ParticleUniqueId << " (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")"));)
        }
    }
    CATCH("exchange particles between threads group 1")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsGroup2ConditionalVariableOneMutex(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam) const
{
    try
    {
        const UnsignedInt SlotIndex = 1 - CurrentThreadLocalSimulationSpaceData->ParallelTaskGroupNumber;

        for (UnsignedInt NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
        {
            const SignedInt WallIndex = CurrentThreadLocalSimulationSpaceData->TwoThreadsWallSychronizationBarriersIndexes[NeighborProcessIndex];
            if (WallIndex < 0)
                continue;

            WallChannel& Wall = *TwoThreadsWallChannels[WallIndex];

            std::vector<ParticleSenderStructForParallelMultiTaskingExecution> ReceivedParticlesToInsert;
            {
                unique_lock<mutex> LockGuardScopedLock1(Wall.MutexNumber1);
                Wall.WallConditionalVariable.wait(LockGuardScopedLock1, [&] { return Wall.ProposalsReady[SlotIndex]; });

                ReceivedParticlesToInsert = std::move(Wall.Proposals[SlotIndex]);
                Wall.Proposals[SlotIndex].clear();
                Wall.ProposalsReady[SlotIndex] = false;
            }

            std::vector<ConfirmationOfParticlesToRemoveToSentStruct> ConfirmationOfParticlesToRemove;

            for (const auto& ReceivedParticleUniqueIdToInsert : ReceivedParticlesToInsert)
                if (ReceivedParticleUniqueIdToInsert.ParticleUniqueId != 0)
                {
                    DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("PARTCLE_KIND_ID TO CHECK = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId));)

                    CurrentThreadLocalSimulationSpaceData->SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.X), .PosY = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.Y), .PosZ = static_cast<SignedInt>(ReceivedParticleUniqueIdToInsert.ReceiverSectorPos.Z) });

                    if (CurrentThreadLocalSimulationSpaceData->CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMultiThreadedDiffusion(ReceivedParticleUniqueIdToInsert, ReceivedParticleUniqueIdToInsert.ParticleObject) == true)
                    {
                        DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("SENDING CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ")(" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)

                        auto& ParticleObject = CurrentThreadLocalSimulationSpaceData->GetParticleFromUniqueId(ReceivedParticleUniqueIdToInsert.ParticleUniqueId);
                        ParticleObject.SetCenterCoordinates(ParticleObject.Center.X + ReceivedParticleUniqueIdToInsert.Vector.X, ParticleObject.Center.Y + ReceivedParticleUniqueIdToInsert.Vector.Y, ParticleObject.Center.Z + ReceivedParticleUniqueIdToInsert.Vector.Z);
                        CellEngineUseful::MoveAllAtomsInParticleAtomsListByVector(ParticleObject, ReceivedParticleUniqueIdToInsert.Vector.X, ReceivedParticleUniqueIdToInsert.Vector.Y, ReceivedParticleUniqueIdToInsert.Vector.Z);

                        ConfirmationOfParticlesToRemove.emplace_back(ConfirmationOfParticlesToRemoveToSentStruct{ .ParticleUniqueId = ReceivedParticleUniqueIdToInsert.ParticleUniqueId, .SenderSectorPos = { .X = ReceivedParticleUniqueIdToInsert.SenderSectorPos.X, .Y = ReceivedParticleUniqueIdToInsert.SenderSectorPos.Y, .Z = ReceivedParticleUniqueIdToInsert.SenderSectorPos.Z }});

                        DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("EXPORT CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ") (" << ReceivedParticleUniqueIdToInsert.Vector.X << "," << ReceivedParticleUniqueIdToInsert.Vector.Y << "," << ReceivedParticleUniqueIdToInsert.Vector.Z << ") P = (" << ParticleObject.Center.X << ", " << ParticleObject.Center.Y << ", " << ParticleObject.Center.Z << ") PSHIFT = (" << ParticleObject.Center.X + ReceivedParticleUniqueIdToInsert.Vector.X << ", " << ParticleObject.Center.Y + ReceivedParticleUniqueIdToInsert.Vector.Y << ", " << ParticleObject.Center.Z + ReceivedParticleUniqueIdToInsert.Vector.Z << ")" << " (" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadIndexParam << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)

                        CurrentThreadLocalSimulationSpaceData->NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask++;
                    }
                    else
                    {
                        CurrentThreadLocalSimulationSpaceData->NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask++;

                        DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("NOT SENDING CONFIRMATION TO NEIGHBOR = (PARTICLE_INDEX = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId << ")(" << ReceivedParticleUniqueIdToInsert.SenderParallelTaskIndex << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskIndex << ") (" << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosX << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosY << " " << CurrentThreadLocalSimulationSpaceData->CurrentThreadPos.PosZ << ")["  << CurrentThreadLocalSimulationSpaceData->CurrentThreadIndex << " " << ThreadXIndexParam << " " << ThreadYIndexParam << " " << ThreadZIndexParam << "] NEIGHBOR = (" << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosX << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosY << " " << ReceivedParticleUniqueIdToInsert.ReceiverParallelTaskPos.PosZ << ")"));)
                        DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("PARTCLE_INDEX TO NOT SEND CONFIRMATION = " << ReceivedParticleUniqueIdToInsert.ParticleUniqueId));)
                    }
                }

            {
                lock_guard<mutex> LockGuardScopedLock1(Wall.MutexNumber1);

                Wall.Verdicts[SlotIndex] = std::move(ConfirmationOfParticlesToRemove);
                Wall.VerdictsReady[SlotIndex] = true;
            }

            Wall.WallConditionalVariable.notify_all();
        }
    }
    CATCH("exchange particles between threads group 2 ver 2")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsConditionalVariableOneMutex(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam) const
{
    try
    {
        if (CurrentThreadLocalSimulationSpaceData->ParallelTaskGroupNumber == 0)
        {
            ExchangeParticlesBetweenThreadsGroup1ConditionalVariableOneMutex(CurrentThreadLocalSimulationSpaceData);
            ExchangeParticlesBetweenThreadsGroup2ConditionalVariableOneMutex(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam);
        }
        else
        {
            ExchangeParticlesBetweenThreadsGroup2ConditionalVariableOneMutex(CurrentThreadLocalSimulationSpaceData, CurrentThreadIndexParam, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam);
            ExchangeParticlesBetweenThreadsGroup1ConditionalVariableOneMutex(CurrentThreadLocalSimulationSpaceData);
        }
    }
    CATCH("exchange particles between threads")
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateOneStepOfSimulationForWholeCellSpaceInMPIProcess(const UnsignedInt NumberOfStepsInside, const UnsignedInt StepOutside, const UnsignedInt ThreadXIndex, const UnsignedInt ThreadYIndex, const UnsignedInt ThreadZIndex)
{
    try
    {
        if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
            for (UnsignedInt Step2 = 1; Step2 <= NumberOfStepsInside; Step2++)
            {
                CurrentDiffusionStepStamp = FirstDiffusionStepStampOfCurrentRun + (StepOutside - 1) * NumberOfStepsInside + (Step2 - 1);

                DEBUG_LOG_DIFFUSION_OR_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("STEP INSIDE = " << Step2 << " ThreadX = " << ThreadXIndex << " ThreadX = " << ThreadYIndex << " ThreadX = " << ThreadZIndex));)

                if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion, CellEngineConfigData::TypesOfSimulation::OnlyReactions }))
                {
                    FOR_RANGE_OF_SECTORS_IN_XYZ_ONLY(SimulationSpaceSectorsRangesForCurrentParallelTask)
                    {
                        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("XStart = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.StartXPos << " YStart = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.StartYPos << " ZStart = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.StartZPos << " XEnd = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.EndXPos << " YEnd = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.EndYPos << " ZEnd = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.EndZPos << " PosX = " << ParticleSectorXIndex << " PosY = " << ParticleSectorYIndex << " PosZ = " << ParticleSectorZIndex));)

                        GenerateOneRandomReactionForSelectedSpace(ParticleSectorXIndex, ParticleSectorYIndex, ParticleSectorZIndex, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, false);
                    }

                    MPI_Barrier(MPI_COMM_WORLD);
                }

                if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion, CellEngineConfigData::TypesOfSimulation::OnlyDiffusion }))
                {
                    FOR_RANGE_OF_SECTORS_IN_XYZ_ONLY(SimulationSpaceSectorsRangesForCurrentParallelTask)
                    {
                        DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("XStart = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.StartXPos << " YStart = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.StartYPos << " ZStart = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.StartZPos << " XEnd = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.EndXPos << " YEnd = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.EndYPos << " ZEnd = " <<  SimulationSpaceSectorsRangesForCurrentParallelTask.EndZPos << " PosX = " << ParticleSectorXIndex << " PosY = " << ParticleSectorYIndex << " PosZ = " << ParticleSectorZIndex));)

                        GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInMPIProcesses(true, ParticleSectorXIndex, ParticleSectorYIndex, ParticleSectorZIndex, SimulationSpaceSectorsRangesForCurrentParallelTask.StartXPos * CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterX, SimulationSpaceSectorsRangesForCurrentParallelTask.StartYPos * CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterY, SimulationSpaceSectorsRangesForCurrentParallelTask.StartZPos * CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterZ, SimulationSpaceSectorsRangesForCurrentParallelTask.EndXPos * CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterX, SimulationSpaceSectorsRangesForCurrentParallelTask.EndYPos * CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterY, SimulationSpaceSectorsRangesForCurrentParallelTask.EndZPos * CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace - CellEngineConfigDataObject.ShiftCenterZ);
                    }

                    MPI_Barrier(MPI_COMM_WORLD);
                }
            }
    }
    CATCH("generating n steps simulation for whole cell space in threads")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInMPIProcessesInFullAtomSimulationSpace()
{
    try
    {
        switch (CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInMPIProcesses)
        {
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInMPIProcesses::SynchronizeSimulationExecutedInMPIProcessesSymmetrical: ExchangeParticlesBetweenMPIProcessesSymmetrical(); break;
            case CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInMPIProcesses::SynchronizeSimulationExecutedInMPIProcessesNotSymmetrical : ExchangeParticlesBetweenMPIProcessesNotSymmetrical(); break;
            default : break;
        }
    }
    CATCH("exchange particles and synchronize simulation executed in threads")
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(const UnsignedInt NumberOfStepsOutside, const UnsignedInt NumberOfStepsInside, const ThreadIdType CurrentThreadIndexParam, const UnsignedInt ThreadXIndexParam, const UnsignedInt ThreadYIndexParam, const UnsignedInt ThreadZIndexParam)
{
    try
    {
        for (UnsignedInt StepOutside = 1; StepOutside <= NumberOfStepsOutside; StepOutside++)
        {
            DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM("NUMBER OF STEPS OUTSIDE = " << NumberOfStepsInside << " " << StepOutside));)

            GenerateOneStepOfSimulationForWholeCellSpaceInMPIProcess(NumberOfStepsInside, StepOutside, ThreadXIndexParam, ThreadYIndexParam, ThreadZIndexParam);

            const auto start_time_exchange = chrono::high_resolution_clock::now();

            ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInMPIProcessesInFullAtomSimulationSpace();

            const auto stop_time_exchange = chrono::high_resolution_clock::now();

            ParallelTaskGroupNumber = 1 - ParallelTaskGroupNumber;

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time_exchange, stop_time_exchange, "Only exchanging of particles has taken time","Execution in mpi")));)
        }
    }
    CATCH("generating n steps of simulation for whole cell space in one thread")
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside)
{
    try
    {
        CellEngineConfigDataObject.MultiThreaded = true;

        SetZeroForAllParallelExecutionVariables();

        LoggersManagerObject.Log(STREAM("START MPI SIMULATION"));

        if constexpr (PrintAdditionalInformationAboutSectorsInMPI == true)
            FOR_RANGE_OF_SECTORS_IN_XYZ_ONLY(SimulationSpaceSectorsRangesForCurrentParallelTask)
                LoggersManagerObject.Log(STREAM("LastParticleUniqueId = " << Particles[ParticleSectorXIndex][ParticleSectorYIndex][ParticleSectorZIndex].ParticleUniqueIdGenerator.GetLastParticleUniqueId() << " LastParticleCounter = " << Particles[ParticleSectorXIndex][ParticleSectorYIndex][ParticleSectorZIndex].ParticleUniqueIdGenerator.GetLastCounterValue() << " CurrentMPIProcessIndex = " << MPIProcessDataObject.CurrentMPIProcessIndex << " SECTOR = (" << ParticleSectorXIndex << "," << ParticleSectorYIndex << "," << ParticleSectorZIndex << ")"));

        CellEngineUseful::SwitchOffLogs();

        if (CellEngineConfigDataObject.OpenGLGraphicsSwitchedOff == false && MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber)
        {
            int ValueToSend = 1;
            MPI_Bcast(&ValueToSend, 1, MPI_INT, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);
        }

        MPI_Bcast(&NumberOfStepsOutside, 1, MPI_UINT64_T, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);
        MPI_Bcast(&NumberOfStepsInside, 1, MPI_UINT64_T, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);

        UnsignedInt TypesFromMainProcess[2] = { static_cast<UnsignedInt>(CellEngineConfigDataObject.TypeOfSimulation), static_cast<UnsignedInt>(CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInMPIProcesses) };
        MPI_Bcast(TypesFromMainProcess, 2, MPI_UINT64_T, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);
        CellEngineConfigDataObject.TypeOfSimulation = static_cast<CellEngineConfigData::TypesOfSimulation>(TypesFromMainProcess[0]);
        CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInMPIProcesses = static_cast<CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInMPIProcesses>(TypesFromMainProcess[1]);

        CountAllParticlesInMPI();

        LoggersManagerObject.LogUnconditional(STREAM("NUMBER OF ALL PARTICLES IN MPI SIMULATION = " << NumberOfAllParticlesInMPISimulation << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << "START"));

        if constexpr(ColdStartMPISimulation == true)
            this_thread::sleep_for(chrono::milliseconds(300));

        MPI_Barrier(MPI_COMM_WORLD);

        const double StartTime = MPI_Wtime();

        const auto start_time = chrono::high_resolution_clock::now();

        GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(NumberOfStepsOutside, NumberOfStepsInside, MPIProcessDataObject.CurrentMPIProcessIndex, 0, 0, 0);

        FirstDiffusionStepStampOfCurrentRun += NumberOfStepsOutside * NumberOfStepsInside;

        MPI_Barrier(MPI_COMM_WORLD);

        const double MyTime = MPI_Wtime() - StartTime;

        const auto stop_time = chrono::high_resolution_clock::now();

        double MaxTime = 0.0;
        double MinTime = 0.0;
        MPI_Reduce(&MyTime, &MaxTime, 1, MPI_DOUBLE, MPI_MAX, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);
        MPI_Reduce(&MyTime, &MinTime, 1, MPI_DOUBLE, MPI_MIN, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);

        CellEngineUseful::SwitchOnLogs();

        if (MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber)
            LoggersManagerObject.Log(STREAM("Execution in MPI processes for steps outside -> parallel time = " << MaxTime << " s (all processes measured between " << MinTime << " s and " << MaxTime << " s)"));

        const string ResultText = "Execution in MPI processes for steps outside = " + to_string(NumberOfStepsOutside) + " and steps inside = " + to_string(NumberOfStepsInside) + " has taken time: ";
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, ResultText.c_str(),"Execution in mpi")));

        LoggersManagerObject.Log(STREAM("END MPI SIMULATION"));

        GatherAllParallelExecutionVariables();
    }
    CATCH("generating n steps simulation for whole cell space in mpi process")
}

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

    return static_cast<int>(std::min<UnsignedInt>(PackedSize, std::numeric_limits<int>::max()));
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesGroup1()
{
    CellEngineUseful::SwitchOnLogs();

    try
    {
        MainMapType<UniqueIdUInt64Type, SectorPosType> AllParticlesSentToAnotherProcess;

        const MPI_Datatype AtomMPIDatatype = GetMPIDatatypeForCellEngineAtom();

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

                    const auto& AtomsOfParticle = ParticleToSendElement.ParticleObject.ListOfAtoms;
                    const UnsignedInt NumberOfAtomsOfParticle = AtomsOfParticle.size();
                    MPI_Pack(&NumberOfAtomsOfParticle, 1, MPI_UINT64_T, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);
                    if (NumberOfAtomsOfParticle > 0)
                        MPI_Pack(AtomsOfParticle.data(), static_cast<int>(NumberOfAtomsOfParticle), AtomMPIDatatype, BufferToSend.data(), BufferSize, &PositionInBuffer, MPI_COMM_WORLD);

                    AllParticlesSentToAnotherProcess.insert(make_pair(ParticleToSendElement.ParticleUniqueId, SectorPosType(ParticleToSendElement.SenderSectorPos.X, ParticleToSendElement.SenderSectorPos.Y, ParticleToSendElement.SenderSectorPos.Z)));
                }

                MPI_Send(BufferToSend.data(), PositionInBuffer, MPI_PACKED, static_cast<int>(NeighborParallelTasksIndexes[NeighborProcessIndex]), 0, MPI_COMM_WORLD);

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

                    RemoveParticle(ParticleToRemoveConfirmedIndex, true, false, true);

                    NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask++;
                }

            NumberOfReceivedMessages++;
        }
    }
    CATCH("exchange particles between mpi processes")

    CellEngineUseful::SwitchOffLogs();
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesGroup2()
{
    CellEngineUseful::SwitchOnLogs();

    try
    {
        int NumberOfReceivedMessages = 0;

        vector<ParticleSenderStructForParallelMultiTaskingExecution> ReceivedParticlesToInsertFromAllNeigbhours[NumberOfAllNeighbors];

        const MPI_Datatype AtomMPIDatatype = GetMPIDatatypeForCellEngineAtom();
        vector<char> ReceivedParticlesToInsert1;

        while (NumberOfReceivedMessages < NumberOfActiveNeighbors)
        {
            MPI_Status MPIMessageStatus;

            MPI_Probe(MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &MPIMessageStatus);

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

                UnsignedInt NumberOfAtomsOfParticle = 0;
                MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, &NumberOfAtomsOfParticle, 1, MPI_UINT64_T, MPI_COMM_WORLD);
                auto& AtomsOfParticle = MPIParticleSenderStructElementLocalObject.ParticleObject.ListOfAtoms;
                AtomsOfParticle.resize(NumberOfAtomsOfParticle);
                if (NumberOfAtomsOfParticle > 0)
                    MPI_Unpack(ReceivedParticlesToInsert1.data(), NumberOfBytesReceived, &PositionInBuffer, AtomsOfParticle.data(), static_cast<int>(NumberOfAtomsOfParticle), AtomMPIDatatype, MPI_COMM_WORLD);

                bool Found = false;
                UnsignedInt NeighborProcessIndex = 0;
                for (NeighborProcessIndex = 0; NeighborProcessIndex < NumberOfAllNeighbors; NeighborProcessIndex++)
                    if (NeighborParallelTasksIndexes[NeighborProcessIndex] == MPIParticleSenderStructElementLocalObject.SenderParallelTaskIndex)
                    {
                        ReceivedParticlesToInsertFromAllNeigbhours[NeighborProcessIndex].emplace_back(std::move(MPIParticleSenderStructElementLocalObject));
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
                    const auto& ReceivedParticlesToInsert = ReceivedParticlesToInsertFromAllNeigbhours[NeighborProcessIndex];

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

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesNotSymmetrical()
{
    try
    {
        if (ParallelTaskGroupNumber == 0)
        {
            ExchangeParticlesBetweenMPIProcessesGroup1();

            MPI_Barrier(MPI_COMM_WORLD);

            ExchangeParticlesBetweenMPIProcessesGroup2();

            MPI_Barrier(MPI_COMM_WORLD);
        }
        else
        {
            ExchangeParticlesBetweenMPIProcessesGroup2();

            MPI_Barrier(MPI_COMM_WORLD);

            ExchangeParticlesBetweenMPIProcessesGroup1();

            MPI_Barrier(MPI_COMM_WORLD);
        }
    }
    CATCH("exchange particles between mpi processes")
}

constexpr int MPITagParticlesForNeighborMPIProcess = 1001;
constexpr int MPITagInsertedFlagsForNeighborMPIProcess = 1002;
constexpr int MPITagAtomsForNeighborMPIProcess = 1003;

static MPI_Datatype GetMPIDatatypeForParticleSenderStructForMPIExchange()
{
    static const MPI_Datatype ParticleMPIDatatype = []()
    {
        using StructType = ParticleSenderStructForMPIExchange;

        static_assert(std::is_trivially_copyable_v<StructType> && std::is_standard_layout_v<StructType>, "ParticleSenderStructForMPIExchange must stay a plain struct");
        static_assert(std::is_same_v<UniqueIdUInt64Type, std::uint64_t> && std::is_same_v<UniqueIdUInt32Type, std::uint32_t> && std::is_same_v<RealType, float>, "MPI types below must match the C++ types");
        static_assert(sizeof(vector3_16) == 3 * sizeof(std::uint16_t) && sizeof(vector3_Real32) == 3 * sizeof(float), "vector3 must contain exactly X, Y, Z");

        constexpr int BlockLengths[8] = { 1, 1, 1, 1, 3, 3, 3, 1 };
        constexpr MPI_Aint Displacements[8] = { offsetof(StructType, ParticleUniqueId), offsetof(StructType, ParticleKindId), offsetof(StructType, SenderParallelTaskIndex), offsetof(StructType, ReceiverParallelTaskIndex), offsetof(StructType, ReceiverSectorPos), offsetof(StructType, NewParticleCenter), offsetof(StructType, Vector), offsetof(StructType, NumberOfAtoms) };
        const MPI_Datatype Types[8] = { MPI_UINT64_T, MPI_UINT32_T, MPI_INT, MPI_INT, MPI_UINT16_T, MPI_FLOAT, MPI_FLOAT, MPI_UINT32_T };

        MPI_Datatype FieldsOnlyDatatype;
        MPI_Datatype WholeStructDatatype;
        MPI_Type_create_struct(8, BlockLengths, Displacements, Types, &FieldsOnlyDatatype);

        MPI_Type_create_resized(FieldsOnlyDatatype, 0, sizeof(StructType), &WholeStructDatatype);
        MPI_Type_commit(&WholeStructDatatype);
        MPI_Type_free(&FieldsOnlyDatatype);

        return WholeStructDatatype;
    }();

    return ParticleMPIDatatype;
}

static UnsignedInt GetMaxNumberOfParticlesInOneMPIMessage()
{
    return MaxMPIMessageSize / sizeof(ParticleSenderStructForMPIExchange);
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesSymmetrical()
{
    try
    {
        MPIExchangeRequests.SetAllRequestsToNull();

        ExchangeParticlesBetweenMPIProcessesStartReceivingParticlesFromAllNeighbors();
        ExchangeParticlesBetweenMPIProcessesSendParticlesToAllNeighbors();
        ExchangeParticlesBetweenMPIProcessesPhase1InsertReceivedParticlesAndSendAnswers();
        ExchangeParticlesBetweenMPIProcessesPhase2RemoveOwnParticlesInsertedByNeighbors();
        ExchangeParticlesBetweenMPIProcessesWaitForAllSendsAndClearParticlesToSend();
    }
    CATCH("exchange particles between mpi processes")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesStartReceivingParticlesFromAllNeighbors()
{
    try
    {
        const MPI_Datatype ParticleMPIDatatype = GetMPIDatatypeForParticleSenderStructForMPIExchange();
        const UnsignedInt MaxNumberOfParticlesInOneMessage = GetMaxNumberOfParticlesInOneMPIMessage();

        for (UnsignedInt NeighborIndex = 0; NeighborIndex < NumberOfAllNeighbors; NeighborIndex++)
            if (NeighborParallelTasksIndexes[NeighborIndex] != -1)
            {
                auto& ReceivedParticles = MPIExchangeBuffers.ReceivedParticles[NeighborIndex];
                if (ReceivedParticles.size() != MaxNumberOfParticlesInOneMessage)
                    ReceivedParticles.resize(MaxNumberOfParticlesInOneMessage);

                MPI_Irecv(ReceivedParticles.data(), static_cast<int>(MaxNumberOfParticlesInOneMessage), ParticleMPIDatatype, static_cast<int>(NeighborParallelTasksIndexes[NeighborIndex]), MPITagParticlesForNeighborMPIProcess, MPI_COMM_WORLD, &MPIExchangeRequests.ReceiveParticlesRequests[NeighborIndex]);
            }
    }
    CATCH("starting receiving particles from all neighbor mpi processes")
}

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

                const auto& AtomsToSend = MPIExchangeBuffers.AtomsToSend[NeighborIndex];
                if (AtomsToSend.empty() == false)
                    MPI_Isend(AtomsToSend.data(), static_cast<int>(AtomsToSend.size()), GetMPIDatatypeForCellEngineAtom(), NeighborRank, MPITagAtomsForNeighborMPIProcess, MPI_COMM_WORLD, &MPIExchangeRequests.SendAtomsRequests[NeighborIndex]);
            }
    }
    CATCH("sending particles to all neighbor mpi processes")
}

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
                    UnsignedInt NumberOfReceivedAtoms = 0;
                    for (int ParticleIndex = 0; ParticleIndex < NumberOfReceivedParticles; ParticleIndex++)
                        NumberOfReceivedAtoms += MPIExchangeBuffers.ReceivedParticles[NeighborIndex][ParticleIndex].NumberOfAtoms;

                    auto& ReceivedAtoms = MPIExchangeBuffers.ReceivedAtoms[NeighborIndex];
                    ReceivedAtoms.resize(NumberOfReceivedAtoms);
                    if (NumberOfReceivedAtoms > 0)
                        MPI_Recv(ReceivedAtoms.data(), static_cast<int>(NumberOfReceivedAtoms), GetMPIDatatypeForCellEngineAtom(), static_cast<int>(NeighborParallelTasksIndexes[NeighborIndex]), MPITagAtomsForNeighborMPIProcess, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

                    InsertParticlesReceivedFromNeighborMPIProcess(NeighborIndex, NumberOfReceivedParticles);

                    const auto& InsertedFlagsToSend = MPIExchangeBuffers.InsertedFlagsToSend[NeighborIndex];
                    MPI_Isend(InsertedFlagsToSend.data(), static_cast<int>(InsertedFlagsToSend.size()), MPI_UINT8_T, static_cast<int>(NeighborParallelTasksIndexes[NeighborIndex]), MPITagInsertedFlagsForNeighborMPIProcess, MPI_COMM_WORLD, &MPIExchangeRequests.SendInsertedFlagsRequests[NeighborIndex]);
                }
            }
    }
    CATCH("phase 1 of exchange between mpi processes - inserting received particles and sending answers")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesPhase2RemoveOwnParticlesInsertedByNeighbors()
{
    try
    {
        for (UnsignedInt NeighborIndex = 0; NeighborIndex < NumberOfAllNeighbors; NeighborIndex++)
            if (NeighborParallelTasksIndexes[NeighborIndex] != -1 && MPIExchangeBuffers.NumberOfParticlesSent[NeighborIndex] > 0)
            {
                MPI_Status Status;
                MPI_Wait(&MPIExchangeRequests.ReceiveInsertedFlagsRequests[NeighborIndex], &Status);

                int NumberOfAnswers = 0;
                MPI_Get_count(&Status, MPI_UINT8_T, &NumberOfAnswers);

                if (NumberOfAnswers != MPIExchangeBuffers.NumberOfParticlesSent[NeighborIndex])
                {
                    LoggersManagerObject.LogUnconditional(STREAM("ERROR in MPI exchange: process " << MPIProcessDataObject.CurrentMPIProcessIndex << " sent " << MPIExchangeBuffers.NumberOfParticlesSent[NeighborIndex] << " particles to process " << NeighborParallelTasksIndexes[NeighborIndex] << " but got " << NumberOfAnswers << " answers"));
                    ErrorCounter++;
                    NumberOfAnswers = std::clamp(NumberOfAnswers, 0, MPIExchangeBuffers.NumberOfParticlesSent[NeighborIndex]);
                }

                RemoveParticlesInsertedByNeighborMPIProcess(NeighborIndex, NumberOfAnswers);
            }
    }
    CATCH("phase 2 of exchange between mpi processes - removing own particles inserted by neighbors")
}

void CellEngineSimulationParallelTasksExecutionManager::ExchangeParticlesBetweenMPIProcessesWaitForAllSendsAndClearParticlesToSend()
{
    try
    {
        MPI_Waitall(static_cast<int>(NumberOfAllNeighbors), MPIExchangeRequests.SendParticlesRequests, MPI_STATUSES_IGNORE);
        MPI_Waitall(static_cast<int>(NumberOfAllNeighbors), MPIExchangeRequests.SendAtomsRequests, MPI_STATUSES_IGNORE);
        MPI_Waitall(static_cast<int>(NumberOfAllNeighbors), MPIExchangeRequests.SendInsertedFlagsRequests, MPI_STATUSES_IGNORE);

        for (auto& ParticlesToSendToNeighbor : VectorOfParticlesToSendToNeighborParallelTasks)
            ParticlesToSendToNeighbor.clear();
    }
    CATCH("waiting for all sends to neighbor mpi processes and clearing particles to send")
}

int CellEngineSimulationParallelTasksExecutionManager::PrepareParticlesToSendToNeighborMPIProcess(const UnsignedInt NeighborIndex, const UnsignedInt MaxNumberOfParticlesInOneMessage)
{
    auto& ParticlesToSend = MPIExchangeBuffers.ParticlesToSend[NeighborIndex];
    ParticlesToSend.clear();

    auto& AtomsToSend = MPIExchangeBuffers.AtomsToSend[NeighborIndex];
    AtomsToSend.clear();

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

            const auto& AtomsOfParticle = ParticleWaiting.ParticleObject.ListOfAtoms;
            ParticlesToSend.emplace_back(ParticleSenderStructForMPIExchange{ .ParticleUniqueId = ParticleWaiting.ParticleUniqueId, .ParticleKindId = ParticleWaiting.ParticleKindId, .SenderParallelTaskIndex = ParticleWaiting.SenderParallelTaskIndex, .ReceiverParallelTaskIndex = ParticleWaiting.ReceiverParallelTaskIndex, .ReceiverSectorPos = ParticleWaiting.ReceiverSectorPos, .NewParticleCenter = ParticleWaiting.NewParticleCenter, .Vector = ParticleWaiting.Vector, .NumberOfAtoms = static_cast<UniqueIdUInt32Type>(AtomsOfParticle.size()) });
            AtomsToSend.insert(AtomsToSend.end(), AtomsOfParticle.begin(), AtomsOfParticle.end());
        }
    }
    CATCH("preparing particles to send to neighbor mpi process")

    return static_cast<int>(ParticlesToSend.size());
}

void CellEngineSimulationParallelTasksExecutionManager::InsertParticlesReceivedFromNeighborMPIProcess(const UnsignedInt NeighborIndex, const int NumberOfReceivedParticles)
{
    auto& InsertedFlags = MPIExchangeBuffers.InsertedFlagsToSend[NeighborIndex];
    InsertedFlags.clear();

    try
    {
        const auto& ReceivedParticles = MPIExchangeBuffers.ReceivedParticles[NeighborIndex];
        InsertedFlags.assign(NumberOfReceivedParticles, 0);

        const auto& ReceivedAtoms = MPIExchangeBuffers.ReceivedAtoms[NeighborIndex];
        UnsignedInt PositionOfFirstAtomOfNextParticle = 0;

        ParticleSenderStructForParallelMultiTaskingExecution ParticleToInsert;

        for (int ParticleIndex = 0; ParticleIndex < NumberOfReceivedParticles; ParticleIndex++)
        {
            const auto& ReceivedParticle = ReceivedParticles[ParticleIndex];

            const auto FirstAtomOfParticle = ReceivedAtoms.begin() + static_cast<std::ptrdiff_t>(PositionOfFirstAtomOfNextParticle);
            PositionOfFirstAtomOfNextParticle += ReceivedParticle.NumberOfAtoms;

            if (ReceivedParticle.ParticleUniqueId == 0)
                continue;

            ParticleToInsert.ParticleUniqueId = ReceivedParticle.ParticleUniqueId;
            ParticleToInsert.ParticleKindId = ReceivedParticle.ParticleKindId;
            ParticleToInsert.SenderParallelTaskIndex = ReceivedParticle.SenderParallelTaskIndex;
            ParticleToInsert.ReceiverParallelTaskIndex = ReceivedParticle.ReceiverParallelTaskIndex;
            ParticleToInsert.ReceiverSectorPos = ReceivedParticle.ReceiverSectorPos;
            ParticleToInsert.NewParticleCenter = ReceivedParticle.NewParticleCenter;
            ParticleToInsert.Vector = ReceivedParticle.Vector;

            ParticleToInsert.ParticleObject.ListOfAtoms.assign(FirstAtomOfParticle, FirstAtomOfParticle + ReceivedParticle.NumberOfAtoms);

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

void CellEngineSimulationParallelTasksExecutionManager::RemoveParticlesInsertedByNeighborMPIProcess(const UnsignedInt NeighborIndex, const int NumberOfAnswers)
{
    try
    {
        const auto& ParticlesSent = VectorOfParticlesToSendToNeighborParallelTasks[NeighborIndex];
        const auto& InsertedFlags = MPIExchangeBuffers.InsertedFlagsReceived[NeighborIndex];

        for (int ParticleIndex = 0; ParticleIndex < NumberOfAnswers; ParticleIndex++)
            if (InsertedFlags[ParticleIndex] == 1)
            {
                const auto& ParticleSent = ParticlesSent[ParticleIndex];

                SetCurrentSectorPos(SectorPosType{ .PosX = static_cast<SignedInt>(ParticleSent.SenderSectorPos.X), .PosY = static_cast<SignedInt>(ParticleSent.SenderSectorPos.Y), .PosZ = static_cast<SignedInt>(ParticleSent.SenderSectorPos.Z) });
                RemoveParticle(ParticleSent.ParticleUniqueId, true, false, true);

                NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask++;
            }
    }
    CATCH("removing particles inserted by neighbor mpi process")
}

void CellEngineSimulationParallelTasksExecutionManager::SetZeroForAllParallelExecutionVariables()
{
    try
    {
        LoggersManagerObject.Log(STREAM("NUMBER OF ALL PARTICLES BEFORE SIMULATION = " << NumberOfAllParticlesInMPISimulation));

        NumberOfDNAParticles = 0;

        ErrorCounter = 0;
        NumberOfExecutedReactions = 0;
        NumberOfCancelledReactions = 0;
        NumberOfCancelledAReactions = 0;
        NumberOfCancelledBReactions = 0;
        AddedParticlesInReactions = 0;
        RemovedParticlesInReactions = 0;
        RestoredParticlesInCancelledReactions = 0;

        NumberOfParticlesMovedInDiffusion = 0;
        NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask = 0;
        NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask = 0;
        NumberOfParticlesToBeMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTaskRejected = 0;

        NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask = 0;
        NumberOfParticlesToBeMovedInDiffusionSentToCheckInAnotherParallelTask = 0;
        NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask  = 0;
        NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask = 0;

        FOR_EACH_THREAD_IN_XYZ
        {
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfDNAParticles = 0;

            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ErrorCounter = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfExecutedReactions = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfCancelledReactions = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfCancelledAReactions = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfCancelledBReactions = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->AddedParticlesInReactions = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->RemovedParticlesInReactions = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->RestoredParticlesInCancelledReactions = 0;

            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesMovedInDiffusion = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesToBeMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTaskRejected = 0;

            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesToBeMovedInDiffusionSentToCheckInAnotherParallelTask = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask = 0;
            SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask = 0;
        }
    }
    CATCH("setting zero for all parallel execution variables")
}

void CellEngineSimulationParallelTasksExecutionManager::PrintAllExecutionVariables(const UnsignedInt PhaseId)
{
    try
    {
        LoggersManagerObject.Log(STREAM("DIFFUSION STATISTICS:"));

        NumberOfParticlesMovedInDiffusion = NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask + NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask + NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask;

        LoggersManagerObject.Log(STREAM("NumberOfParticlesMovedInDiffusion = " + to_string(NumberOfParticlesMovedInDiffusion) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask = " + to_string(NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask = " + to_string(NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfParticlesToBeMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTaskRejected = " + to_string(NumberOfParticlesToBeMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTaskRejected) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));

        LoggersManagerObject.Log(STREAM("NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask = " + to_string(NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfParticlesToBeMovedInDiffusionSentToCheckInAnotherParallelTask = " + to_string(NumberOfParticlesToBeMovedInDiffusionSentToCheckInAnotherParallelTask) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask = " + to_string(NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask = " + to_string(NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));

        LoggersManagerObject.Log(STREAM("CHEMICAL REACTIONS STATISTICS:"));
        LoggersManagerObject.Log(STREAM("RestoredParticlesInCancelledReactions = " + to_string(RestoredParticlesInCancelledReactions) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("RemovedParticlesInReactions = " + to_string(RemovedParticlesInReactions) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("AddedParticlesInReactions = " + to_string(AddedParticlesInReactions) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfCancelledAReactions = " + to_string(NumberOfCancelledAReactions) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfCancelledBReactions = " + to_string(NumberOfCancelledBReactions) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfCancelledReactions = " + to_string(NumberOfCancelledReactions) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfExecutedReactions = " + to_string(NumberOfExecutedReactions) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("ErrorCounter = " + to_string(ErrorCounter) << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));

        LoggersManagerObject.Log(STREAM("GENERAL STATISTICS:"));
        LoggersManagerObject.Log(STREAM("NumberOfDNAParticles = " << NumberOfDNAParticles << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
        LoggersManagerObject.Log(STREAM("NumberOfAllParticlesInMPISimulation = " << NumberOfAllParticlesInMPISimulation << " " << MPIProcessDataObject.CurrentMPIProcessIndex << " " << PhaseId));
    }
    CATCH("")
}

void CellEngineSimulationParallelTasksExecutionManager::CountAllParticlesInMPI()
{
    try
    {
        NumberOfAllParticlesInMPISimulation = 0;

        FOR_RANGE_OF_SECTORS_IN_XYZ_ONLY(SimulationSpaceSectorsRangesForCurrentParallelTask)
            NumberOfAllParticlesInMPISimulation += CellEngineDataFileObjectPointer->GetNumberOfAllParticlesInSector(SectorPosType(ParticleSectorXIndex, ParticleSectorYIndex, ParticleSectorZIndex));

        MPI_Allreduce(MPI_IN_PLACE, &NumberOfAllParticlesInMPISimulation, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
    }
    CATCH("counting all particles in MPI")
}

void CellEngineSimulationParallelTasksExecutionManager::GatherAllParallelExecutionVariables()
{
    try
    {
        if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
        {
            PrintAllExecutionVariables(1);

            MPI_Allreduce(MPI_IN_PLACE, &NumberOfDNAParticles, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

            CountAllParticlesInMPI();

            MPI_Allreduce(MPI_IN_PLACE, &ErrorCounter, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfExecutedReactions, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfCancelledReactions, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfCancelledAReactions , 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfCancelledBReactions , 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &AddedParticlesInReactions, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &RemovedParticlesInReactions, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &RestoredParticlesInCancelledReactions, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

            NumberOfParticlesMovedInDiffusion = NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask + NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask + NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask;

            MPI_Allreduce(MPI_IN_PLACE, &NumberOfParticlesMovedInDiffusion, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfParticlesToBeMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTaskRejected, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

            MPI_Allreduce(MPI_IN_PLACE, &NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfParticlesToBeMovedInDiffusionSentToCheckInAnotherParallelTask, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
        }
        else
        if (CellEngineConfigDataObject.MultiThreaded == true)
            FOR_EACH_THREAD_IN_XYZ
            {
                NumberOfDNAParticles += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfDNAParticles;

                ErrorCounter += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->ErrorCounter;
                NumberOfExecutedReactions += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfExecutedReactions;
                NumberOfCancelledReactions += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfCancelledReactions;
                NumberOfCancelledAReactions += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfCancelledAReactions;
                NumberOfCancelledBReactions += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfCancelledBReactions;
                AddedParticlesInReactions += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->AddedParticlesInReactions;
                RemovedParticlesInReactions += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->RemovedParticlesInReactions;
                RestoredParticlesInCancelledReactions += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->RestoredParticlesInCancelledReactions;

                NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask;
                NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTask;
                NumberOfParticlesToBeMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTaskRejected += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesToBeMovedInDiffusionSentFromOneSectorToAnotherSectorWithinOneParallelTaskRejected;

                NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesMovedInDiffusionSentToAnotherParallelTask;
                NumberOfParticlesToBeMovedInDiffusionSentToCheckInAnotherParallelTask += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesToBeMovedInDiffusionSentToCheckInAnotherParallelTask;
                NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask  += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesToBeMovedInDiffusionRejectedByAnotherParallelTask;
                NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask += SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex]->NumberOfParticlesToBeMovedInDiffusionConfirmedAfterSentInAnotherParallelTask;
            }

        PrintAllExecutionVariables(2);
    }
    CATCH("gathering all parallel execution variables")
}

void CellEngineSimulationParallelTasksExecutionManager::GenerateNStepsOfSimulationWithSendingParticlesToThreadsAndGatheringParticlesToMainThreadForWholeCellSpace(const UnsignedInt NumberOfStepsOutside, const UnsignedInt NumberOfStepsInside, bool PrintTime)
{
    try
    {
        FirstSendParticlesForThreads(false, true);
        GenerateNStepsOfSimulationForWholeCellSpaceInThreads(NumberOfStepsOutside, NumberOfStepsInside);
        GatherParticlesFromThreadsToParticlesInMainThread();
    }
    CATCH("generate n steps of simulation with sending particles to threads and gathering particles to main threads for whole cell space")
}

void CellEngineSimulationParallelTasksExecutionManager::SaveFormerParticlesAsVectorElements()
{
    try
    {
        FormerParticlesIndexes = GetParticles();
    }
    CATCH("saving former particles as vector elements")
}

void CellEngineSimulationParallelTasksExecutionManager::CheckParticlesCenters(const bool PrintAllParticles)
{
    try
    {
        UnsignedInt NumberOfZeroSizedParticles = 0;
        UnsignedInt NumberOfBadCenterParticles = 0;

        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
        {
            if (PrintAllParticles ==  true)
                LoggersManagerObject.Log(STREAM("ParticleUniqueId = " << ParticleObject.second.ParticleUniqueId << " " << ParticleObject.second.Center.X << " " << ParticleObject.second.Center.Y << " " << ParticleObject.second.Center.Z));

            if (ParticleObject.second.Center.X > CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension || ParticleObject.second.Center.Y > CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension || ParticleObject.second.Center.Z > CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension)
                LoggersManagerObject.Log(STREAM("Wrong Particle Center -> ParticleUniqueId = " << ParticleObject.first << " " << ParticleObject.second.ParticleUniqueId << " " << ParticleObject.second.Center.X << " " << ParticleObject.second.Center.Y << " " << ParticleObject.second.Center.Z  << " ParticleKindId = " << ParticleObject.second.ParticleKindId));

            if (ParticleObject.second.Center.X == 0 || ParticleObject.second.Center.Y == 0 || ParticleObject.second.Center.Z == 0)
            {
                LoggersManagerObject.Log(STREAM("Wrong Particle Center ZERO -> ParticleUniqueId = " << ParticleObject.first << " " << ParticleObject.second.ParticleUniqueId << " " << ParticleObject.second.Center.X << " " << ParticleObject.second.Center.Y << " " << ParticleObject.second.Center.Z << " ParticleKindId = " << ParticleObject.second.ParticleKindId));
                NumberOfBadCenterParticles++;
            }
            if (ParticleObject.second.Center.X == 1 || ParticleObject.second.Center.Y == 1 || ParticleObject.second.Center.Z == 1)
            {
                LoggersManagerObject.Log(STREAM("Wrong Particle Center ONE -> ParticleUniqueId = " << ParticleObject.first << " " << ParticleObject.second.ParticleUniqueId << " " << ParticleObject.second.Center.X << " " << ParticleObject.second.Center.Y << " " << ParticleObject.second.Center.Z << " ParticleKindId = " << ParticleObject.second.ParticleKindId));
                NumberOfBadCenterParticles++;
            }
            if (ParticleObject.second.ListOfVoxels.empty() == true)
                NumberOfZeroSizedParticles++;
        }

        LoggersManagerObject.Log(STREAM("Number of erased particles with list of voxels sized zero = " << erase_if(GetParticles(), [](auto& P){ return P.second.ListOfVoxels.empty() == true; })));
        LoggersManagerObject.Log(STREAM("Number of erased particles with bad center = " << erase_if(GetParticles(), [](auto& P){ return P.second.Center.X == 0 || P.second.Center.Y == 0 || P.second.Center.Z == 0; })));

        LoggersManagerObject.Log(STREAM("All Particles Centers Checked. Number Of Bad Center Particles = " << NumberOfBadCenterParticles));
        LoggersManagerObject.Log(STREAM("All Particles Size Checked. Number Of Zero Sized Particles = " << NumberOfZeroSizedParticles));

        LoggersManagerObject.LogError(STREAM("Number of erased particles with bad center = " << erase_if(GetParticles(), [](auto& P){ return P.second.Center.X == 0 || P.second.Center.Y == 0 || P.second.Center.Z == 0; })));
        LoggersManagerObject.LogError(STREAM("Number of erased particles with list of voxels sized zero = " << erase_if(GetParticles(), [](auto& P){ return P.second.ListOfVoxels.empty() == true; })));

        LoggersManagerObject.Log(STREAM(""));
    }
    CATCH("generating n steps simulation for whole cell space in threads")
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//
// [VOXEL THREADS 2026-12] BEGIN OF NEW CODE - everything from here to the end of the file is new
//
// NEW PARALLEL EXECUTION OF THE VOXEL SPACE WITH STANDARD C++ THREADS (WITHOUT MPI) - "COLORED BLOCKS" (sublattice / checkerboard decomposition)
//
// PROBLEM. A particle occupies one or hundreds of voxels joined by walls. Two threads moving or creating particles close to each other could read and write
// the same voxels (and the same particle objects) at the same time. Copying particles to threads (FirstSendParticlesForThreads / GatherParticlesFromThreads)
// and exchanging them under mutexes costs a lot, breaks pointers between particles and particles near borders of thread cubes cannot move.
//
// SOLUTION - ONE SHARED VOXEL CUBE, NO MUTEX, NO COPY OF ANY PARTICLE:
// 1. The space is divided into BLOCKS of size B (a multiple of the reaction sector, by default B = sector = 32). A block owns the particles whose center
//    (center of the bounding box of their voxels) lies in it. Every block has its own map of particles. Particles are moved between maps as nodes
//    (extract / insert / merge) - never copied - so addresses of particles never change and pointers Prev / Next / PairedNucleotidePtr /
//    LinkedParticlesPointersList stay valid all the time.
// 2. Blocks have 8 COLORS: color = (bx & 1) + 2 * (by & 1) + 4 * (bz & 1). Two blocks of the same color are always separated by at least one whole block.
//    A thread processing a block may read and write only voxels of its EXCLUSIVE REGION = block extended by halo H = B / 2 in every direction. Exclusive
//    regions of different blocks of the same color are disjoint, so threads processing blocks of one color can never touch the same voxel or particle.
//    Every test of free space checks the bounds of the exclusive region FIRST and only then reads the voxel.
// 3. One STEP = 8 PHASES (one color per phase, order of colors changes randomly every step). In a phase all threads take blocks of the current color
//    from one atomic counter (dynamic load balancing, blocks with most particles first), std::barrier between phases. In the block: one random reaction
//    in every reaction sector of the block (candidates = particles of the block whose centers lie in the sector), then diffusion of every particle of the
//    block by a random vector from {-1, 0, 1}^3. A particle is moved at most once in a step, because it belongs to exactly one block.
// 4. MIGRATION after the phases: the center of a particle moved by at most 1 voxel, so the particle is in its block or in one of the 26 neighbors.
//    Pass 1 - every block extracts nodes of particles which left it into 27 outboxes, barrier, pass 2 - every block inserts nodes from outboxes of its
//    neighbors directed to it, barrier. Every outbox is written by one block and read by one block - no lock is needed.
// 5. WHAT DOES NOT FIT INTO THE EXCLUSIVE REGION OF A BLOCK IS DEFERRED: particles too large for a block (extent > B - 1), sectors with such particles and
//    reactions whose products are too large go to SUPER BLOCKS phases (k x k x k blocks, halo k * B / 2, again 8 colors), which run only in steps when
//    there is such work. DNA / RNA, linked particles and reactions with special functions (they walk along chains of nucleotides, which can be long)
//    react by default in the SERIAL PHASE - one thread in the completion function of a barrier (option NucleicAcidsAndLinkedParticlesReactionsInSerialPhase).
// 6. DETERMINISM: diffusion vectors come from a counter based hash (seed, step, particle id), the reaction in a sector uses the generator seeded with
//    (seed, step, sector), products get unique ids from the generator of their block (prefix = block index + 1, never reused), every order is fixed
//    (sorted ids, fixed order of neighbors). With the same Seed the result is bitwise identical for 1, 2, 64 or 256 threads.
//
// WHY ONE BIG VOXEL CUBE AND NOT A SEPARATE PIECE OF MEMORY FOR EVERY THREAD: the coloring already guarantees exclusive access, separate pieces would
// need halo copies and exchanges of voxels after every phase. WHY MAPS OF BLOCKS AND NOT OF THREADS: blocks are small and many (32768 for 1024^3),
// so any thread can take any block (load balance), migration is local, deterministic and does not depend on the number of threads.
//
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

// [VOXEL THREADS 2026-12] NEW: stages of one step: 0..7 - phases of blocks (one color each), 8..15 - phases of super blocks (only in steps which need them),
// 16 and 17 - two passes of migration of particles between blocks
constexpr UnsignedInt VoxelSpaceBlocksStageOfFirstSuperBlocksPhase = 8;
constexpr UnsignedInt VoxelSpaceBlocksStageOfMigrationPass1 = 16;
constexpr UnsignedInt VoxelSpaceBlocksStageOfMigrationPass2 = 17;
constexpr UnsignedInt NoSectorInVoxelSpaceBlock = std::numeric_limits<UnsignedInt>::max();
// unique ids of particles created in blocks: (block index + 1) << 44 | counter - so at most 2^20 - 1 blocks and 2^44 - 1 new particles per block
constexpr UnsignedInt MaximalNumberOfVoxelSpaceBlocks = (UnsignedInt{ 1 } << (64 - NumberOfBitsOfCounterInParticleUniqueIdCreatedInVoxelSpaceBlock)) - 1;
constexpr UniqueIdUInt64Type MaskOfCounterInParticleUniqueIdCreatedInVoxelSpaceBlock = (UniqueIdUInt64Type{ 1 } << NumberOfBitsOfCounterInParticleUniqueIdCreatedInVoxelSpaceBlock) - 1;

// [VOXEL THREADS 2026-12] NEW: SplitMix64 mixing function - a fast and good hash of 64 bits
static inline std::uint64_t MixBitsForVoxelSpaceBlocks(std::uint64_t Value)
{
    Value += 0x9E3779B97F4A7C15ULL;
    Value = (Value ^ (Value >> 30)) * 0xBF58476D1CE4E5B9ULL;
    Value = (Value ^ (Value >> 27)) * 0x94D049BB133111EBULL;
    return Value ^ (Value >> 31);
}

// [VOXEL THREADS 2026-12] NEW: hash of 4 values = counter based random number (always the same for the same seed, step and particle or sector, whichever thread computes it)
static inline std::uint64_t HashForVoxelSpaceBlocks(const std::uint64_t Value1, const std::uint64_t Value2, const std::uint64_t Value3, const std::uint64_t Value4)
{
    return MixBitsForVoxelSpaceBlocks(MixBitsForVoxelSpaceBlocks(MixBitsForVoxelSpaceBlocks(MixBitsForVoxelSpaceBlocks(Value1) ^ Value2) ^ Value3) ^ Value4);
}

// [VOXEL THREADS 2026-12] NEW: minimal and maximal coordinates of the voxels of a particle
static inline void GetBoundingBoxOfListOfVoxels(const ListOfVoxelsType& ListOfVoxels, UnsignedInt& MinX, UnsignedInt& MaxX, UnsignedInt& MinY, UnsignedInt& MaxY, UnsignedInt& MinZ, UnsignedInt& MaxZ)
{
    if (ListOfVoxels.empty() == true)
    {
        MinX = MaxX = MinY = MaxY = MinZ = MaxZ = 0;
        return;
    }

    PositionUInt16Type LocalMinX = ListOfVoxels.front().X, LocalMaxX = LocalMinX, LocalMinY = ListOfVoxels.front().Y, LocalMaxY = LocalMinY, LocalMinZ = ListOfVoxels.front().Z, LocalMaxZ = LocalMinZ;
    for (const auto& [X, Y, Z] : ListOfVoxels)
    {
        LocalMinX = std::min(LocalMinX, X); LocalMaxX = std::max(LocalMaxX, X);
        LocalMinY = std::min(LocalMinY, Y); LocalMaxY = std::max(LocalMaxY, Y);
        LocalMinZ = std::min(LocalMinZ, Z); LocalMaxZ = std::max(LocalMaxZ, Z);
    }

    MinX = LocalMinX; MaxX = LocalMaxX; MinY = LocalMinY; MaxY = LocalMaxY; MinZ = LocalMinZ; MaxZ = LocalMaxZ;
}

// [VOXEL THREADS 2026-12] NEW: size of a particle in voxels in every dimension (max - min + 1)
static inline void GetExtentOfListOfVoxels(const ListOfVoxelsType& ListOfVoxels, UnsignedInt& ExtentX, UnsignedInt& ExtentY, UnsignedInt& ExtentZ)
{
    if (ListOfVoxels.empty() == true)
    {
        ExtentX = ExtentY = ExtentZ = 0;
        return;
    }

    UnsignedInt MinX, MaxX, MinY, MaxY, MinZ, MaxZ;
    GetBoundingBoxOfListOfVoxels(ListOfVoxels, MinX, MaxX, MinY, MaxY, MinZ, MaxZ);

    ExtentX = MaxX - MinX + 1;
    ExtentY = MaxY - MinY + 1;
    ExtentZ = MaxZ - MinZ + 1;
}

// [VOXEL THREADS 2026-12] NEW: how far voxels of a new product of a kind can reach from the position chosen for it (decides in which level a reaction can be executed)
static inline void GetExtentOfProductForVoxelSpaceBlocks(const ListOfVoxelsType& ListOfVoxelsOfKind, const bool ProductPlacedInRandomPosition, UnsignedInt& ExtentX, UnsignedInt& ExtentY, UnsignedInt& ExtentZ)
{
    // a product placed in random position spreads from the chosen corner to the largest coordinate of the shape of its kind (kinds are normally
    // normalized to minimal coordinate 0, then it is the extent of the shape)
    UnsignedInt MinX, MaxX, MinY, MaxY, MinZ, MaxZ;
    GetBoundingBoxOfListOfVoxels(ListOfVoxelsOfKind, MinX, MaxX, MinY, MaxY, MinZ, MaxZ);

    if (ListOfVoxelsOfKind.empty() == true)
        ExtentX = ExtentY = ExtentZ = 0;
    else
    if (ProductPlacedInRandomPosition == true)
    {
        ExtentX = MaxX + 1; ExtentY = MaxY + 1; ExtentZ = MaxZ + 1;
    }
    else
    {
        ExtentX = MaxX - MinX + 1; ExtentY = MaxY - MinY + 1; ExtentZ = MaxZ - MinZ + 1;
    }
}

// [VOXEL THREADS 2026-12] NEW (with FIX of ERROR 3 OF 5): is the product number ProductIndex of the reaction placed in a random position in the sector? In the random mode
// always. In the determined mode only a product without its removed reactant (more products than removed reactants) - see MakeChemicalReaction.
static inline bool IsProductPlacedInRandomPositionForVoxelSpaceBlocks(const ChemicalReaction& ReactionObject, const UnsignedInt ProductIndex)
{
    if (CellEngineConfigDataObject.TypeOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles == CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInNewRandomPosition)
        return true;

    // one center for every removed reactant particle (EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction)
    UnsignedInt NumberOfRemovedReactants = 0;
    for (const auto& ReactantObject : ReactionObject.Reactants)
        if (ReactantObject.ToRemoveInReaction == true)
            NumberOfRemovedReactants += ReactantObject.Counter;

    return ProductIndex >= NumberOfRemovedReactants;
}

// [VOXEL THREADS 2026-12] NEW: SimulationSpaceSectorBounds from integer start (inclusive) and end (exclusive)
static inline SimulationSpaceSectorBounds MakeBoundsForVoxelSpaceBlocks(const UnsignedInt StartX, const UnsignedInt StartY, const UnsignedInt StartZ, const UnsignedInt EndX, const UnsignedInt EndY, const UnsignedInt EndZ)
{
    // End is exclusive here, in SimulationSpaceSectorBounds EndPos is inclusive (as in GenerateOneRandomReactionForSelectedSpace)
    SimulationSpaceSectorBounds Bounds{};
    Bounds.SetParameters(static_cast<RealType>(StartX), static_cast<RealType>(StartY), static_cast<RealType>(StartZ), static_cast<RealType>(EndX > StartX ? EndX - StartX : 0), static_cast<RealType>(EndY > StartY ? EndY - StartY : 0), static_cast<RealType>(EndZ > StartZ ? EndZ - StartZ : 0), static_cast<RealType>(EndX > StartX ? EndX - 1 : StartX), static_cast<RealType>(EndY > StartY ? EndY - 1 : StartY), static_cast<RealType>(EndZ > StartZ ? EndZ - 1 : StartZ));
    return Bounds;
}

// [VOXEL THREADS 2026-12] NEW: called by std::barrier on one thread when all threads have arrived (before they are released) - see ExecuteCompletionOfStageInVoxelSpaceBlocks
void VoxelSpaceBlocksBarrierCompletion::operator()() const noexcept
{
    Manager->ExecuteCompletionOfStageInVoxelSpaceBlocks();
}

// [VOXEL THREADS 2026-12] NEW: statistics of the last execution (moves, reactions, deferred work, migrations, times, errors) - e.g. to show in ImGui
const VoxelSpaceBlocksExecutionStatistics& CellEngineSimulationParallelTasksExecutionManager::GetStatisticsOfLastExecutionInVoxelSpaceBlocks() const
{
    static const VoxelSpaceBlocksExecutionStatistics EmptyStatistics{};
    return VoxelSpaceBlocksState != nullptr ? VoxelSpaceBlocksState->ExecutionStatistics : EmptyStatistics;
}

// [VOXEL THREADS 2026-12] NEW: index of the block containing a point (center of a particle), index = (bx * NumberOfBlocksY + by) * NumberOfBlocksZ + bz
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::GetIndexOfVoxelSpaceBlockForPoint(const vector3_Real32& Point) const
{
    const auto& State = *VoxelSpaceBlocksState;

    const auto ToCoordinate = [](const RealType Value){ return Value > 0 ? static_cast<UnsignedInt>(Value) : UnsignedInt{ 0 }; };

    const UnsignedInt BlockXIndex = std::min(ToCoordinate(Point.X) / State.SizeOfBlockX, State.NumberOfBlocksX - 1);
    const UnsignedInt BlockYIndex = std::min(ToCoordinate(Point.Y) / State.SizeOfBlockY, State.NumberOfBlocksY - 1);
    const UnsignedInt BlockZIndex = std::min(ToCoordinate(Point.Z) / State.SizeOfBlockZ, State.NumberOfBlocksZ - 1);

    return (BlockXIndex * State.NumberOfBlocksY + BlockYIndex) * State.NumberOfBlocksZ + BlockZIndex;
}

// [VOXEL THREADS 2026-12] NEW: index of the reaction sector inside a block containing a point, or NoSectorInVoxelSpaceBlock when the point is outside of the block
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::GetIndexOfSectorInVoxelSpaceBlockForPoint(const VoxelSpaceBlockForThreads& Block, const vector3_Real32& Point) const
{
    const auto& State = *VoxelSpaceBlocksState;

    if (Point.X < static_cast<RealType>(Block.StartX) || Point.X >= static_cast<RealType>(Block.EndX) || Point.Y < static_cast<RealType>(Block.StartY) || Point.Y >= static_cast<RealType>(Block.EndY) || Point.Z < static_cast<RealType>(Block.StartZ) || Point.Z >= static_cast<RealType>(Block.EndZ))
        return NoSectorInVoxelSpaceBlock;

    const UnsignedInt SectorXIndex = std::min((static_cast<UnsignedInt>(Point.X) - Block.StartX) / State.SizeOfSectorX, State.NumberOfSectorsInBlockX - 1);
    const UnsignedInt SectorYIndex = std::min((static_cast<UnsignedInt>(Point.Y) - Block.StartY) / State.SizeOfSectorY, State.NumberOfSectorsInBlockY - 1);
    const UnsignedInt SectorZIndex = std::min((static_cast<UnsignedInt>(Point.Z) - Block.StartZ) / State.SizeOfSectorZ, State.NumberOfSectorsInBlockZ - 1);

    return (SectorXIndex * State.NumberOfSectorsInBlockY + SectorYIndex) * State.NumberOfSectorsInBlockZ + SectorZIndex;
}

// [VOXEL THREADS 2026-12] NEW: bounds of one reaction sector of a block (EndPos inclusive as in ActualSimulationSpaceSectorBoundsObject) - products of its reaction are placed in it
SimulationSpaceSectorBounds CellEngineSimulationParallelTasksExecutionManager::GetBoundsOfSectorInVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block, const UnsignedInt SectorIndexInBlock) const
{
    const auto& State = *VoxelSpaceBlocksState;

    const UnsignedInt SectorZIndex = SectorIndexInBlock % State.NumberOfSectorsInBlockZ;
    const UnsignedInt SectorYIndex = (SectorIndexInBlock / State.NumberOfSectorsInBlockZ) % State.NumberOfSectorsInBlockY;
    const UnsignedInt SectorXIndex = SectorIndexInBlock / (State.NumberOfSectorsInBlockZ * State.NumberOfSectorsInBlockY);

    const UnsignedInt StartX = Block.StartX + SectorXIndex * State.SizeOfSectorX;
    const UnsignedInt StartY = Block.StartY + SectorYIndex * State.SizeOfSectorY;
    const UnsignedInt StartZ = Block.StartZ + SectorZIndex * State.SizeOfSectorZ;

    return MakeBoundsForVoxelSpaceBlocks(StartX, StartY, StartZ, std::min(StartX + State.SizeOfSectorX, Block.EndX), std::min(StartY + State.SizeOfSectorY, Block.EndY), std::min(StartZ + State.SizeOfSectorZ, Block.EndZ));
}

// [VOXEL THREADS 2026-12] NEW: exclusive region of a block = block + halo (block size / 2) in every direction, cut to the space; regions of blocks of one color never overlap
SimulationSpaceSectorBounds CellEngineSimulationParallelTasksExecutionManager::GetAllowedRegionOfVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block) const
{
    const auto& State = *VoxelSpaceBlocksState;

    return MakeBoundsForVoxelSpaceBlocks(Block.StartX > State.HaloOfBlockX ? Block.StartX - State.HaloOfBlockX : 0, Block.StartY > State.HaloOfBlockY ? Block.StartY - State.HaloOfBlockY : 0, Block.StartZ > State.HaloOfBlockZ ? Block.StartZ - State.HaloOfBlockZ : 0, std::min(Block.EndX + State.HaloOfBlockX, State.SizeOfSpace), std::min(Block.EndY + State.HaloOfBlockY, State.SizeOfSpace), std::min(Block.EndZ + State.HaloOfBlockZ, State.SizeOfSpace));
}

// [VOXEL THREADS 2026-12] NEW: exclusive region of a super block = super block + halo (super block size / 2), cut to the space
SimulationSpaceSectorBounds CellEngineSimulationParallelTasksExecutionManager::GetAllowedRegionOfVoxelSpaceSuperBlock(const UnsignedInt SuperBlockIndex) const
{
    const auto& State = *VoxelSpaceBlocksState;

    // blocks of a super block are sorted by index, so the first has the smallest and the last the largest coordinates
    const auto& FirstBlock = State.Blocks[State.BlocksOfSuperBlock[SuperBlockIndex].front()];
    const auto& LastBlock = State.Blocks[State.BlocksOfSuperBlock[SuperBlockIndex].back()];

    return MakeBoundsForVoxelSpaceBlocks(FirstBlock.StartX > State.HaloOfSuperBlockX ? FirstBlock.StartX - State.HaloOfSuperBlockX : 0, FirstBlock.StartY > State.HaloOfSuperBlockY ? FirstBlock.StartY - State.HaloOfSuperBlockY : 0, FirstBlock.StartZ > State.HaloOfSuperBlockZ ? FirstBlock.StartZ - State.HaloOfSuperBlockZ : 0, std::min(LastBlock.EndX + State.HaloOfSuperBlockX, State.SizeOfSpace), std::min(LastBlock.EndY + State.HaloOfSuperBlockY, State.SizeOfSpace), std::min(LastBlock.EndZ + State.HaloOfSuperBlockZ, State.SizeOfSpace));
}

// [VOXEL THREADS 2026-12] NEW: the whole space as the region - used in the serial phase, when only one thread works
SimulationSpaceSectorBounds CellEngineSimulationParallelTasksExecutionManager::GetWholeVoxelSpaceAsAllowedRegion() const
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;
    return MakeBoundsForVoxelSpaceBlocks(0, 0, 0, SizeOfSpace, SizeOfSpace, SizeOfSpace);
}

// [VOXEL THREADS 2026-12] NEW: level in which a particle (or a new product) of a given size can be processed safely: 1 - blocks, 2 - super blocks, 3 - serial phase
// [VOXEL THREADS 2026-12] CHANGED (with FIX of ERROR 3 OF 5): the last parameter tells directly whether the extent is of a new product placed in a random position
// (before: ExtentOfNewProduct + global mode of placing) - in the determined mode a product without its removed reactant is placed randomly now
std::uint8_t CellEngineSimulationParallelTasksExecutionManager::GetRequiredLevelOfVoxelsExtentInVoxelSpaceBlocks(const UnsignedInt ExtentX, const UnsignedInt ExtentY, const UnsignedInt ExtentZ, const bool ExtentOfNewProductPlacedInRandomPosition) const
{
    const auto& State = *VoxelSpaceBlocksState;

    // Particle (or product placed at the center of a reactant): its center is in the block, its voxels are at most Extent / 2 voxels from the center
    // and it moves by 1 voxel - so Extent / 2 + 1 <= Halo. Product placed in random position: its corner is anywhere in the sector (inside the block)
    // and its voxels spread Extent - 1 voxels from the corner - so Extent - 1 <= Halo.
    const auto Fits = [ExtentOfNewProductPlacedInRandomPosition](const UnsignedInt Extent, const UnsignedInt Halo)
    {
        return ExtentOfNewProductPlacedInRandomPosition == true ? (Extent <= Halo + 1) : (Extent / 2 + 1 <= Halo);
    };

    if (Fits(ExtentX, State.HaloOfBlockX) == true && Fits(ExtentY, State.HaloOfBlockY) == true && Fits(ExtentZ, State.HaloOfBlockZ) == true)
        return VoxelSpaceBlocksLevelOfBlocks;
    if (Fits(ExtentX, State.HaloOfSuperBlockX) == true && Fits(ExtentY, State.HaloOfSuperBlockY) == true && Fits(ExtentZ, State.HaloOfSuperBlockZ) == true)
        return VoxelSpaceBlocksLevelOfSuperBlocks;

    return VoxelSpaceBlocksLevelOfSerialPhase;
}

// [VOXEL THREADS 2026-12] NEW: DNA / RNA or a particle linked with other particles - its reactions may change particles far from the sector
static inline bool IsParticleNucleicAcidOrLinkedForVoxelSpaceBlocks(const Particle& ParticleObject)
{
    return CellEngineUseful::IsDNAorRNA(ParticleObject.ParticleKindId) == true || ParticleObject.Prev != nullptr || ParticleObject.Next != nullptr || ParticleObject.PairedNucleotidePtr != nullptr || ParticleObject.LinkedParticlesPointersList.empty() == false;
}

// [VOXEL THREADS 2026-12] NEW: level required by a particle - by its size, and as a candidate for a reaction also by its links (option NucleicAcidsAndLinkedParticlesReactionsInSerialPhase)
std::uint8_t CellEngineSimulationParallelTasksExecutionManager::GetRequiredLevelOfParticleInVoxelSpaceBlocks(const Particle& ParticleObject, const bool ParticleIsCandidateForReaction) const
{
    if (ParticleIsCandidateForReaction == true && VoxelSpaceBlocksOptions.NucleicAcidsAndLinkedParticlesReactionsInSerialPhase == true && (IsParticleNucleicAcidOrLinkedForVoxelSpaceBlocks(ParticleObject) == true || (ParticleObject.ParticleKindId < KindsWhoseReactionsWalkChains.size() && KindsWhoseReactionsWalkChains[ParticleObject.ParticleKindId] != 0)))
        return VoxelSpaceBlocksLevelOfSerialPhase;

    UnsignedInt ExtentX, ExtentY, ExtentZ;
    GetExtentOfListOfVoxels(ParticleObject.ListOfVoxels, ExtentX, ExtentY, ExtentZ);

    return GetRequiredLevelOfVoxelsExtentInVoxelSpaceBlocks(ExtentX, ExtentY, ExtentZ, false);
}

// [VOXEL THREADS 2026-12] NEW: seed of the random generator for one sector in one step and level - the same whichever thread executes the sector
std::uint64_t CellEngineSimulationParallelTasksExecutionManager::GetSeedForSectorOfVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block, const UnsignedInt SectorIndexInBlock, const std::uint8_t Level) const
{
    const auto& State = *VoxelSpaceBlocksState;
    return HashForVoxelSpaceBlocks(State.Seed, State.GlobalStepCounter, (static_cast<std::uint64_t>(Block.BlockIndex) << 20) ^ SectorIndexInBlock, 0x5EC7000ULL + Level);
}

// [VOXEL THREADS 2026-12] NEW: random diffusion vector of a particle in the current step - each of 27 vectors from {-1, 0, 1}^3 with the same probability
std::tuple<SignedInt, SignedInt, SignedInt> CellEngineSimulationParallelTasksExecutionManager::GetDiffusionVectorOfParticleInVoxelSpaceBlocks(const UniqueIdUInt64Type ParticleUniqueId, const UniqueIdUInt32Type ParticleKindId) const
{
    const auto& State = *VoxelSpaceBlocksState;

    // counter based random number: the same vector for the same (seed, step, particle) whichever thread moves the particle and whenever it does it
    // [DIFFUSION 2026-12] NEW: the step of time belongs to the FASTEST particle of the cell, so every other particle has to stand still in
    // some of the steps. A particle of radius r has the diffusion coefficient kT / (6 pi eta r), so it is slower than the fastest particle
    // by exactly the ratio of the radii, and it hops in that fraction of the steps. DNA and ribosomes get a probability of zero, which is
    // the assumption the user asked for: both strands of the chromosome do not move at all, and a ribosome at work does not either.
    // The draw uses the same counter based hash as the direction, with another constant, so it is still the same for the same
    // (seed, step, particle) whichever thread moves the particle, and the results stay bit identical between any number of threads.
    if (HopThresholdsOfParticlesKinds.empty() == false)
    {
        const std::uint32_t HopThreshold = GetHopThresholdOfParticleKind(ParticleKindId);

        if (HopThreshold == 0)
            return { 0, 0, 0 };

        if (HopThreshold != std::numeric_limits<std::uint32_t>::max() && static_cast<std::uint32_t>(HashForVoxelSpaceBlocks(State.Seed, State.GlobalStepCounter, ParticleUniqueId, 0x40B1102DULL)) >= HopThreshold)
            return { 0, 0, 0 };
    }

    const std::uint64_t Direction = HashForVoxelSpaceBlocks(State.Seed, State.GlobalStepCounter, ParticleUniqueId, 0xD1FF0510ULL) % 27;

    return { static_cast<SignedInt>(Direction % 3) - 1, static_cast<SignedInt>((Direction / 3) % 3) - 1, static_cast<SignedInt>(Direction / 9) - 1 };
}

// [DIFFUSION 2026-12] NEW
std::uint32_t CellEngineSimulationParallelTasksExecutionManager::GetHopThresholdOfParticleKind(const UniqueIdUInt32Type ParticleKindId) const
{
    return ParticleKindId < HopThresholdsOfParticlesKinds.size() ? HopThresholdsOfParticlesKinds[ParticleKindId] : std::numeric_limits<std::uint32_t>::max();
}

// [DIFFUSION 2026-12] NEW: filled once, before the first execution, from the radius which every kind of particle has
// [REACTIONS WHICH WALK A CHAIN 2026-12] NEW: A particle was sent to the serial phase only when IT was a nucleic acid or was linked. That
// rule misses the case which matters most. A polymerase which has not yet docked carries no link at all and is not a nucleic acid, so it
// looked like an ordinary protein and reacted in the parallel phase - but the reaction it takes part in READS AND WRITES ALONG THE CHAIN OF
// DNA, by following Next and Prev, and that chain runs wherever it likes, including into the region which belongs to another thread. That is
// how a thread came to write outside its exclusive region as soon as the four reactions of transcription and of translation were registered.
//
// The decision therefore has to be made from THE REACTIONS A KIND CAN TAKE PART IN, not only from the particle in front of us. A kind is
// marked here if any of its reactions names the identifier of DNA or of RNA among its ingredients or its products, or if the reaction has a
// special function, because a special function is free to walk the chain in any direction. The whole list of kinds is examined ONCE, before
// the simulation starts, and the answer is kept in a flat table indexed by the identifier of the kind, so the hot path costs one reading of
// one byte and no search at all.
void CellEngineSimulationParallelTasksExecutionManager::PrepareKindsWhoseReactionsWalkChainsForVoxelSpaceBlocks()
{
    try
    {
        KindsWhoseReactionsWalkChains.clear();

        UniqueIdUInt32Type HighestParticleKindId = 0;

        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            HighestParticleKindId = std::max<UniqueIdUInt32Type>(HighestParticleKindId, ParticleKindObject.second.ParticleKindId);

        KindsWhoseReactionsWalkChains.assign(HighestParticleKindId + 1, static_cast<std::uint8_t>(0));

        const auto ReactionTouchesNucleicAcidOrWalksChain = [](const ChemicalReaction& ReactionObject)
        {
            if (ReactionObject.SpecialReactionFunction != nullptr)
                return true;

            const auto IngredientOrProductIsNucleicAcid = [](const ParticleKindForChemicalReaction& ParticleKindForReactionObject)
            {
                return CellEngineUseful::IsDNAorRNA(ParticleKindForReactionObject.ParticleKindId) == true || ParticleKindForReactionObject.SequenceStr.empty() == false;
            };

            return std::ranges::any_of(ReactionObject.Reactants, IngredientOrProductIsNucleicAcid) == true || std::ranges::any_of(ReactionObject.Products, IngredientOrProductIsNucleicAcid) == true;
        };

        UnsignedInt NumberOfKindsMarked = 0;

        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds | std::views::values)
        {
            if (ParticleKindObject.ParticleKindId >= KindsWhoseReactionsWalkChains.size())
                continue;

            for (const UnsignedInt IdOfAssociatedReaction : ParticleKindObject.AssociatedChemicalReactions)
                if (ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.contains(IdOfAssociatedReaction) == true && ReactionTouchesNucleicAcidOrWalksChain(ChemicalReactionsManagerObject.ChemicalReactions[ChemicalReactionsManagerObject.ChemicalReactionsPosFromId[IdOfAssociatedReaction]]) == true)
                {
                    KindsWhoseReactionsWalkChains[ParticleKindObject.ParticleKindId] = 1;
                    NumberOfKindsMarked++;

                    break;
                }
        }

        LoggersManagerObject.Log(STREAM("KINDS WHOSE REACTIONS WALK A CHAIN OF NUCLEIC ACID PREPARED: kinds marked for the serial phase = " << NumberOfKindsMarked << " of " << ParticlesKindsManagerObject.ParticlesKinds.size()));
    }
    CATCH("preparing kinds whose reactions walk chains for voxel space blocks")
}

void CellEngineSimulationParallelTasksExecutionManager::PrepareHopProbabilitiesOfParticlesKindsForVoxelSpaceBlocks()
{
    try
    {
        HopThresholdsOfParticlesKinds.clear();

        if (CellEngineConfigDataObject.UseHopProbabilitiesOfParticlesKindsInVoxelSpace == false)
            return;

        UniqueIdUInt32Type HighestParticleKindId = 0;

        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            HighestParticleKindId = std::max<UniqueIdUInt32Type>(HighestParticleKindId, ParticleKindObject.second.ParticleKindId);

        HopThresholdsOfParticlesKinds.assign(HighestParticleKindId + 1, std::numeric_limits<std::uint32_t>::max());

        // the smallest radius in the cell belongs to a metabolite and that particle hops at every step
        const double SmallestRadiusInNanometres = CellEngineParticlesPhysicalSizesInVoxelSpace::RadiusOfMetaboliteInNm;

        UnsignedInt NumberOfKindsWhichNeverHop = 0;
        UnsignedInt NumberOfKindsWhichHopSometimes = 0;

        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
        {
            ParticlesTypes ParticleTypeOfKind = ParticlesTypes::Other;

            if (ParticleKindObject.second.ParticleKindSpecialDataSector.empty() == false)
                ParticleTypeOfKind = ParticleKindObject.second.ParticleKindSpecialDataSector[0].ParticleType;

            if (ParticleTypeOfKind == ParticlesTypes::DNANucleotide || ParticleTypeOfKind == ParticlesTypes::Ribosome)
            {
                HopThresholdsOfParticlesKinds[ParticleKindObject.second.ParticleKindId] = 0;
                NumberOfKindsWhichNeverHop++;

                continue;
            }

            const double RadiusOfKindInNanometres = CellEngineParticlesPhysicalSizesInVoxelSpace::GetRadiusInNanometresOfParticleOfType(ParticleTypeOfKind, 0);

            if (RadiusOfKindInNanometres <= SmallestRadiusInNanometres)
                continue;

            const double ProbabilityOfHop = SmallestRadiusInNanometres / RadiusOfKindInNanometres;

            HopThresholdsOfParticlesKinds[ParticleKindObject.second.ParticleKindId] = static_cast<std::uint32_t>(ProbabilityOfHop * static_cast<double>(std::numeric_limits<std::uint32_t>::max()));
            NumberOfKindsWhichHopSometimes++;
        }

        LoggersManagerObject.Log(STREAM("HOP PROBABILITIES OF PARTICLES KINDS PREPARED: kinds which never hop = " << NumberOfKindsWhichNeverHop << " kinds which hop only in some steps = " << NumberOfKindsWhichHopSometimes << " kinds which hop in every step = " << (ParticlesKindsManagerObject.ParticlesKinds.size() - NumberOfKindsWhichNeverHop - NumberOfKindsWhichHopSometimes)));
    }
    CATCH("preparing hop probabilities of particles kinds for voxel space blocks")
}

// [VOXEL THREADS 2026-12] NEW: saves the reaction of a sector for the super blocks phases (RequiredLevel 2) or for the serial phase (3);
// ReactionIdNum = reaction already chosen, or NoChosenReactionInVoxelSpaceBlockSector when the reaction will be chosen later
void CellEngineSimulationParallelTasksExecutionManager::DeferReactionOfSectorOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block, const UnsignedInt SectorIndexInBlock, const UnsignedInt ReactionIdNum, const std::uint8_t RequiredLevel, VoxelSpaceBlocksWorkerData& WorkerData)
{
    const UnsignedInt ListIndex = GetIndexOfListOfDeferredWorkForLevel(RequiredLevel);

    Block.DeferredReactions[ListIndex].emplace_back(DeferredReactionInVoxelSpaceBlockSector{ .SectorIndexInBlock = SectorIndexInBlock, .ReactionIdNum = ReactionIdNum });
    MarkThatDeferredWorkExistsForLevel(RequiredLevel);

    if (ListIndex == 0)
        WorkerData.ReactionsDeferredToSuperBlocks++;
    else
        WorkerData.ReactionsDeferredToSerialPhase++;
}

// [VOXEL THREADS 2026-12] NEW: saves the diffusion move of a too large particle for the super blocks phases (RequiredLevel 2) or for the serial phase (3)
void CellEngineSimulationParallelTasksExecutionManager::DeferDiffusionOfParticleOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block, const UniqueIdUInt64Type ParticleUniqueId, const std::uint8_t RequiredLevel, VoxelSpaceBlocksWorkerData& WorkerData)
{
    const UnsignedInt ListIndex = GetIndexOfListOfDeferredWorkForLevel(RequiredLevel);

    Block.DeferredDiffusion[ListIndex].emplace_back(ParticleUniqueId);
    MarkThatDeferredWorkExistsForLevel(RequiredLevel);

    if (ListIndex == 0)
        WorkerData.DiffusionDeferredToSuperBlocks++;
    else
        WorkerData.DiffusionDeferredToSerialPhase++;
}

// [VOXEL THREADS 2026-12] NEW: prepares the simulation space object of a worker thread to process one block (details inside)
void CellEngineSimulationParallelTasksExecutionManager::BeginProcessingOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const SimulationSpaceSectorBounds& AllowedRegion)
{
    // O(1): the map of particles of the block and its generator of unique ids are swapped into the simulation space object of the worker, so its
    // GetParticles(), GetParticleFromUniqueId(), AddNewParticle(), GetNewFreeParticleUniqueId() and GetBoundsForThreadSector() work on the block
    // and the whole existing code of chemical reactions works without any change
    std::swap(WorkerSimulationSpace.ParticlesForThreads, Block.Particles);
    std::swap(WorkerSimulationSpace.ParticleUniqueIdGenerator, Block.ParticleUniqueIdGenerator);
    WorkerSimulationSpace.SetProcessingOfVoxelSpaceBlock(true, AllowedRegion);
}

// [VOXEL THREADS 2026-12] NEW: gives the map of particles and the generator of unique ids back to the block and switches off the exclusive region
void CellEngineSimulationParallelTasksExecutionManager::EndProcessingOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block)
{
    WorkerSimulationSpace.SetProcessingOfVoxelSpaceBlock(false, GetWholeVoxelSpaceAsAllowedRegion());
    std::swap(WorkerSimulationSpace.ParticleUniqueIdGenerator, Block.ParticleUniqueIdGenerator);
    std::swap(WorkerSimulationSpace.ParticlesForThreads, Block.Particles);
}

// [VOXEL THREADS 2026-12] NEW: sorted unique ids of particles of the block whose centers lie in the given sector = candidates for a reaction in this sector
void CellEngineSimulationParallelTasksExecutionManager::CollectParticlesOfSectorOfVoxelSpaceBlock(const ParticlesDetailedContainer<Particle>& ParticlesOfBlock, const VoxelSpaceBlockForThreads& Block, const UnsignedInt SectorIndexInBlock, std::vector<UniqueIdUInt64Type>& ParticlesInSector) const
{
    ParticlesInSector.clear();

    for (const auto& [ParticleUniqueId, ParticleObject] : ParticlesOfBlock)
        if (ParticleUniqueId != 0 && ParticleUniqueId == ParticleObject.ParticleUniqueId && ParticleObject.ListOfVoxels.empty() == false)
            if (GetIndexOfSectorInVoxelSpaceBlockForPoint(Block, ParticleObject.Center) == SectorIndexInBlock)
                ParticlesInSector.emplace_back(ParticleUniqueId);

    std::ranges::sort(ParticlesInSector);
}

// [VOXEL THREADS 2026-12] NEW: reactions are executed in this simulation (type of simulation is not "only diffusion")
bool CellEngineSimulationParallelTasksExecutionManager::AreChemicalReactionsExecutedInSimulation()
{
    return CellEngineConfigDataObject.TypeOfSimulation != CellEngineConfigData::TypesOfSimulation::OnlyDiffusion;
}

// [VOXEL THREADS 2026-12] NEW: diffusion is executed in this simulation (type of simulation is not "only reactions")
bool CellEngineSimulationParallelTasksExecutionManager::IsDiffusionExecutedInSimulation()
{
    return CellEngineConfigDataObject.TypeOfSimulation != CellEngineConfigData::TypesOfSimulation::OnlyReactions;
}

// [VOXEL THREADS 2026-12] NEW: buffers of reactions and diffusion deferred by this block to super blocks phases and to the serial phase are emptied
void CellEngineSimulationParallelTasksExecutionManager::ClearDeferredWorkOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block)
{
    for (auto& DeferredReactionsList : Block.DeferredReactions)
        DeferredReactionsList.clear();
    for (auto& DeferredDiffusionList : Block.DeferredDiffusion)
        DeferredDiffusionList.clear();
}

// [VOXEL THREADS 2026-12] NEW: lists of candidates of every sector and the list of particles to diffuse are emptied before the one pass over particles of a block
void CellEngineSimulationParallelTasksExecutionManager::ClearBuffersOfSectorsAndOfDiffusionOfWorker(VoxelSpaceBlocksWorkerData& WorkerData) const
{
    const auto& State = *VoxelSpaceBlocksState;

    for (UnsignedInt SectorIndex = 0; SectorIndex < State.NumberOfSectorsInBlockX * State.NumberOfSectorsInBlockY * State.NumberOfSectorsInBlockZ; SectorIndex++)
    {
        WorkerData.ParticlesInSectorsOfBlock[SectorIndex].clear();
        WorkerData.RequiredLevelOfSectorsOfBlock[SectorIndex] = VoxelSpaceBlocksLevelOfBlocks;
    }

    WorkerData.ParticlesToDiffuse.clear();
}

// [VOXEL THREADS DNA 2026-12] NEW: a complex of linked particles larger than this is not handled as one body in the parallel phases
static constexpr UnsignedInt MaximalNumberOfParticlesInLinkedGroupForVoxelSpaceBlocks = 64;

// [VOXEL THREADS DNA 2026-12] NEW: all particles linked with this particle, through links of links (LinkedParticlesPointersList of every particle found).
// false = the group is larger than the limit above and is not collected. The buffer belongs to the worker, so no memory is allocated during the execution.
static bool CollectLinkedGroupOfParticleForVoxelSpaceBlocks(Particle& ParticleObject, std::vector<Particle*>& GroupOfLinkedParticles)
{
    GroupOfLinkedParticles.clear();
    GroupOfLinkedParticles.emplace_back(&ParticleObject);

    for (UnsignedInt IndexOfParticleInGroup = 0; IndexOfParticleInGroup < GroupOfLinkedParticles.size(); IndexOfParticleInGroup++)
        for (Particle* LinkedParticleObject : GroupOfLinkedParticles[IndexOfParticleInGroup]->LinkedParticlesPointersList)
            if (LinkedParticleObject != nullptr && std::ranges::find(GroupOfLinkedParticles, LinkedParticleObject) == GroupOfLinkedParticles.end())
            {
                if (GroupOfLinkedParticles.size() >= MaximalNumberOfParticlesInLinkedGroupForVoxelSpaceBlocks)
                    return false;

                GroupOfLinkedParticles.emplace_back(LinkedParticleObject);
            }

    return true;
}

// [VOXEL THREADS DNA 2026-12] NEW: the bounding box of a particle is extended by all particles linked with it, because the whole complex is moved as one body
// and the exclusive region of its level must hold all of it
static void ExtendBoundingBoxByLinkedGroupOfParticleForVoxelSpaceBlocks(Particle& ParticleObject, std::vector<Particle*>& GroupOfLinkedParticles, UnsignedInt& MinX, UnsignedInt& MaxX, UnsignedInt& MinY, UnsignedInt& MaxY, UnsignedInt& MinZ, UnsignedInt& MaxZ)
{
    if (CollectLinkedGroupOfParticleForVoxelSpaceBlocks(ParticleObject, GroupOfLinkedParticles) == false)
    {
        MinX = 0, MinY = 0, MinZ = 0;
        MaxX = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension - 1, MaxY = MaxX, MaxZ = MaxX;

        return;
    }

    for (const Particle* ParticleOfGroup : GroupOfLinkedParticles)
    {
        UnsignedInt MinXOfParticle, MaxXOfParticle, MinYOfParticle, MaxYOfParticle, MinZOfParticle, MaxZOfParticle;
        GetBoundingBoxOfListOfVoxels(ParticleOfGroup->ListOfVoxels, MinXOfParticle, MaxXOfParticle, MinYOfParticle, MaxYOfParticle, MinZOfParticle, MaxZOfParticle);

        MinX = std::min(MinX, MinXOfParticle), MaxX = std::max(MaxX, MaxXOfParticle);
        MinY = std::min(MinY, MinYOfParticle), MaxY = std::max(MaxY, MaxYOfParticle);
        MinZ = std::min(MinZ, MinZOfParticle), MaxZ = std::max(MaxZ, MaxZOfParticle);
    }
}

// [VOXEL THREADS 2026-12] NEW: level required by the size of one particle of a block (1 - blocks, 2 - super blocks, 3 - serial phase).
// SAFETY: the exclusive region is valid only for particles whose voxels lie around a center inside the block. If some code changed voxels
// of a particle without its center, the center is corrected here and a particle outside the block is left to the serial phase.
// [VOXEL THREADS DNA 2026-12] CHANGED: for a particle linked with other particles the whole complex decides the level, because it is moved as one body.
std::uint8_t CellEngineSimulationParallelTasksExecutionManager::GetRequiredLevelOfParticleOfVoxelSpaceBlockAndCorrectItsCenter(const VoxelSpaceBlockForThreads& Block, Particle& ParticleObject, VoxelSpaceBlocksWorkerData& WorkerData) const
{
    UnsignedInt MinX, MaxX, MinY, MaxY, MinZ, MaxZ;
    GetBoundingBoxOfListOfVoxels(ParticleObject.ListOfVoxels, MinX, MaxX, MinY, MaxY, MinZ, MaxZ);

    const vector3_Real32 CenterOfVoxels{ .X = static_cast<RealType>(MinX + (MaxX - MinX) / 2), .Y = static_cast<RealType>(MinY + (MaxY - MinY) / 2), .Z = static_cast<RealType>(MinZ + (MaxZ - MinZ) / 2) };
    if ((CenterOfVoxels == ParticleObject.Center) == false)
    {
        ParticleObject.Center = CenterOfVoxels;
        WorkerData.CentersCorrected++;
    }

    const bool CenterInBlock = (MinX + (MaxX - MinX) / 2 >= Block.StartX && MinX + (MaxX - MinX) / 2 < Block.EndX && MinY + (MaxY - MinY) / 2 >= Block.StartY && MinY + (MaxY - MinY) / 2 < Block.EndY && MinZ + (MaxZ - MinZ) / 2 >= Block.StartZ && MinZ + (MaxZ - MinZ) / 2 < Block.EndZ);

    // the center of the particle itself decides which block owns it, but the size of the whole complex decides which exclusive region is needed
    if (ParticleObject.LinkedParticlesPointersList.empty() == false)
        ExtendBoundingBoxByLinkedGroupOfParticleForVoxelSpaceBlocks(ParticleObject, WorkerData.GroupOfLinkedParticles, MinX, MaxX, MinY, MaxY, MinZ, MaxZ);

    return (CenterInBlock == true ? GetRequiredLevelOfVoxelsExtentInVoxelSpaceBlocks(MaxX - MinX + 1, MaxY - MinY + 1, MaxZ - MinZ + 1, false) : VoxelSpaceBlocksLevelOfSerialPhase);
}

// [VOXEL THREADS 2026-12] NEW: one particle is added as a candidate of the sector of its center and the level required by this sector is raised when necessary
// (nucleic acids and linked particles react in the serial phase when the option is set)
void CellEngineSimulationParallelTasksExecutionManager::AddParticleOfVoxelSpaceBlockToSectorForChemicalReactions(const VoxelSpaceBlockForThreads& Block, const UniqueIdUInt64Type ParticleUniqueId, const Particle& ParticleObject, const std::uint8_t RequiredLevelOfExtent, VoxelSpaceBlocksWorkerData& WorkerData) const
{
    const UnsignedInt SectorIndex = GetIndexOfSectorInVoxelSpaceBlockForPoint(Block, ParticleObject.Center);
    if (SectorIndex == NoSectorInVoxelSpaceBlock)
        return;

    WorkerData.ParticlesInSectorsOfBlock[SectorIndex].emplace_back(ParticleUniqueId);

    const std::uint8_t RequiredLevelForReaction = (VoxelSpaceBlocksOptions.NucleicAcidsAndLinkedParticlesReactionsInSerialPhase == true && IsParticleNucleicAcidOrLinkedForVoxelSpaceBlocks(ParticleObject) == true) ? VoxelSpaceBlocksLevelOfSerialPhase : RequiredLevelOfExtent;
    WorkerData.RequiredLevelOfSectorsOfBlock[SectorIndex] = std::max(WorkerData.RequiredLevelOfSectorsOfBlock[SectorIndex], RequiredLevelForReaction);
}

// [VOXEL THREADS 2026-12] NEW: ONE PASS over particles of the block - sector of every particle, level required by its size (and links), list of particles to diffuse
void CellEngineSimulationParallelTasksExecutionManager::CollectParticlesOfVoxelSpaceBlockToSectorsAndToListOfDiffusion(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, const VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData) const
{
    const bool ReactionsInSimulation = AreChemicalReactionsExecutedInSimulation();
    const bool DiffusionInSimulation = IsDiffusionExecutedInSimulation();

    ClearBuffersOfSectorsAndOfDiffusionOfWorker(WorkerData);

    for (auto& [ParticleUniqueId, ParticleObject] : WorkerSimulationSpace.ParticlesForThreads)
        if (ParticleUniqueId != 0 && ParticleUniqueId == ParticleObject.ParticleUniqueId && ParticleObject.ListOfVoxels.empty() == false)
        {
            const std::uint8_t RequiredLevelOfExtent = GetRequiredLevelOfParticleOfVoxelSpaceBlockAndCorrectItsCenter(Block, ParticleObject, WorkerData);

            if (ReactionsInSimulation == true)
                AddParticleOfVoxelSpaceBlockToSectorForChemicalReactions(Block, ParticleUniqueId, ParticleObject, RequiredLevelOfExtent, WorkerData);

            if (DiffusionInSimulation == true && CellEngineUseful::IsDNA(ParticleObject.ParticleKindId) == false)
                WorkerData.ParticlesToDiffuse.emplace_back(ParticleUniqueId, RequiredLevelOfExtent);
        }
}

// [VOXEL THREADS 2026-12] NEW: one random reaction in one sector of a block (as GenerateOneRandomReactionForSelectedSpace for this sector), deferred when the sector
// or the chosen reaction needs a higher level
void CellEngineSimulationParallelTasksExecutionManager::ExecuteOneRandomChemicalReactionInSectorOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const UnsignedInt SectorIndex, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& ParticlesOfBlock = WorkerSimulationSpace.ParticlesForThreads;
    auto& ParticlesInSector = WorkerData.ParticlesInSectorsOfBlock[SectorIndex];

    // a reaction in a former sector erases only its own reactants, but a special reaction function might erase other particles of the block
    std::erase_if(ParticlesInSector, [&ParticlesOfBlock](const UniqueIdUInt64Type ParticleUniqueId){ return ParticlesOfBlock.contains(ParticleUniqueId) == false; });
    if (ParticlesInSector.empty() == true)
        return;

    std::ranges::sort(ParticlesInSector);

    WorkerData.ReactionSectorsTried++;

    if (WorkerData.RequiredLevelOfSectorsOfBlock[SectorIndex] > VoxelSpaceBlocksLevelOfBlocks)
    {
        DeferReactionOfSectorOfVoxelSpaceBlock(Block, SectorIndex, NoChosenReactionInVoxelSpaceBlockSector, WorkerData.RequiredLevelOfSectorsOfBlock[SectorIndex], WorkerData);
        return;
    }

    WorkerSimulationSpace.RandomGeneratorSetSeed(GetSeedForSectorOfVoxelSpaceBlock(Block, SectorIndex, VoxelSpaceBlocksLevelOfBlocks));

    UnsignedInt ChosenReactionIdNum = NoChosenReactionInVoxelSpaceBlockSector;
    std::uint8_t RequiredLevelOfChosenReaction = VoxelSpaceBlocksLevelOfBlocks;

    const auto Result = WorkerSimulationSpace.GenerateOneRandomReactionForVoxelSpaceBlockSector(ParticlesInSector, GetBoundsOfSectorInVoxelSpaceBlock(Block, SectorIndex), &VoxelSpaceBlocksState->RequiredLevelOfReactionAtPosition, VoxelSpaceBlocksLevelOfBlocks, ChosenReactionIdNum, RequiredLevelOfChosenReaction);

    if (Result == ResultOfReactionInVoxelSpaceBlockSector::ReactionDeferredToHigherLevel)
        DeferReactionOfSectorOfVoxelSpaceBlock(Block, SectorIndex, ChosenReactionIdNum, RequiredLevelOfChosenReaction, WorkerData);
    else
    if (Result == ResultOfReactionInVoxelSpaceBlockSector::ReactionExecuted)
        WorkerData.ReactionsExecuted++;
}

// [VOXEL THREADS 2026-12] NEW: CHEMICAL REACTIONS - one random reaction in every sector of the block
void CellEngineSimulationParallelTasksExecutionManager::ExecuteChemicalReactionsInAllSectorsOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData)
{
    const auto& State = *VoxelSpaceBlocksState;

    for (UnsignedInt SectorIndex = 0; SectorIndex < State.NumberOfSectorsInBlockX * State.NumberOfSectorsInBlockY * State.NumberOfSectorsInBlockZ; SectorIndex++)
        ExecuteOneRandomChemicalReactionInSectorOfVoxelSpaceBlock(WorkerSimulationSpace, Block, SectorIndex, WorkerData);
}

// [VOXEL THREADS 2026-12] NEW: one particle moved by a random vector from {-1, 0, 1}^3 (the same vector for the same particle in the same step, whatever the number of threads)
// [VOXEL THREADS DNA 2026-12] NEW: DIFFUSION OF A COMPLEX OF LINKED PARTICLES. A particle linked to others (polymerase with its RNA, ribosome with the protein in building,
// a protein docked to DNA) is a part of one body, so it never diffuses alone. The particle with the smallest unique id of the group moves the whole group by one vector,
// the other particles of the group do nothing, and a group which holds a nucleotide of DNA or RNA does not move at all, because nucleotides of a chain never move.
void CellEngineSimulationParallelTasksExecutionManager::MoveLinkedGroupOfParticlesInDiffusionInsideVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, const UniqueIdUInt64Type ParticleUniqueId, Particle& ParticleObject, VoxelSpaceBlocksWorkerData& WorkerData) const
{
    // a complex larger than the limit does not diffuse at all - its bounding box has already sent it to the serial phase
    if (CollectLinkedGroupOfParticleForVoxelSpaceBlocks(ParticleObject, WorkerData.GroupOfLinkedParticles) == false)
        return;

    for (const Particle* ParticleOfGroup : WorkerData.GroupOfLinkedParticles)
        if (CellEngineUseful::IsDNAorRNA(ParticleOfGroup->ParticleKindId) == true)
            return;

    for (const Particle* ParticleOfGroup : WorkerData.GroupOfLinkedParticles)
        if (ParticleOfGroup->ParticleUniqueId < ParticleUniqueId)
            return;

    const auto [VectorX, VectorY, VectorZ] = GetDiffusionVectorOfParticleInVoxelSpaceBlocks(ParticleUniqueId, ParticleObject.ParticleKindId);
    if (VectorX == 0 && VectorY == 0 && VectorZ == 0)
        return;

    WorkerData.DiffusionMovesTried++;
    if (WorkerSimulationSpace.MoveLinkedGroupOfParticlesByVectorInsideAllowedRegionOfVoxelSpaceBlock(WorkerData.GroupOfLinkedParticles, VectorX, VectorY, VectorZ) == true)
        WorkerData.DiffusionMovesDone++;
}

// [VOXEL THREADS DNA 2026-12] CHANGED: a particle which is linked to other particles is moved together with all of them
void CellEngineSimulationParallelTasksExecutionManager::MoveParticleInDiffusionInsideVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, const UniqueIdUInt64Type ParticleUniqueId, Particle& ParticleObject, VoxelSpaceBlocksWorkerData& WorkerData) const
{
    if (ParticleObject.LinkedParticlesPointersList.empty() == false)
    {
        MoveLinkedGroupOfParticlesInDiffusionInsideVoxelSpaceBlock(WorkerSimulationSpace, ParticleUniqueId, ParticleObject, WorkerData);

        return;
    }

    const auto [VectorX, VectorY, VectorZ] = GetDiffusionVectorOfParticleInVoxelSpaceBlocks(ParticleUniqueId, ParticleObject.ParticleKindId);
    if (VectorX == 0 && VectorY == 0 && VectorZ == 0)
        return;

    WorkerData.DiffusionMovesTried++;
    if (WorkerSimulationSpace.MoveParticleByVectorInsideAllowedRegionOfVoxelSpaceBlock(ParticleObject, VectorX, VectorY, VectorZ) == true)
        WorkerData.DiffusionMovesDone++;
}

// [VOXEL THREADS 2026-12] NEW: DIFFUSION - every particle of the block (existing at the beginning of the step) in order of unique ids
void CellEngineSimulationParallelTasksExecutionManager::ExecuteDiffusionOfAllParticlesOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& ParticlesOfBlock = WorkerSimulationSpace.ParticlesForThreads;

    std::ranges::sort(WorkerData.ParticlesToDiffuse);

    for (const auto& [ParticleUniqueId, RequiredLevel] : WorkerData.ParticlesToDiffuse)
    {
        const auto ParticleIterator = ParticlesOfBlock.find(ParticleUniqueId);
        if (ParticleIterator == ParticlesOfBlock.end())
            continue;

        if (RequiredLevel > VoxelSpaceBlocksLevelOfBlocks)
        {
            DeferDiffusionOfParticleOfVoxelSpaceBlock(Block, ParticleUniqueId, RequiredLevel, WorkerData);
            continue;
        }

        MoveParticleInDiffusionInsideVoxelSpaceBlock(WorkerSimulationSpace, ParticleUniqueId, ParticleIterator->second, WorkerData);
    }
}

// [VOXEL THREADS 2026-12] NEW: MAIN WORK OF A THREAD - one block in one phase: one random reaction in every sector of the block, then diffusion of every particle of the block.
// What does not fit into the exclusive region of the block (too large particles or products, nucleic acids with the option) is deferred.
void CellEngineSimulationParallelTasksExecutionManager::ProcessVoxelSpaceBlockInBlocksPhase(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData)
{
    ClearDeferredWorkOfVoxelSpaceBlock(Block);

    if (Block.Particles.empty() == true)
        return;

    WorkerData.ProcessedBlocks++;

    BeginProcessingOfVoxelSpaceBlock(WorkerSimulationSpace, Block, GetAllowedRegionOfVoxelSpaceBlock(Block));

    CollectParticlesOfVoxelSpaceBlockToSectorsAndToListOfDiffusion(WorkerSimulationSpace, Block, WorkerData);

    if (AreChemicalReactionsExecutedInSimulation() == true)
        ExecuteChemicalReactionsInAllSectorsOfVoxelSpaceBlock(WorkerSimulationSpace, Block, WorkerData);

    if (IsDiffusionExecutedInSimulation() == true)
        ExecuteDiffusionOfAllParticlesOfVoxelSpaceBlock(WorkerSimulationSpace, Block, WorkerData);

    EndProcessingOfVoxelSpaceBlock(WorkerSimulationSpace, Block);
}

// [VOXEL THREADS 2026-12] NEW: index of the list of deferred work for a level - [0] for the super blocks phases, [1] for the serial phase
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::GetIndexOfListOfDeferredWorkForLevel(const std::uint8_t Level)
{
    return Level <= VoxelSpaceBlocksLevelOfSuperBlocks ? 0 : 1;
}

// [VOXEL THREADS 2026-12] NEW: the stages of super blocks phases and the serial phase are executed only when some work was deferred to them in this step
void CellEngineSimulationParallelTasksExecutionManager::MarkThatDeferredWorkExistsForLevel(const std::uint8_t RequiredLevel)
{
    auto& State = *VoxelSpaceBlocksState;
    auto& WorkExists = (GetIndexOfListOfDeferredWorkForLevel(RequiredLevel) == 0 ? State.WorkForSuperBlocksExists : State.WorkForSerialPhaseExists);

    if (WorkExists.load(std::memory_order_relaxed) == false)
        WorkExists.store(true, std::memory_order_relaxed);
}

// [VOXEL THREADS 2026-12] NEW: in the super blocks level - does the deferred sector (its particles now) or the chosen reaction need the serial phase?
bool CellEngineSimulationParallelTasksExecutionManager::DoesDeferredReactionOfSectorOfVoxelSpaceBlockRequireSerialPhase(const ParticlesDetailedContainer<Particle>& ParticlesOfBlock, const std::vector<UniqueIdUInt64Type>& ParticlesInSector, const DeferredReactionInVoxelSpaceBlockSector& DeferredReaction) const
{
    const auto& State = *VoxelSpaceBlocksState;

    std::uint8_t RequiredLevelOfSector = VoxelSpaceBlocksLevelOfBlocks;
    for (const auto ParticleUniqueId : ParticlesInSector)
        RequiredLevelOfSector = std::max(RequiredLevelOfSector, GetRequiredLevelOfParticleInVoxelSpaceBlocks(ParticlesOfBlock.find(ParticleUniqueId)->second, true));

    if (RequiredLevelOfSector > VoxelSpaceBlocksLevelOfSuperBlocks)
        return true;

    if (DeferredReaction.ReactionIdNum != NoChosenReactionInVoxelSpaceBlockSector)
        if (const auto ReactionIter = ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.find(DeferredReaction.ReactionIdNum); ReactionIter != ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.end() && ReactionIter->second < State.RequiredLevelOfReactionAtPosition.size())
            return State.RequiredLevelOfReactionAtPosition[ReactionIter->second] > VoxelSpaceBlocksLevelOfSuperBlocks;

    return false;
}

// [VOXEL THREADS 2026-12] NEW: one deferred sector of a block - a reaction drawn again (when no reaction was chosen before) or the chosen reaction executed,
// deferred once more to the serial phase when the current level is still too low
void CellEngineSimulationParallelTasksExecutionManager::ExecuteDeferredChemicalReactionInSectorOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const DeferredReactionInVoxelSpaceBlockSector& DeferredReaction, const std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& State = *VoxelSpaceBlocksState;
    auto& ParticlesOfBlock = WorkerSimulationSpace.ParticlesForThreads;
    const bool SuperBlocksLevel = (CurrentLevel == VoxelSpaceBlocksLevelOfSuperBlocks);

    auto& ParticlesInSector = WorkerData.ParticlesInDeferredSector;
    CollectParticlesOfSectorOfVoxelSpaceBlock(ParticlesOfBlock, Block, DeferredReaction.SectorIndexInBlock, ParticlesInSector);
    if (ParticlesInSector.empty() == true)
        return;

    if (SuperBlocksLevel == true && DoesDeferredReactionOfSectorOfVoxelSpaceBlockRequireSerialPhase(ParticlesOfBlock, ParticlesInSector, DeferredReaction) == true)
    {
        DeferReactionOfSectorOfVoxelSpaceBlock(Block, DeferredReaction.SectorIndexInBlock, DeferredReaction.ReactionIdNum, VoxelSpaceBlocksLevelOfSerialPhase, WorkerData);
        return;
    }

    WorkerSimulationSpace.RandomGeneratorSetSeed(GetSeedForSectorOfVoxelSpaceBlock(Block, DeferredReaction.SectorIndexInBlock, CurrentLevel));

    const SimulationSpaceSectorBounds SectorBounds = GetBoundsOfSectorInVoxelSpaceBlock(Block, DeferredReaction.SectorIndexInBlock);

    if (DeferredReaction.ReactionIdNum == NoChosenReactionInVoxelSpaceBlockSector)
    {
        UnsignedInt ChosenReactionIdNum = NoChosenReactionInVoxelSpaceBlockSector;
        std::uint8_t RequiredLevelOfChosenReaction = CurrentLevel;

        const auto Result = WorkerSimulationSpace.GenerateOneRandomReactionForVoxelSpaceBlockSector(ParticlesInSector, SectorBounds, SuperBlocksLevel == true ? &State.RequiredLevelOfReactionAtPosition : nullptr, CurrentLevel, ChosenReactionIdNum, RequiredLevelOfChosenReaction);

        if (Result == ResultOfReactionInVoxelSpaceBlockSector::ReactionDeferredToHigherLevel)
            DeferReactionOfSectorOfVoxelSpaceBlock(Block, DeferredReaction.SectorIndexInBlock, ChosenReactionIdNum, VoxelSpaceBlocksLevelOfSerialPhase, WorkerData);
        else
        if (Result == ResultOfReactionInVoxelSpaceBlockSector::ReactionExecuted)
            WorkerData.ReactionsExecuted++;
    }
    else
    if (WorkerSimulationSpace.ExecuteChosenReactionForVoxelSpaceBlockSector(ParticlesInSector, SectorBounds, DeferredReaction.ReactionIdNum) == true)
        WorkerData.ReactionsExecuted++;
}

// [VOXEL THREADS 2026-12] NEW: all sectors of a block deferred to the current level
void CellEngineSimulationParallelTasksExecutionManager::ExecuteDeferredChemicalReactionsOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData)
{
    const UnsignedInt ListIndex = GetIndexOfListOfDeferredWorkForLevel(CurrentLevel);

    // in the super blocks level new items may be added only to list [1] (serial phase), so the iteration over list [0] by index is safe
    for (UnsignedInt ItemIndex = 0; ItemIndex < Block.DeferredReactions[ListIndex].size(); ItemIndex++)
        ExecuteDeferredChemicalReactionInSectorOfVoxelSpaceBlock(WorkerSimulationSpace, Block, Block.DeferredReactions[ListIndex][ItemIndex], CurrentLevel, WorkerData);

    Block.DeferredReactions[ListIndex].clear();
}

// [VOXEL THREADS 2026-12] NEW: all particles of a block whose diffusion was deferred to the current level
void CellEngineSimulationParallelTasksExecutionManager::ExecuteDeferredDiffusionOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& ParticlesOfBlock = WorkerSimulationSpace.ParticlesForThreads;
    const UnsignedInt ListIndex = GetIndexOfListOfDeferredWorkForLevel(CurrentLevel);
    const bool SuperBlocksLevel = (CurrentLevel == VoxelSpaceBlocksLevelOfSuperBlocks);

    for (UnsignedInt ItemIndex = 0; ItemIndex < Block.DeferredDiffusion[ListIndex].size(); ItemIndex++)
    {
        const UniqueIdUInt64Type ParticleUniqueId = Block.DeferredDiffusion[ListIndex][ItemIndex];

        const auto ParticleIterator = ParticlesOfBlock.find(ParticleUniqueId);
        if (ParticleIterator == ParticlesOfBlock.end())
            continue;

        if (SuperBlocksLevel == true && GetRequiredLevelOfParticleInVoxelSpaceBlocks(ParticleIterator->second, false) > VoxelSpaceBlocksLevelOfSuperBlocks)
        {
            DeferDiffusionOfParticleOfVoxelSpaceBlock(Block, ParticleUniqueId, VoxelSpaceBlocksLevelOfSerialPhase, WorkerData);
            continue;
        }

        MoveParticleInDiffusionInsideVoxelSpaceBlock(WorkerSimulationSpace, ParticleUniqueId, ParticleIterator->second, WorkerData);
    }

    Block.DeferredDiffusion[ListIndex].clear();
}

// [VOXEL THREADS 2026-12] NEW: deferred reactions and diffusion of one block - executed in the super blocks phases (CurrentLevel 2) or in the serial phase (3).
// The block is already swapped into WorkerSimulationSpace (BeginProcessingOfVoxelSpaceBlock) with the exclusive region of the current level.
void CellEngineSimulationParallelTasksExecutionManager::ProcessDeferredWorkOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData)
{
    ExecuteDeferredChemicalReactionsOfVoxelSpaceBlock(WorkerSimulationSpace, Block, CurrentLevel, WorkerData);
    ExecuteDeferredDiffusionOfVoxelSpaceBlock(WorkerSimulationSpace, Block, CurrentLevel, WorkerData);
}

// [VOXEL THREADS 2026-12] NEW: one super block (k x k x k blocks) in a super blocks phase - deferred work of all its blocks with the larger exclusive region of the super block
void CellEngineSimulationParallelTasksExecutionManager::ProcessVoxelSpaceSuperBlockInSuperBlocksPhase(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, const UnsignedInt SuperBlockIndex, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& State = *VoxelSpaceBlocksState;

    const SimulationSpaceSectorBounds AllowedRegion = GetAllowedRegionOfVoxelSpaceSuperBlock(SuperBlockIndex);

    for (const UnsignedInt BlockIndex : State.BlocksOfSuperBlock[SuperBlockIndex])
    {
        auto& Block = State.Blocks[BlockIndex];
        if (Block.DeferredReactions[0].empty() == true && Block.DeferredDiffusion[0].empty() == true)
            continue;

        BeginProcessingOfVoxelSpaceBlock(WorkerSimulationSpace, Block, AllowedRegion);
        ProcessDeferredWorkOfVoxelSpaceBlock(WorkerSimulationSpace, Block, VoxelSpaceBlocksLevelOfSuperBlocks, WorkerData);
        EndProcessingOfVoxelSpaceBlock(WorkerSimulationSpace, Block);
    }
}

// [VOXEL THREADS 2026-12] NEW: serial phase - executed by one thread in the completion function of a barrier, the whole space is its region
void CellEngineSimulationParallelTasksExecutionManager::ProcessSerialPhaseOfVoxelSpaceBlocks(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& State = *VoxelSpaceBlocksState;

    if (State.WorkForSerialPhaseExists.load(std::memory_order_relaxed) == false)
        return;

    const auto StartTime = chrono::steady_clock::now();

    // all other threads wait in the barrier, so here the whole space is the exclusive region
    const SimulationSpaceSectorBounds AllowedRegion = GetWholeVoxelSpaceAsAllowedRegion();

    // [A LINK MUST BE FOUND IN THE SERIAL PHASE 2026-12] ADDED - because every other thread waits in the barrier here, nothing is being changed
    // anywhere, and a reaction which has to reach a particle linked to it may look for that particle in the main container of the whole space.
    // Outside this phase that is forbidden, and the flag says so.
    WorkerSimulationSpace.ItIsTheSerialPhaseOfVoxelSpaceBlocksNow = true;
    WorkerSimulationSpace.PointerToTheStateOfVoxelSpaceBlocksForReactionsWithLinks = &State;

    for (auto& Block : State.Blocks)
    {
        if (Block.DeferredReactions[1].empty() == true && Block.DeferredDiffusion[1].empty() == true)
            continue;

        BeginProcessingOfVoxelSpaceBlock(WorkerSimulationSpace, Block, AllowedRegion);
        ProcessDeferredWorkOfVoxelSpaceBlock(WorkerSimulationSpace, Block, VoxelSpaceBlocksLevelOfSerialPhase, WorkerData);
        EndProcessingOfVoxelSpaceBlock(WorkerSimulationSpace, Block);
    }

    State.ExecutionStatistics.TimeOfSerialPhasesInSeconds += chrono::duration<double>(chrono::steady_clock::now() - StartTime).count();

    WorkerSimulationSpace.ItIsTheSerialPhaseOfVoxelSpaceBlocksNow = false;
    WorkerSimulationSpace.PointerToTheStateOfVoxelSpaceBlocksForReactionsWithLinks = nullptr;
}

// [VOXEL THREADS 2026-12] NEW: one particle whose center left the block is extracted (as a node, not copied) into the outbox of the direction of its new block,
// or into the list of far migration when the new block is not a neighbor. Returns true when the particle left the block.
bool CellEngineSimulationParallelTasksExecutionManager::ExtractParticleLeavingVoxelSpaceBlockToOutbox(VoxelSpaceBlockForThreads& Block, const ParticlesDetailedContainer<Particle>::iterator ParticleIterator)
{
    const auto& State = *VoxelSpaceBlocksState;

    const UnsignedInt NewBlockIndex = GetIndexOfVoxelSpaceBlockForPoint(ParticleIterator->second.Center);
    if (NewBlockIndex == Block.BlockIndex)
        return false;

    const auto& NewBlock = State.Blocks[NewBlockIndex];
    const SignedInt DifferenceX = static_cast<SignedInt>(NewBlock.BlockXIndex) - static_cast<SignedInt>(Block.BlockXIndex);
    const SignedInt DifferenceY = static_cast<SignedInt>(NewBlock.BlockYIndex) - static_cast<SignedInt>(Block.BlockYIndex);
    const SignedInt DifferenceZ = static_cast<SignedInt>(NewBlock.BlockZIndex) - static_cast<SignedInt>(Block.BlockZIndex);

    if (std::abs(DifferenceX) <= 1 && std::abs(DifferenceY) <= 1 && std::abs(DifferenceZ) <= 1)
        Block.OutgoingParticles[(DifferenceX + 1) * 9 + (DifferenceY + 1) * 3 + (DifferenceZ + 1)].emplace_back(Block.Particles.extract(ParticleIterator));
    else
        Block.FarOutgoingParticles.emplace_back(Block.Particles.extract(ParticleIterator));

    return true;
}

// [VOXEL THREADS 2026-12] NEW: particles in the outboxes are sorted by unique id, so pass 2 inserts them in the same order whatever the number of threads
void CellEngineSimulationParallelTasksExecutionManager::SortParticlesInOutboxesOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block)
{
    for (auto& OutgoingParticles : Block.OutgoingParticles)
        if (OutgoingParticles.size() > 1)
            std::ranges::sort(OutgoingParticles, {}, [](const ParticleNodeHandleType& Node){ return Node.key(); });
}

// [VOXEL THREADS 2026-12] NEW: migration pass 1 (parallel over blocks) - particles whose centers left the block are extracted (as nodes, not copied) into 27 outboxes of the block
void CellEngineSimulationParallelTasksExecutionManager::MigrateParticlesOfVoxelSpaceBlockPass1ExtractLeavingParticles(VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData)
{
    for (auto ParticleIterator = Block.Particles.begin(); ParticleIterator != Block.Particles.end(); )
    {
        const auto CurrentParticleIterator = ParticleIterator++;

        // entries created by operator[] of GetParticleFromUniqueId for a not existing unique id are not particles
        if (CurrentParticleIterator->first == 0 || CurrentParticleIterator->first != CurrentParticleIterator->second.ParticleUniqueId)
        {
            Block.Particles.erase(CurrentParticleIterator);
            WorkerData.ErrorsCounter++;
            continue;
        }
        if (CurrentParticleIterator->second.ListOfVoxels.empty() == true)
            continue;

        if (ExtractParticleLeavingVoxelSpaceBlockToOutbox(Block, CurrentParticleIterator) == true)
            WorkerData.MigratedParticles++;
    }

    SortParticlesInOutboxesOfVoxelSpaceBlock(Block);
}

// [VOXEL THREADS 2026-12] NEW: migration pass 2 (parallel over blocks) - the block takes the particles from the outboxes of its 26 neighbors directed to it
void CellEngineSimulationParallelTasksExecutionManager::MigrateParticlesOfVoxelSpaceBlockPass2InsertArrivingParticles(VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& State = *VoxelSpaceBlocksState;

    for (UnsignedInt DirectionIndex = 0; DirectionIndex < 27; DirectionIndex++)
    {
        if (DirectionIndex == 13)
            continue;

        // particles went from block S to block S + D = this block, so S = this block - D
        const SignedInt SourceXIndex = static_cast<SignedInt>(Block.BlockXIndex) - (static_cast<SignedInt>(DirectionIndex / 9) - 1);
        const SignedInt SourceYIndex = static_cast<SignedInt>(Block.BlockYIndex) - (static_cast<SignedInt>((DirectionIndex / 3) % 3) - 1);
        const SignedInt SourceZIndex = static_cast<SignedInt>(Block.BlockZIndex) - (static_cast<SignedInt>(DirectionIndex % 3) - 1);

        if (SourceXIndex < 0 || SourceYIndex < 0 || SourceZIndex < 0 || SourceXIndex >= static_cast<SignedInt>(State.NumberOfBlocksX) || SourceYIndex >= static_cast<SignedInt>(State.NumberOfBlocksY) || SourceZIndex >= static_cast<SignedInt>(State.NumberOfBlocksZ))
            continue;

        auto& OutgoingParticles = State.Blocks[(static_cast<UnsignedInt>(SourceXIndex) * State.NumberOfBlocksY + static_cast<UnsignedInt>(SourceYIndex)) * State.NumberOfBlocksZ + static_cast<UnsignedInt>(SourceZIndex)].OutgoingParticles[DirectionIndex];

        for (auto& Node : OutgoingParticles)
            if (auto InsertResult = Block.Particles.insert(std::move(Node)); InsertResult.inserted == false)
            {
                // two particles with the same unique id - should never happen, the node is kept and reported after the step
                WorkerData.ErrorsCounter++;
                Block.FarOutgoingParticles.emplace_back(std::move(InsertResult.node));
            }

        OutgoingParticles.clear();
    }
}

// [VOXEL THREADS 2026-12] NEW: migration of particles which moved further than to a neighbor block (serial, after pass 2)
void CellEngineSimulationParallelTasksExecutionManager::MigrateFarParticlesOfVoxelSpaceBlocks()
{
    auto& State = *VoxelSpaceBlocksState;

    // particles which moved further than to a neighbor block (products of big particles placed in super blocks or serial phase) - serially, rare
    for (auto& Block : State.Blocks)
    {
        if (Block.FarOutgoingParticles.empty() == true)
            continue;

        std::ranges::sort(Block.FarOutgoingParticles, {}, [](const ParticleNodeHandleType& Node){ return Node.key(); });

        for (auto& Node : Block.FarOutgoingParticles)
        {
            auto& NewBlock = State.Blocks[GetIndexOfVoxelSpaceBlockForPoint(Node.mapped().Center)];
            if (auto InsertResult = NewBlock.Particles.insert(std::move(Node)); InsertResult.inserted == false)
            {
                State.ParticlesWithWrongUniqueIds.emplace_back(std::move(InsertResult.node));
                State.ExecutionStatistics.ErrorsCounter++;
            }
            else
                State.ExecutionStatistics.FarMigratedParticles++;
        }

        Block.FarOutgoingParticles.clear();
    }
}

// [VOXEL THREADS 2026-12] NEW: random order of colors for the next step and (every 64 steps) order of blocks in phases - the most loaded blocks first
void CellEngineSimulationParallelTasksExecutionManager::PrepareOrderOfColorsAndBlocksForNextStepInVoxelSpaceBlocks()
{
    auto& State = *VoxelSpaceBlocksState;

    // random order of colors in every step (Fisher-Yates with counter based random numbers - the same for any number of threads)
    std::iota(State.OrderOfColorsInCurrentStep.begin(), State.OrderOfColorsInCurrentStep.end(), 0);
    for (UnsignedInt Index = 7; Index > 0; Index--)
        std::swap(State.OrderOfColorsInCurrentStep[Index], State.OrderOfColorsInCurrentStep[HashForVoxelSpaceBlocks(State.Seed, State.GlobalStepCounter, Index, 0xC0105ULL) % (Index + 1)]);

    // blocks with most particles first - the longest jobs are taken at the beginning of a phase (only performance, results do not depend on it)
    if (State.CurrentStepInExecution % 64 == 0)
        for (auto& BlocksOfColor : State.BlocksOfColor)
            std::ranges::sort(BlocksOfColor, [&State](const UnsignedInt BlockIndex1, const UnsignedInt BlockIndex2){ return State.Blocks[BlockIndex1].Particles.size() > State.Blocks[BlockIndex2].Particles.size() || (State.Blocks[BlockIndex1].Particles.size() == State.Blocks[BlockIndex2].Particles.size() && BlockIndex1 < BlockIndex2); });
}

// [VOXEL THREADS 2026-12] NEW: the serial phase is executed by this one thread and the next stage is the migration
void CellEngineSimulationParallelTasksExecutionManager::ExecuteSerialPhaseAndSwitchToMigrationInVoxelSpaceBlocks()
{
    auto& State = *VoxelSpaceBlocksState;

    ProcessSerialPhaseOfVoxelSpaceBlocks(*State.WorkerSimulationSpaceForSerialPhase, State.WorkersData[0]);
    State.CurrentStage = VoxelSpaceBlocksStageOfMigrationPass1;
}

// [VOXEL THREADS 2026-12] NEW: end of a step - particles which moved further than to a neighbor block are migrated, flags of deferred work are cleared
// and the order of colors and blocks of the next step is prepared
void CellEngineSimulationParallelTasksExecutionManager::FinishStepAndPrepareNextStepInVoxelSpaceBlocks()
{
    auto& State = *VoxelSpaceBlocksState;

    MigrateFarParticlesOfVoxelSpaceBlocks();

    State.WorkForSuperBlocksExists.store(false, std::memory_order_relaxed);
    State.WorkForSerialPhaseExists.store(false, std::memory_order_relaxed);

    State.CurrentStepInExecution++;
    State.GlobalStepCounter++;
    State.CurrentStage = 0;

    PrepareOrderOfColorsAndBlocksForNextStepInVoxelSpaceBlocks();
}

// [VOXEL THREADS 2026-12] NEW: next stage of a step: phases of blocks -> (phases of super blocks) -> serial phase -> migration pass 1 -> pass 2 -> next step
void CellEngineSimulationParallelTasksExecutionManager::SwitchToNextStageOfStepInVoxelSpaceBlocks()
{
    auto& State = *VoxelSpaceBlocksState;

    if (State.CurrentStage < VoxelSpaceBlocksStageOfFirstSuperBlocksPhase - 1 || (State.CurrentStage >= VoxelSpaceBlocksStageOfFirstSuperBlocksPhase && State.CurrentStage < VoxelSpaceBlocksStageOfMigrationPass1 - 1))
        State.CurrentStage++;
    else
    if (State.CurrentStage == VoxelSpaceBlocksStageOfFirstSuperBlocksPhase - 1)
    {
        State.SuperBlocksPhasesActiveInCurrentStep = State.WorkForSuperBlocksExists.load(std::memory_order_relaxed);
        if (State.SuperBlocksPhasesActiveInCurrentStep == true)
        {
            State.ExecutionStatistics.StepsWithSuperBlocksPhases++;
            State.CurrentStage = VoxelSpaceBlocksStageOfFirstSuperBlocksPhase;
        }
        else
            ExecuteSerialPhaseAndSwitchToMigrationInVoxelSpaceBlocks();
    }
    else
    if (State.CurrentStage == VoxelSpaceBlocksStageOfMigrationPass1 - 1)
        ExecuteSerialPhaseAndSwitchToMigrationInVoxelSpaceBlocks();
    else
    if (State.CurrentStage == VoxelSpaceBlocksStageOfMigrationPass1)
        State.CurrentStage = VoxelSpaceBlocksStageOfMigrationPass2;
    else
        FinishStepAndPrepareNextStepInVoxelSpaceBlocks();
}

// [VOXEL THREADS 2026-12] NEW: switches the stages of a step - executed by ONE thread after all threads arrived at the barrier and before they are released,
// so here it is allowed to change the common state
void CellEngineSimulationParallelTasksExecutionManager::ExecuteCompletionOfStageInVoxelSpaceBlocks() noexcept
{
    try
    {
        VoxelSpaceBlocksState->NextWorkItemIndex.store(0, std::memory_order_relaxed);

        SwitchToNextStageOfStepInVoxelSpaceBlocks();
    }
    catch (const std::exception& ExceptionObject)
    {
        VoxelSpaceBlocksState->ExecutionStatistics.ErrorsCounter++;
        LoggersManagerObject.LogError(STREAM("Exception in completion of stage of voxel space blocks: " << ExceptionObject.what()));
    }
    catch (...)
    {
        VoxelSpaceBlocksState->ExecutionStatistics.ErrorsCounter++;
    }
}

// [VOXEL THREADS 2026-12] NEW: index of the next work item (block or super block) of the current stage - dynamic scheduling of work items between the threads
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::TakeIndexOfNextWorkItemInVoxelSpaceBlocks()
{
    return VoxelSpaceBlocksState->NextWorkItemIndex.fetch_add(1, std::memory_order_relaxed);
}

// [VOXEL THREADS 2026-12] NEW: blocks of the color of the current phase, taken one by one from the common atomic counter
void CellEngineSimulationParallelTasksExecutionManager::ProcessBlocksOfColorOfCurrentPhaseInVoxelSpaceBlocks(const UnsignedInt Stage, CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& State = *VoxelSpaceBlocksState;
    const auto& BlocksOfColor = State.BlocksOfColor[State.OrderOfColorsInCurrentStep[Stage]];

    for (UnsignedInt WorkItemIndex = TakeIndexOfNextWorkItemInVoxelSpaceBlocks(); WorkItemIndex < BlocksOfColor.size(); WorkItemIndex = TakeIndexOfNextWorkItemInVoxelSpaceBlocks())
        ProcessVoxelSpaceBlockInBlocksPhase(WorkerSimulationSpace, State.Blocks[BlocksOfColor[WorkItemIndex]], WorkerData);
}

// [VOXEL THREADS 2026-12] NEW: super blocks of the color of the current phase, taken one by one from the common atomic counter
void CellEngineSimulationParallelTasksExecutionManager::ProcessSuperBlocksOfColorOfCurrentPhaseInVoxelSpaceBlocks(const UnsignedInt Stage, CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& State = *VoxelSpaceBlocksState;
    const auto& SuperBlocksOfColor = State.SuperBlocksOfColor[State.OrderOfColorsInCurrentStep[Stage - VoxelSpaceBlocksStageOfFirstSuperBlocksPhase]];

    for (UnsignedInt WorkItemIndex = TakeIndexOfNextWorkItemInVoxelSpaceBlocks(); WorkItemIndex < SuperBlocksOfColor.size(); WorkItemIndex = TakeIndexOfNextWorkItemInVoxelSpaceBlocks())
        ProcessVoxelSpaceSuperBlockInSuperBlocksPhase(WorkerSimulationSpace, SuperBlocksOfColor[WorkItemIndex], WorkerData);
}

// [VOXEL THREADS 2026-12] NEW: all blocks of the migration pass 1 (extracting leaving particles), taken one by one from the common atomic counter
void CellEngineSimulationParallelTasksExecutionManager::ProcessMigrationPass1OfVoxelSpaceBlocksInCurrentStage(VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& State = *VoxelSpaceBlocksState;

    for (UnsignedInt WorkItemIndex = TakeIndexOfNextWorkItemInVoxelSpaceBlocks(); WorkItemIndex < State.Blocks.size(); WorkItemIndex = TakeIndexOfNextWorkItemInVoxelSpaceBlocks())
        MigrateParticlesOfVoxelSpaceBlockPass1ExtractLeavingParticles(State.Blocks[WorkItemIndex], WorkerData);
}

// [VOXEL THREADS 2026-12] NEW: all blocks of the migration pass 2 (inserting arriving particles), taken one by one from the common atomic counter
void CellEngineSimulationParallelTasksExecutionManager::ProcessMigrationPass2OfVoxelSpaceBlocksInCurrentStage(VoxelSpaceBlocksWorkerData& WorkerData)
{
    auto& State = *VoxelSpaceBlocksState;

    for (UnsignedInt WorkItemIndex = TakeIndexOfNextWorkItemInVoxelSpaceBlocks(); WorkItemIndex < State.Blocks.size(); WorkItemIndex = TakeIndexOfNextWorkItemInVoxelSpaceBlocks())
        MigrateParticlesOfVoxelSpaceBlockPass2InsertArrivingParticles(State.Blocks[WorkItemIndex], WorkerData);
}

// [VOXEL THREADS 2026-12] NEW: work of one thread in the current stage of the step
void CellEngineSimulationParallelTasksExecutionManager::ExecuteWorkItemsOfCurrentStageInVoxelSpaceBlocks(const UnsignedInt Stage, CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData)
{
    if (Stage < VoxelSpaceBlocksStageOfFirstSuperBlocksPhase)
        ProcessBlocksOfColorOfCurrentPhaseInVoxelSpaceBlocks(Stage, WorkerSimulationSpace, WorkerData);
    else
    if (Stage < VoxelSpaceBlocksStageOfMigrationPass1)
        ProcessSuperBlocksOfColorOfCurrentPhaseInVoxelSpaceBlocks(Stage, WorkerSimulationSpace, WorkerData);
    else
    if (Stage == VoxelSpaceBlocksStageOfMigrationPass1)
        ProcessMigrationPass1OfVoxelSpaceBlocksInCurrentStage(WorkerData);
    else
        ProcessMigrationPass2OfVoxelSpaceBlocksInCurrentStage(WorkerData);
}

// [VOXEL THREADS 2026-12] NEW (with FIX of ERROR 5 OF 5): times measured in this thread (its own thread_local object - plain additions, no synchronization, also
// the serial phase if it was executed in this thread) are handed over; the thread which started the execution joins them after all workers have finished
void CellEngineSimulationParallelTasksExecutionManager::HandOverMeasuredTimesOfWorkerThreadInVoxelSpaceBlocks(VoxelSpaceBlocksWorkerData& WorkerData)
{
    WorkerData.MeasureTimeStatisticsOfThread = CellEngineExecutionTimeStatisticsObject;
    CellEngineExecutionTimeStatisticsObject.ZeroMeasureTime();
}

// [VOXEL THREADS 2026-12] NEW: function of one worker thread - in every stage it takes work items (blocks or super blocks) from the common atomic counter,
// then waits at the barrier; it ends when all steps are done
void CellEngineSimulationParallelTasksExecutionManager::ExecuteWorkerThreadForVoxelSpaceBlocks(const UnsignedInt WorkerIndex, CellEngineVoxelSimulationSpace* WorkerSimulationSpace, std::barrier<VoxelSpaceBlocksBarrierCompletion>* SyncPoint, const int CPUForThread)
{
    if (CPUForThread >= 0)
        CellEngineThreadPinning::BindCurrentThreadToCPU(CPUForThread);

    auto& State = *VoxelSpaceBlocksState;
    auto& WorkerData = State.WorkersData[WorkerIndex];

    // [VOXEL THREADS DNA 2026-12] NEW: this worker holds the particles of one block at a time, so a unique id of a particle of another block must not create a ghost particle here
    FindParticleByUniqueIdWithoutCreatingItInThread = true;
    NumberOfParticlesNotFoundByUniqueIdInThread = 0;
    NumberOfWritesRefusedOutsideAllowedRegionInThread = 0;

    // CurrentStepInExecution and CurrentStage are changed only in the completion function of the barrier, when all threads wait - barrier synchronizes them
    while (State.CurrentStepInExecution < State.NumberOfStepsInExecution)
    {
        try
        {
            ExecuteWorkItemsOfCurrentStageInVoxelSpaceBlocks(State.CurrentStage, *WorkerSimulationSpace, WorkerData);
        }
        catch (const std::exception& ExceptionObject)
        {
            WorkerData.ErrorsCounter++;
            LoggersManagerObject.LogError(STREAM("Exception in worker thread " << WorkerIndex << " of voxel space blocks: " << ExceptionObject.what()));
        }
        catch (...)
        {
            WorkerData.ErrorsCounter++;
        }

        // every thread must arrive at every barrier, even after an exception - otherwise all other threads would wait forever
        SyncPoint->arrive_and_wait();
    }

    // [VOXEL THREADS DNA 2026-12] NEW: the misses counted in this thread are handed over like the measured times - no synchronization during the execution
    WorkerData.ParticlesNotFoundByUniqueId += NumberOfParticlesNotFoundByUniqueIdInThread;
    WorkerData.WritesOutsideExclusiveRegion += NumberOfWritesRefusedOutsideAllowedRegionInThread;
    NumberOfParticlesNotFoundByUniqueIdInThread = 0;
    NumberOfWritesRefusedOutsideAllowedRegionInThread = 0;
    FindParticleByUniqueIdWithoutCreatingItInThread = false;

    HandOverMeasuredTimesOfWorkerThreadInVoxelSpaceBlocks(WorkerData);
}

// [VOXEL THREADS 2026-12] NEW: size of one reaction sector in one dimension - from the configuration (0 = 32), never larger than the whole space
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::GetSizeOfSectorForVoxelSpaceBlocks(const UnsignedInt SizeOfSectorInConfig, const UnsignedInt SizeOfSpace)
{
    return std::min<UnsignedInt>(SizeOfSectorInConfig == 0 ? 32 : SizeOfSectorInConfig, SizeOfSpace);
}

// [VOXEL THREADS 2026-12] NEW: size of a block in one dimension - the smallest multiple of the reaction sector not smaller than MinimalSizeOfBlock of the options
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::GetSizeOfBlockForVoxelSpaceBlocks(const UnsignedInt SizeOfSector) const
{
    const UnsignedInt MinimalSize = std::max(VoxelSpaceBlocksOptions.MinimalSizeOfBlock, SizeOfSector);

    return ((MinimalSize + SizeOfSector - 1) / SizeOfSector) * SizeOfSector;
}

// [VOXEL THREADS 2026-12] NEW: do the blocks have to be built again? (first execution or changed size of the space, of a block or of a reaction sector)
bool CellEngineSimulationParallelTasksExecutionManager::HaveVoxelSpaceBlocksToBeBuiltAgain(const UnsignedInt SizeOfSpace, const UnsignedInt SizeOfBlockX, const UnsignedInt SizeOfBlockY, const UnsignedInt SizeOfBlockZ, const UnsignedInt SizeOfSectorX, const UnsignedInt SizeOfSectorY, const UnsignedInt SizeOfSectorZ) const
{
    const auto& State = *VoxelSpaceBlocksState;

    return State.Blocks.empty() == true || SizeOfSpace != State.FormerSizeOfSpace || SizeOfBlockX != State.FormerSizeOfBlockX || SizeOfBlockY != State.FormerSizeOfBlockY || SizeOfBlockZ != State.FormerSizeOfBlockZ || SizeOfSectorX != State.SizeOfSectorX || SizeOfSectorY != State.SizeOfSectorY || SizeOfSectorZ != State.SizeOfSectorZ;
}

// [VOXEL THREADS 2026-12] NEW: before the old blocks are destroyed - their particles go back to the main container (they will be sent to the new blocks)
// and the last counters of unique ids of products created in them are saved, so unique ids are never repeated
void CellEngineSimulationParallelTasksExecutionManager::SaveParticlesAndCountersOfUniqueIdsOfOldVoxelSpaceBlocks()
{
    auto& State = *VoxelSpaceBlocksState;

    if (State.ParticlesAreInBlocks == true)
        GatherParticlesFromVoxelSpaceBlocksToMainContainer();

    for (const auto& Block : State.Blocks)
    {
        if (Block.BlockIndex + 1 >= State.LastCounterOfParticleUniqueIdOfPrefix.size())
            State.LastCounterOfParticleUniqueIdOfPrefix.resize(Block.BlockIndex + 2, 0);
        State.LastCounterOfParticleUniqueIdOfPrefix[Block.BlockIndex + 1] = std::max(State.LastCounterOfParticleUniqueIdOfPrefix[Block.BlockIndex + 1], Block.ParticleUniqueIdGenerator.GetLastCounterValue());
    }
}

// [VOXEL THREADS 2026-12] NEW: sizes, halos and numbers of blocks and of sectors in a block are saved in the state
void CellEngineSimulationParallelTasksExecutionManager::SetGeometryOfVoxelSpaceBlocks(const UnsignedInt SizeOfSpace, const UnsignedInt SizeOfBlockX, const UnsignedInt SizeOfBlockY, const UnsignedInt SizeOfBlockZ, const UnsignedInt SizeOfSectorX, const UnsignedInt SizeOfSectorY, const UnsignedInt SizeOfSectorZ)
{
    auto& State = *VoxelSpaceBlocksState;

    State.SizeOfSpace = SizeOfSpace;
    State.SizeOfSectorX = SizeOfSectorX; State.SizeOfSectorY = SizeOfSectorY; State.SizeOfSectorZ = SizeOfSectorZ;
    State.SizeOfBlockX = SizeOfBlockX; State.SizeOfBlockY = SizeOfBlockY; State.SizeOfBlockZ = SizeOfBlockZ;
    State.HaloOfBlockX = SizeOfBlockX / 2; State.HaloOfBlockY = SizeOfBlockY / 2; State.HaloOfBlockZ = SizeOfBlockZ / 2;
    State.NumberOfBlocksX = (SizeOfSpace + SizeOfBlockX - 1) / SizeOfBlockX;
    State.NumberOfBlocksY = (SizeOfSpace + SizeOfBlockY - 1) / SizeOfBlockY;
    State.NumberOfBlocksZ = (SizeOfSpace + SizeOfBlockZ - 1) / SizeOfBlockZ;
    State.NumberOfSectorsInBlockX = SizeOfBlockX / SizeOfSectorX;
    State.NumberOfSectorsInBlockY = SizeOfBlockY / SizeOfSectorY;
    State.NumberOfSectorsInBlockZ = SizeOfBlockZ / SizeOfSectorZ;
}

// [VOXEL THREADS 2026-12] NEW: one block - its indexes, bounds and generator of unique ids of its products, and its color (parity of its indexes - 8 colors)
void CellEngineSimulationParallelTasksExecutionManager::BuildOneVoxelSpaceBlock(const UnsignedInt BlockXIndex, const UnsignedInt BlockYIndex, const UnsignedInt BlockZIndex)
{
    auto& State = *VoxelSpaceBlocksState;

    const UnsignedInt BlockIndex = (BlockXIndex * State.NumberOfBlocksY + BlockYIndex) * State.NumberOfBlocksZ + BlockZIndex;
    auto& Block = State.Blocks[BlockIndex];

    Block.BlockIndex = BlockIndex;
    Block.BlockXIndex = BlockXIndex; Block.BlockYIndex = BlockYIndex; Block.BlockZIndex = BlockZIndex;
    Block.StartX = BlockXIndex * State.SizeOfBlockX; Block.EndX = std::min(Block.StartX + State.SizeOfBlockX, State.SizeOfSpace);
    Block.StartY = BlockYIndex * State.SizeOfBlockY; Block.EndY = std::min(Block.StartY + State.SizeOfBlockY, State.SizeOfSpace);
    Block.StartZ = BlockZIndex * State.SizeOfBlockZ; Block.EndZ = std::min(Block.StartZ + State.SizeOfBlockZ, State.SizeOfSpace);

    // unique ids of products created in this block: (block index + 1) << 44 | counter - unique without any synchronization
    Block.ParticleUniqueIdGenerator.InitializeWithPrefix((BlockIndex + 1) << NumberOfBitsOfCounterInParticleUniqueIdCreatedInVoxelSpaceBlock, State.LastCounterOfParticleUniqueIdOfPrefix[BlockIndex + 1]);

    State.BlocksOfColor[(BlockXIndex & 1) + 2 * (BlockYIndex & 1) + 4 * (BlockZIndex & 1)].emplace_back(BlockIndex);
}

// [VOXEL THREADS 2026-12] NEW: all blocks of the voxel space with their colors - two blocks of the same color never touch, also not at a corner, so their exclusive
// regions (block with its halo) are disjoint and the threads of one phase never write to the same voxels
void CellEngineSimulationParallelTasksExecutionManager::BuildAllVoxelSpaceBlocksWithTheirColors()
{
    auto& State = *VoxelSpaceBlocksState;

    const UnsignedInt NumberOfBlocks = State.NumberOfBlocksX * State.NumberOfBlocksY * State.NumberOfBlocksZ;
    if (NumberOfBlocks > MaximalNumberOfVoxelSpaceBlocks)
        throw std::runtime_error("too many blocks of voxel space - set larger MinimalSizeOfBlock");

    State.Blocks = std::vector<VoxelSpaceBlockForThreads>(NumberOfBlocks);
    if (State.LastCounterOfParticleUniqueIdOfPrefix.size() < NumberOfBlocks + 1)
        State.LastCounterOfParticleUniqueIdOfPrefix.resize(NumberOfBlocks + 1, 0);

    for (auto& BlocksOfColor : State.BlocksOfColor)
        BlocksOfColor.clear();

    for (UnsignedInt BlockXIndex = 0; BlockXIndex < State.NumberOfBlocksX; BlockXIndex++)
        for (UnsignedInt BlockYIndex = 0; BlockYIndex < State.NumberOfBlocksY; BlockYIndex++)
            for (UnsignedInt BlockZIndex = 0; BlockZIndex < State.NumberOfBlocksZ; BlockZIndex++)
                BuildOneVoxelSpaceBlock(BlockXIndex, BlockYIndex, BlockZIndex);
}

// [VOXEL THREADS 2026-12] NEW: seed of all random choices - taken from the options or drawn once; the counter of steps starts from 0 with a new seed
void CellEngineSimulationParallelTasksExecutionManager::SetSeedOfVoxelSpaceBlocksFromOptions()
{
    auto& State = *VoxelSpaceBlocksState;

    if (State.Seed == 0 || (VoxelSpaceBlocksOptions.Seed != 0 && VoxelSpaceBlocksOptions.Seed != State.SeedGivenInOptions))
    {
        State.Seed = (VoxelSpaceBlocksOptions.Seed != 0 ? VoxelSpaceBlocksOptions.Seed : (static_cast<std::uint64_t>(std::random_device{}()) << 32) ^ std::random_device{}() ^ static_cast<std::uint64_t>(chrono::steady_clock::now().time_since_epoch().count()));
        State.SeedGivenInOptions = VoxelSpaceBlocksOptions.Seed;
        State.GlobalStepCounter = 0;
    }
}

// [VOXEL THREADS 2026-12] NEW: one data object per worker thread, with buffers for all sectors of one block
void CellEngineSimulationParallelTasksExecutionManager::PrepareDataOfWorkerThreadsForVoxelSpaceBlocks(const UnsignedInt NumberOfWorkerThreads)
{
    auto& State = *VoxelSpaceBlocksState;

    const UnsignedInt NumberOfSectorsInBlock = State.NumberOfSectorsInBlockX * State.NumberOfSectorsInBlockY * State.NumberOfSectorsInBlockZ;

    State.NumberOfWorkerThreads = NumberOfWorkerThreads;
    State.WorkersData = std::vector<VoxelSpaceBlocksWorkerData>(NumberOfWorkerThreads);
    for (auto& WorkerData : State.WorkersData)
    {
        WorkerData.ParticlesInSectorsOfBlock.resize(NumberOfSectorsInBlock);
        WorkerData.RequiredLevelOfSectorsOfBlock.resize(NumberOfSectorsInBlock);
    }
}

// [VOXEL THREADS 2026-12] NEW: geometry of blocks (size = multiple of reaction sector, halo = size / 2), blocks with colors and generators of unique ids, seed,
// buffers of workers. Blocks are built again only when the geometry changes.
void CellEngineSimulationParallelTasksExecutionManager::PrepareVoxelSpaceBlocksForThreads(const UnsignedInt NumberOfWorkerThreads)
{
    if (VoxelSpaceBlocksState == nullptr)
        VoxelSpaceBlocksState = std::make_unique<VoxelSpaceBlocksStateForThreads>();

    auto& State = *VoxelSpaceBlocksState;

    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;

    const UnsignedInt SizeOfSectorX = GetSizeOfSectorForVoxelSpaceBlocks(CellEngineConfigDataObject.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace, SizeOfSpace);
    const UnsignedInt SizeOfSectorY = GetSizeOfSectorForVoxelSpaceBlocks(CellEngineConfigDataObject.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace, SizeOfSpace);
    const UnsignedInt SizeOfSectorZ = GetSizeOfSectorForVoxelSpaceBlocks(CellEngineConfigDataObject.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace, SizeOfSpace);

    const UnsignedInt SizeOfBlockX = GetSizeOfBlockForVoxelSpaceBlocks(SizeOfSectorX);
    const UnsignedInt SizeOfBlockY = GetSizeOfBlockForVoxelSpaceBlocks(SizeOfSectorY);
    const UnsignedInt SizeOfBlockZ = GetSizeOfBlockForVoxelSpaceBlocks(SizeOfSectorZ);

    if (HaveVoxelSpaceBlocksToBeBuiltAgain(SizeOfSpace, SizeOfBlockX, SizeOfBlockY, SizeOfBlockZ, SizeOfSectorX, SizeOfSectorY, SizeOfSectorZ) == true)
    {
        SaveParticlesAndCountersOfUniqueIdsOfOldVoxelSpaceBlocks();

        SetGeometryOfVoxelSpaceBlocks(SizeOfSpace, SizeOfBlockX, SizeOfBlockY, SizeOfBlockZ, SizeOfSectorX, SizeOfSectorY, SizeOfSectorZ);
        BuildAllVoxelSpaceBlocksWithTheirColors();

        State.FormerSizeOfSpace = SizeOfSpace;
        State.FormerSizeOfBlockX = SizeOfBlockX; State.FormerSizeOfBlockY = SizeOfBlockY; State.FormerSizeOfBlockZ = SizeOfBlockZ;
    }

    SetSeedOfVoxelSpaceBlocksFromOptions();

    PrepareDataOfWorkerThreadsForVoxelSpaceBlocks(NumberOfWorkerThreads);
}

// [VOXEL THREADS 2026-12] NEW: halo needed by a product of a reaction - a product placed in a random position of the sector spreads from its corner, a product placed
// at the center of a removed reactant spreads around that center.
// [VOXEL THREADS 2026-12] CHANGED (with FIX of ERROR 3 OF 5): computed by the placement of this product, because in the determined mode a product without its removed
// reactant is placed randomly now. Before: one placement for all products (by the mode of the configuration).
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::GetHaloNeededByProductOfReaction(const UnsignedInt Extent, const bool PlacedInRandomPosition)
{
    return PlacedInRandomPosition == true ? (Extent > 0 ? Extent - 1 : 0) : Extent / 2 + 1;
}

// [VOXEL THREADS 2026-12] NEW: the largest halo needed by any product of any reaction, in every dimension
void CellEngineSimulationParallelTasksExecutionManager::GetMaximalHaloNeededByProductsOfAllReactions(UnsignedInt& MaximalHaloNeededByProductsX, UnsignedInt& MaximalHaloNeededByProductsY, UnsignedInt& MaximalHaloNeededByProductsZ) const
{
    MaximalHaloNeededByProductsX = 0; MaximalHaloNeededByProductsY = 0; MaximalHaloNeededByProductsZ = 0;

    for (const auto& ReactionObject : ChemicalReactionsManagerObject.ChemicalReactions)
        for (UnsignedInt ProductIndex = 0; ProductIndex < ReactionObject.Products.size(); ProductIndex++)
            if (const auto ParticleKindIterator = ParticlesKindsManagerObject.ParticlesKinds.find(ReactionObject.Products[ProductIndex].ParticleKindId); ParticleKindIterator != ParticlesKindsManagerObject.ParticlesKinds.end())
            {
                const bool PlacedInRandomPosition = IsProductPlacedInRandomPositionForVoxelSpaceBlocks(ReactionObject, ProductIndex);
                UnsignedInt ExtentX, ExtentY, ExtentZ;
                GetExtentOfProductForVoxelSpaceBlocks(ParticleKindIterator->second.ListOfVoxels, PlacedInRandomPosition, ExtentX, ExtentY, ExtentZ);
                MaximalHaloNeededByProductsX = std::max(MaximalHaloNeededByProductsX, GetHaloNeededByProductOfReaction(ExtentX, PlacedInRandomPosition));
                MaximalHaloNeededByProductsY = std::max(MaximalHaloNeededByProductsY, GetHaloNeededByProductOfReaction(ExtentY, PlacedInRandomPosition));
                MaximalHaloNeededByProductsZ = std::max(MaximalHaloNeededByProductsZ, GetHaloNeededByProductOfReaction(ExtentZ, PlacedInRandomPosition));
            }
}

// [VOXEL THREADS 2026-12] NEW: number of blocks in a super block in every dimension - the smallest number (at least 2) whose halo is large enough for the largest
// existing particles and for the largest products of reactions
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::GetNumberOfBlocksInSuperBlockInEachDimension() const
{
    const auto& State = *VoxelSpaceBlocksState;

    UnsignedInt MaximalHaloNeededByProductsX, MaximalHaloNeededByProductsY, MaximalHaloNeededByProductsZ;
    GetMaximalHaloNeededByProductsOfAllReactions(MaximalHaloNeededByProductsX, MaximalHaloNeededByProductsY, MaximalHaloNeededByProductsZ);

    const auto NeededHalo = [](const UnsignedInt MaximalExtentOfParticles, const UnsignedInt MaximalHaloNeededByProducts)
    {
        return std::max(MaximalExtentOfParticles / 2 + 1, MaximalHaloNeededByProducts);
    };
    const auto BlocksForHalo = [](const UnsignedInt Halo, const UnsignedInt HaloOfBlock){ return (Halo + HaloOfBlock - 1) / std::max<UnsignedInt>(HaloOfBlock, 1); };

    return std::max<UnsignedInt>({ 2, BlocksForHalo(NeededHalo(State.MaximalExtentOfParticlesX, MaximalHaloNeededByProductsX), State.HaloOfBlockX), BlocksForHalo(NeededHalo(State.MaximalExtentOfParticlesY, MaximalHaloNeededByProductsY), State.HaloOfBlockY), BlocksForHalo(NeededHalo(State.MaximalExtentOfParticlesZ, MaximalHaloNeededByProductsZ), State.HaloOfBlockZ) });
}

// [VOXEL THREADS 2026-12] NEW: super blocks of BlocksInSuperBlock^3 blocks with halo = half of a super block, every block gets its super block, again 8 colors
void CellEngineSimulationParallelTasksExecutionManager::BuildAllVoxelSpaceSuperBlocksWithTheirColors(const UnsignedInt BlocksInSuperBlock)
{
    auto& State = *VoxelSpaceBlocksState;

    State.BlocksInSuperBlockInEachDimension = BlocksInSuperBlock;
    State.HaloOfSuperBlockX = BlocksInSuperBlock * State.SizeOfBlockX / 2;
    State.HaloOfSuperBlockY = BlocksInSuperBlock * State.SizeOfBlockY / 2;
    State.HaloOfSuperBlockZ = BlocksInSuperBlock * State.SizeOfBlockZ / 2;
    State.NumberOfSuperBlocksX = (State.NumberOfBlocksX + BlocksInSuperBlock - 1) / BlocksInSuperBlock;
    State.NumberOfSuperBlocksY = (State.NumberOfBlocksY + BlocksInSuperBlock - 1) / BlocksInSuperBlock;
    State.NumberOfSuperBlocksZ = (State.NumberOfBlocksZ + BlocksInSuperBlock - 1) / BlocksInSuperBlock;

    State.BlocksOfSuperBlock.assign(State.NumberOfSuperBlocksX * State.NumberOfSuperBlocksY * State.NumberOfSuperBlocksZ, {});
    for (auto& SuperBlocksOfColor : State.SuperBlocksOfColor)
        SuperBlocksOfColor.clear();

    for (auto& Block : State.Blocks)
    {
        const UnsignedInt SuperBlockXIndex = Block.BlockXIndex / BlocksInSuperBlock;
        const UnsignedInt SuperBlockYIndex = Block.BlockYIndex / BlocksInSuperBlock;
        const UnsignedInt SuperBlockZIndex = Block.BlockZIndex / BlocksInSuperBlock;
        Block.SuperBlockIndex = (SuperBlockXIndex * State.NumberOfSuperBlocksY + SuperBlockYIndex) * State.NumberOfSuperBlocksZ + SuperBlockZIndex;
        State.BlocksOfSuperBlock[Block.SuperBlockIndex].emplace_back(Block.BlockIndex);
    }

    for (UnsignedInt SuperBlockXIndex = 0; SuperBlockXIndex < State.NumberOfSuperBlocksX; SuperBlockXIndex++)
        for (UnsignedInt SuperBlockYIndex = 0; SuperBlockYIndex < State.NumberOfSuperBlocksY; SuperBlockYIndex++)
            for (UnsignedInt SuperBlockZIndex = 0; SuperBlockZIndex < State.NumberOfSuperBlocksZ; SuperBlockZIndex++)
                State.SuperBlocksOfColor[(SuperBlockXIndex & 1) + 2 * (SuperBlockYIndex & 1) + 4 * (SuperBlockZIndex & 1)].emplace_back((SuperBlockXIndex * State.NumberOfSuperBlocksY + SuperBlockYIndex) * State.NumberOfSuperBlocksZ + SuperBlockZIndex);
}

// [VOXEL THREADS 2026-12] NEW: does this reaction have to be executed in the serial phase because of the option for nucleic acids, linked particles and special functions?
bool CellEngineSimulationParallelTasksExecutionManager::DoesReactionRequireSerialPhaseByItsKindsOfParticles(const ChemicalReaction& ReactionObject) const
{
    if (VoxelSpaceBlocksOptions.NucleicAcidsAndLinkedParticlesReactionsInSerialPhase == false)
        return false;

    if (ReactionObject.SpecialReactionFunction != nullptr)
        return true;

    for (const auto& ReactantObject : ReactionObject.Reactants)
        if (CellEngineUseful::IsDNAorRNA(ReactantObject.ParticleKindId) == true)
            return true;

    for (const auto& ProductObject : ReactionObject.Products)
        if (CellEngineUseful::IsDNAorRNA(ProductObject.ParticleKindId) == true)
            return true;

    return false;
}

// [VOXEL THREADS DNA 2026-12] NEW: the type of the member function stored in ChemicalReaction::SpecialReactionFunction - the functions are declared in
// CellEngineNucleicAcidsComplexOperations, so &CellEngineChemicalReactionsInSimulationSpace::...SpecialReactionFunction has the type of a pointer to a member of that base class.
using SpecialReactionMemberFunctionTypeForVoxelSpaceBlocks = bool (CellEngineNucleicAcidsComplexOperations::*)(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>&, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>&, const ChemicalReaction&);

// [VOXEL THREADS DNA 2026-12] NEW: is the special function of this reaction one of the given functions? (std::function keeps the member pointer - target gives it back)
static inline bool IsSpecialReactionFunctionOneOfForVoxelSpaceBlocks(const ChemicalReaction& ReactionObject, const std::initializer_list<SpecialReactionMemberFunctionTypeForVoxelSpaceBlocks> SpecialReactionFunctionsOfTheSameKind)
{
    const auto* StoredSpecialReactionFunction = ReactionObject.SpecialReactionFunction.target<SpecialReactionMemberFunctionTypeForVoxelSpaceBlocks>();

    return StoredSpecialReactionFunction != nullptr && std::ranges::find(SpecialReactionFunctionsOfTheSameKind, *StoredSpecialReactionFunction) != SpecialReactionFunctionsOfTheSameKind.end();
}

// [VOXEL THREADS DNA 2026-12] NEW: level required by the special function of a reaction - WHAT THE FUNCTION WRITES decides, not what lies in the sector.
// Reading the chain of nucleotides (GoSomeNucleotides, GoToGenomeIndex) is NOT a reason for any level: the walk goes by the pointers Prev and Next and reads
// only fields which no thread changes during the parallel phases (ParticleKindId, ChainId, GenomeIndex, Prev, Next, PairedNucleotidePtr) - the nucleotides
// of a chain never move and are never erased, and addresses of particles stay valid, because the particles of a block are kept in nodes of a map which are
// moved between blocks without moving the particle itself. So no transfer of nucleotides to a thread is needed and no lock is needed for reading.
std::uint8_t CellEngineSimulationParallelTasksExecutionManager::GetRequiredLevelOfSpecialReactionFunctionForVoxelSpaceBlocks(const ChemicalReaction& ReactionObject)
{
    if (ReactionObject.SpecialReactionFunction == nullptr)
        return VoxelSpaceBlocksLevelOfBlocks;

    // transcription and translation step by step - one nucleotide taken from the proximity of the sector, so everything written stays in the exclusive region of the block
    if (IsSpecialReactionFunctionOneOfForVoxelSpaceBlocks(ReactionObject, { &CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionContinueEndedByHairpinSpecialReactionFunction, &CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionContinueEndedByCodonStopSpecialReactionFunction, &CellEngineNucleicAcidsComplexOperations::RibosomeTranslationContinueSpecialReactionFunction }) == true)
        return VoxelSpaceBlocksLevelOfBlocks;

    // docking of a polymerase or a ribosome to DNA or RNA - the chain is walked (read only) and the new complex is placed near a nucleotide found by that walk,
    // which may lie further than the halo of one block, so the larger exclusive region of the super blocks is taken
    if (IsSpecialReactionFunctionOneOfForVoxelSpaceBlocks(ReactionObject, { &CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionStartSpecialReactionFunction, &CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionFullStartSpecialReactionFunction, &CellEngineNucleicAcidsComplexOperations::RibosomeTranslationStartSpecialReactionFunction }) == true)
        return VoxelSpaceBlocksLevelOfSuperBlocks;

    // cutting and linking of strands changes Prev and Next, and a thread walking the chain cannot be stopped - during the serial phase no other thread walks any chain,
    // which is what makes every read of a chain in the parallel phases safe. Also every special function which is not known here goes here (safe side).
    return VoxelSpaceBlocksLevelOfSerialPhase;
}

// [VOXEL THREADS 2026-12] NEW: level required by one reaction - by its kinds of particles and by the sizes of its products (a product of an unknown kind goes to the serial phase)
// [VOXEL THREADS DNA 2026-12] CHANGED: the level required by the special function of the reaction is taken into account as well
std::uint8_t CellEngineSimulationParallelTasksExecutionManager::GetRequiredLevelOfChemicalReactionForVoxelSpaceBlocks(const ChemicalReaction& ReactionObject) const
{
    std::uint8_t RequiredLevel = std::max(GetRequiredLevelOfSpecialReactionFunctionForVoxelSpaceBlocks(ReactionObject), static_cast<std::uint8_t>(DoesReactionRequireSerialPhaseByItsKindsOfParticles(ReactionObject) == true ? VoxelSpaceBlocksLevelOfSerialPhase : VoxelSpaceBlocksLevelOfBlocks));

    // [VOXEL THREADS 2026-12] CHANGED (with FIX of ERROR 3 OF 5): placement of every product decided separately (IsProductPlacedInRandomPositionForVoxelSpaceBlocks)
    for (UnsignedInt ProductIndex = 0; ProductIndex < ReactionObject.Products.size(); ProductIndex++)
        if (const auto ParticleKindIterator = ParticlesKindsManagerObject.ParticlesKinds.find(ReactionObject.Products[ProductIndex].ParticleKindId); ParticleKindIterator != ParticlesKindsManagerObject.ParticlesKinds.end())
        {
            const bool PlacedInRandomPosition = IsProductPlacedInRandomPositionForVoxelSpaceBlocks(ReactionObject, ProductIndex);
            UnsignedInt ExtentX, ExtentY, ExtentZ;
            GetExtentOfProductForVoxelSpaceBlocks(ParticleKindIterator->second.ListOfVoxels, PlacedInRandomPosition, ExtentX, ExtentY, ExtentZ);
            RequiredLevel = std::max(RequiredLevel, GetRequiredLevelOfVoxelsExtentInVoxelSpaceBlocks(ExtentX, ExtentY, ExtentZ, PlacedInRandomPosition));
        }
        else
            RequiredLevel = VoxelSpaceBlocksLevelOfSerialPhase;

    return RequiredLevel;
}

// [VOXEL THREADS 2026-12] NEW: level required by every chemical reaction - products which do not fit into the exclusive region of a block, and (option) nucleic acids or special functions
void CellEngineSimulationParallelTasksExecutionManager::PrepareRequiredLevelOfEveryChemicalReactionForVoxelSpaceBlocks()
{
    auto& State = *VoxelSpaceBlocksState;

    State.RequiredLevelOfReactionAtPosition.assign(ChemicalReactionsManagerObject.ChemicalReactions.size(), VoxelSpaceBlocksLevelOfBlocks);

    for (UnsignedInt ReactionPosition = 0; ReactionPosition < ChemicalReactionsManagerObject.ChemicalReactions.size(); ReactionPosition++)
        State.RequiredLevelOfReactionAtPosition[ReactionPosition] = GetRequiredLevelOfChemicalReactionForVoxelSpaceBlocks(ChemicalReactionsManagerObject.ChemicalReactions[ReactionPosition]);
}

// [VOXEL THREADS 2026-12] NEW: size of super blocks (from the largest particles and products) and the level required by every chemical reaction
void CellEngineSimulationParallelTasksExecutionManager::PrepareRequiredLevelsOfChemicalReactionsForVoxelSpaceBlocks()
{
    BuildAllVoxelSpaceSuperBlocksWithTheirColors(GetNumberOfBlocksInSuperBlockInEachDimension());

    PrepareRequiredLevelOfEveryChemicalReactionForVoxelSpaceBlocks();
}

// [VOXEL THREADS 2026-12] NEW: the largest sizes of existing particles decide the size of super blocks - every particle sent to a block is measured
void CellEngineSimulationParallelTasksExecutionManager::UpdateMaximalExtentOfParticlesSentToVoxelSpaceBlocks(const Particle& ParticleObject)
{
    auto& State = *VoxelSpaceBlocksState;

    UnsignedInt ExtentX, ExtentY, ExtentZ;
    GetExtentOfListOfVoxels(ParticleObject.ListOfVoxels, ExtentX, ExtentY, ExtentZ);

    State.MaximalExtentOfParticlesX = std::max(State.MaximalExtentOfParticlesX, ExtentX);
    State.MaximalExtentOfParticlesY = std::max(State.MaximalExtentOfParticlesY, ExtentY);
    State.MaximalExtentOfParticlesZ = std::max(State.MaximalExtentOfParticlesZ, ExtentZ);
}

// [VOXEL THREADS 2026-12] NEW: unique ids which already exist must never be created again by the generators of blocks - the counter of the prefix of this unique id
// is raised to it (the prefix of a unique id created in a block is the index of that block + 1)
void CellEngineSimulationParallelTasksExecutionManager::ReserveUniqueIdOfParticleSentToVoxelSpaceBlockInGeneratorOfItsPrefix(const UniqueIdUInt64Type ParticleUniqueId)
{
    auto& State = *VoxelSpaceBlocksState;

    const UniqueIdUInt64Type Prefix = ParticleUniqueId >> NumberOfBitsOfCounterInParticleUniqueIdCreatedInVoxelSpaceBlock;
    if (Prefix == 0)
        return;

    if (Prefix >= State.LastCounterOfParticleUniqueIdOfPrefix.size())
        State.LastCounterOfParticleUniqueIdOfPrefix.resize(Prefix + 1, 0);

    auto& LastCounter = State.LastCounterOfParticleUniqueIdOfPrefix[Prefix];
    LastCounter = std::max(LastCounter, ParticleUniqueId & MaskOfCounterInParticleUniqueIdCreatedInVoxelSpaceBlock);

    if (Prefix <= State.Blocks.size() && State.Blocks[Prefix - 1].ParticleUniqueIdGenerator.GetLastCounterValue() < LastCounter)
        State.Blocks[Prefix - 1].ParticleUniqueIdGenerator.SetLastCounterValue(LastCounter);
}

// [VOXEL THREADS 2026-12] NEW: one particle (as a node taken out of the main container) is put into the block of its center, or kept aside when it is not a real particle
void CellEngineSimulationParallelTasksExecutionManager::SendOneParticleFromMainContainerToItsVoxelSpaceBlock(ParticleNodeHandleType&& Node)
{
    auto& State = *VoxelSpaceBlocksState;

    const UniqueIdUInt64Type ParticleUniqueId = Node.key();
    Particle& ParticleObject = Node.mapped();

    if (ParticleUniqueId == 0 || ParticleUniqueId != ParticleObject.ParticleUniqueId)
    {
        State.ParticlesWithWrongUniqueIds.emplace_back(std::move(Node));
        return;
    }
    if (ParticleObject.ListOfVoxels.empty() == true)
    {
        State.ParticlesWithoutVoxels.emplace_back(std::move(Node));
        return;
    }

    UpdateMaximalExtentOfParticlesSentToVoxelSpaceBlocks(ParticleObject);

    // the center of a particle in the voxel space = center of the bounding box of its voxels (in voxel coordinates)
    ParticleObject.Center = CellEngineVoxelSimulationSpace::GetCenterOfBoundingBoxOfVoxels(ParticleObject.ListOfVoxels);

    ReserveUniqueIdOfParticleSentToVoxelSpaceBlockInGeneratorOfItsPrefix(ParticleUniqueId);

    auto& Block = State.Blocks[GetIndexOfVoxelSpaceBlockForPoint(ParticleObject.Center)];
    if (auto InsertResult = Block.Particles.insert(std::move(Node)); InsertResult.inserted == false)
        State.ParticlesWithWrongUniqueIds.emplace_back(std::move(InsertResult.node));
}

// [VOXEL THREADS 2026-12] NEW (replaces FirstSendParticlesForThreads for this algorithm): moves particles from the main container to maps of blocks by their centers -
// as nodes, without copying, so pointers between particles stay valid
void CellEngineSimulationParallelTasksExecutionManager::SendParticlesFromMainContainerToVoxelSpaceBlocks()
{
    try
    {
        if (VoxelSpaceBlocksState == nullptr || VoxelSpaceBlocksState->Blocks.empty() == true)
            PrepareVoxelSpaceBlocksForThreads(1);

        auto& State = *VoxelSpaceBlocksState;
        auto& ParticlesInMainContainer = Particles[0][0][0].Particles;

        if (State.ParticlesAreInBlocks == false)
            State.MaximalExtentOfParticlesX = State.MaximalExtentOfParticlesY = State.MaximalExtentOfParticlesZ = 1;

        // nodes are moved from the main container to maps of blocks - no particle is copied, its address and all pointers to it stay valid
        for (auto ParticleIterator = ParticlesInMainContainer.begin(); ParticleIterator != ParticlesInMainContainer.end(); )
            SendOneParticleFromMainContainerToItsVoxelSpaceBlock(ParticlesInMainContainer.extract(ParticleIterator++));

        State.ParticlesAreInBlocks = true;
    }
    CATCH("sending particles from main container to voxel space blocks")
}

// [VOXEL THREADS 2026-12] NEW: particles of one block are moved (as nodes, not copied) to the main container; particles whose unique ids are already there are kept aside.
// The counter of unique ids of the block survives in the table - blocks may be built again with another geometry.
void CellEngineSimulationParallelTasksExecutionManager::GatherParticlesOfOneVoxelSpaceBlockToMainContainer(VoxelSpaceBlockForThreads& Block, ParticlesDetailedContainer<Particle>& ParticlesInMainContainer, UnsignedInt& NumberOfConflicts)
{
    auto& State = *VoxelSpaceBlocksState;

    if (Block.BlockIndex + 1 >= State.LastCounterOfParticleUniqueIdOfPrefix.size())
        State.LastCounterOfParticleUniqueIdOfPrefix.resize(Block.BlockIndex + 2, 0);
    State.LastCounterOfParticleUniqueIdOfPrefix[Block.BlockIndex + 1] = std::max(State.LastCounterOfParticleUniqueIdOfPrefix[Block.BlockIndex + 1], Block.ParticleUniqueIdGenerator.GetLastCounterValue());

    if (Block.Particles.empty() == true)
        return;

    // nodes are relinked, not copied - addresses of particles do not change
    ParticlesInMainContainer.merge(Block.Particles);

    while (Block.Particles.empty() == false)
    {
        State.ParticlesWithWrongUniqueIds.emplace_back(Block.Particles.extract(Block.Particles.begin()));
        NumberOfConflicts++;
    }
}

// [VOXEL THREADS 2026-12] NEW: particles which were not in any block (without voxels or with wrong unique ids) are put back into the main container;
// those which still cannot be inserted stay in the list of particles with wrong unique ids
void CellEngineSimulationParallelTasksExecutionManager::GatherParticlesKeptAsideToMainContainer(ParticlesDetailedContainer<Particle>& ParticlesInMainContainer)
{
    auto& State = *VoxelSpaceBlocksState;

    std::vector<ParticleNodeHandleType> NotInsertedParticles;

    for (auto& Node : State.ParticlesWithoutVoxels)
        if (auto InsertResult = ParticlesInMainContainer.insert(std::move(Node)); InsertResult.inserted == false)
            NotInsertedParticles.emplace_back(std::move(InsertResult.node));
    State.ParticlesWithoutVoxels.clear();

    for (auto& Node : State.ParticlesWithWrongUniqueIds)
        if (auto InsertResult = ParticlesInMainContainer.insert(std::move(Node)); InsertResult.inserted == false)
            NotInsertedParticles.emplace_back(std::move(InsertResult.node));

    State.ParticlesWithWrongUniqueIds = std::move(NotInsertedParticles);
}

// [VOXEL THREADS 2026-12] NEW (replaces GatherParticlesFromThreadsToParticlesInMainThread for this algorithm): moves particles from blocks back to the main container
// (merge of nodes, without copying)
void CellEngineSimulationParallelTasksExecutionManager::GatherParticlesFromVoxelSpaceBlocksToMainContainer()
{
    try
    {
        if (VoxelSpaceBlocksState == nullptr)
            return;

        auto& State = *VoxelSpaceBlocksState;
        auto& ParticlesInMainContainer = Particles[0][0][0].Particles;

        UnsignedInt NumberOfConflicts = 0;

        for (auto& Block : State.Blocks)
            GatherParticlesOfOneVoxelSpaceBlockToMainContainer(Block, ParticlesInMainContainer, NumberOfConflicts);

        GatherParticlesKeptAsideToMainContainer(ParticlesInMainContainer);

        State.ParticlesAreInBlocks = false;

        if (NumberOfConflicts > 0 || State.ParticlesWithWrongUniqueIds.empty() == false)
            LoggersManagerObject.LogError(STREAM("Gathering particles from voxel space blocks: " << NumberOfConflicts << " conflicts of unique ids, " << State.ParticlesWithWrongUniqueIds.size() << " particles could not be inserted into main container"));
    }
    CATCH("gathering particles from voxel space blocks to main container")
}

// [VOXEL THREADS 2026-12] NEW: the same as below with number of steps = outside * inside (as in the former functions and the ImGui fields)
void CellEngineSimulationParallelTasksExecutionManager::GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(const UnsignedInt NumberOfStepsOutside, const UnsignedInt NumberOfStepsInside)
{
    GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(NumberOfStepsOutside * NumberOfStepsInside);
}

// [VOXEL THREADS 2026-12] NEW (moved outside GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads in the refactoring): object of thread with index 0 would use the main container
// in GetParticles() - every worker gets index 1, 2, ... for the time of the execution; this guard restores the former indexes also when an exception is thrown,
// together with the logs which are switched off during the execution
struct RestoreWorkersSimulationSpacesAfterExecution
{
    std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpacesToRestore;
    std::vector<ThreadIdType> FormerParallelTaskIndexes;
    VoxelSpaceBlocksStateForThreads& StateToRestore;
    ~RestoreWorkersSimulationSpacesAfterExecution()
    {
        for (UnsignedInt WorkerIndex = 0; WorkerIndex < FormerParallelTaskIndexes.size(); WorkerIndex++)
            WorkersSimulationSpacesToRestore[WorkerIndex]->CurrentParallelTaskIndex = FormerParallelTaskIndexes[WorkerIndex];
        StateToRestore.WorkerSimulationSpaceForSerialPhase = nullptr;
        CellEngineUseful::SwitchOnLogs();
    }
};

// [VOXEL THREADS 2026-12] NEW: the main voxel simulation space object from which an execution may be started, nullptr when an execution is not possible (with the reason in the log)
CellEngineVoxelSimulationSpace* CellEngineSimulationParallelTasksExecutionManager::GetMainVoxelSimulationSpaceForExecutionInVoxelSpaceBlocks()
{
    if (CellEngineConfigDataObject.TypeOfSpace != CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
    {
        LoggersManagerObject.LogError(STREAM("Simulation in voxel space blocks is possible only for voxel simulation space"));
        return nullptr;
    }

    auto* MainVoxelSimulationSpace = dynamic_cast<CellEngineVoxelSimulationSpace*>(this);
    if (MainVoxelSimulationSpace == nullptr || CurrentParallelTaskIndex != 0)
    {
        LoggersManagerObject.LogError(STREAM("Simulation in voxel space blocks must be started from the main voxel simulation space object"));
        return nullptr;
    }

    return MainVoxelSimulationSpace;
}

// [VOXEL THREADS 2026-12] NEW: simulation space objects of threads (CreateSimulationSpaceForParallelExecution) used as workers - one object per thread,
// at most NumberOfWorkerThreads of the options (0 = all of them)
std::vector<CellEngineVoxelSimulationSpace*> CellEngineSimulationParallelTasksExecutionManager::GetSimulationSpacesOfWorkerThreadsForVoxelSpaceBlocks(const CellEngineVoxelSimulationSpace* MainVoxelSimulationSpace)
{
    std::vector<CellEngineVoxelSimulationSpace*> WorkersSimulationSpaces;

    FOR_EACH_THREAD_IN_XYZ
        if (auto* WorkerSimulationSpace = dynamic_cast<CellEngineVoxelSimulationSpace*>(SimulationSpaceDataForThreads[ThreadXIndex][ThreadYIndex][ThreadZIndex].get()); WorkerSimulationSpace != nullptr && WorkerSimulationSpace != MainVoxelSimulationSpace)
            WorkersSimulationSpaces.emplace_back(WorkerSimulationSpace);

    if (VoxelSpaceBlocksOptions.NumberOfWorkerThreads > 0 && VoxelSpaceBlocksOptions.NumberOfWorkerThreads < WorkersSimulationSpaces.size())
        WorkersSimulationSpaces.resize(VoxelSpaceBlocksOptions.NumberOfWorkerThreads);

    return WorkersSimulationSpaces;
}

// [VOXEL THREADS 2026-12] NEW: statistics of the execution start empty and get the parameters of the execution and the geometry of blocks
void CellEngineSimulationParallelTasksExecutionManager::SetStartValuesOfStatisticsOfExecutionInVoxelSpaceBlocks(const UnsignedInt NumberOfSteps, const UnsignedInt NumberOfWorkerThreads)
{
    auto& State = *VoxelSpaceBlocksState;

    State.ExecutionStatistics = VoxelSpaceBlocksExecutionStatistics{};
    State.ExecutionStatistics.NumberOfSteps = NumberOfSteps;
    State.ExecutionStatistics.NumberOfWorkerThreads = NumberOfWorkerThreads;
    State.ExecutionStatistics.NumberOfBlocks = State.Blocks.size();
    State.ExecutionStatistics.SizeOfBlockX = State.SizeOfBlockX;
    State.ExecutionStatistics.SizeOfBlockY = State.SizeOfBlockY;
    State.ExecutionStatistics.SizeOfBlockZ = State.SizeOfBlockZ;
}

// [VOXEL THREADS 2026-12] NEW: number of all particles kept in the blocks (with the particles which could not be put into a block)
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::CountParticlesInVoxelSpaceBlocks() const
{
    const auto& State = *VoxelSpaceBlocksState;

    UnsignedInt NumberOfParticles = State.ParticlesWithoutVoxels.size() + State.ParticlesWithWrongUniqueIds.size();
    for (const auto& Block : State.Blocks)
        NumberOfParticles += Block.Particles.size();

    return NumberOfParticles;
}

// [VOXEL THREADS 2026-12] NEW: particles are sent from the main container to the blocks and the time of sending is saved in the statistics of the execution
void CellEngineSimulationParallelTasksExecutionManager::SendParticlesFromMainContainerToVoxelSpaceBlocksAndMeasureTime()
{
    const auto StartTimeOfSending = chrono::steady_clock::now();
    SendParticlesFromMainContainerToVoxelSpaceBlocks();
    VoxelSpaceBlocksState->ExecutionStatistics.TimeOfSendingParticlesInSeconds = chrono::duration<double>(chrono::steady_clock::now() - StartTimeOfSending).count();
}

// [VOXEL THREADS 2026-12] NEW: every worker gets the index of a parallel task 1, 2, ... (the former indexes are saved for the guard) and the object
// of the first worker executes also the serial phase
void CellEngineSimulationParallelTasksExecutionManager::SetIndexesOfParallelTasksOfWorkerSimulationSpacesForExecution(const std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpaces, std::vector<ThreadIdType>& FormerParallelTaskIndexes)
{
    for (UnsignedInt WorkerIndex = 0; WorkerIndex < WorkersSimulationSpaces.size(); WorkerIndex++)
    {
        FormerParallelTaskIndexes[WorkerIndex] = WorkersSimulationSpaces[WorkerIndex]->CurrentParallelTaskIndex;
        WorkersSimulationSpaces[WorkerIndex]->CurrentParallelTaskIndex = WorkerIndex + 1;
    }

    VoxelSpaceBlocksState->WorkerSimulationSpaceForSerialPhase = WorkersSimulationSpaces[0];
}

// [VOXEL THREADS 2026-12] NEW: buffers of reactions and diffusion deferred to super blocks phases and to the serial phase are emptied before the execution
void CellEngineSimulationParallelTasksExecutionManager::ClearDeferredWorkOfAllVoxelSpaceBlocks()
{
    for (auto& Block : VoxelSpaceBlocksState->Blocks)
        ClearDeferredWorkOfVoxelSpaceBlock(Block);
}

// [VOXEL THREADS 2026-12] NEW: counters of steps and stages, atomic variables of the work given to threads and the order of colors of the first step
void CellEngineSimulationParallelTasksExecutionManager::SetStartValuesOfStateForExecutionInVoxelSpaceBlocks(const UnsignedInt NumberOfSteps)
{
    auto& State = *VoxelSpaceBlocksState;

    State.NumberOfStepsInExecution = NumberOfSteps;
    State.CurrentStepInExecution = 0;
    State.CurrentStage = 0;
    State.NextWorkItemIndex.store(0);
    State.WorkForSuperBlocksExists.store(false);
    State.WorkForSerialPhaseExists.store(false);

    PrepareOrderOfColorsAndBlocksForNextStepInVoxelSpaceBlocks();
}

// [VOXEL THREADS 2026-12] NEW: worker threads (pinned to CPUs when the option is set) execute all steps and the destructor of jthread waits for all of them
void CellEngineSimulationParallelTasksExecutionManager::StartWorkerThreadsAndWaitForEndOfAllStepsInVoxelSpaceBlocks(const std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpaces)
{
    const UnsignedInt NumberOfWorkerThreads = WorkersSimulationSpaces.size();

    std::barrier<VoxelSpaceBlocksBarrierCompletion> SyncPoint(static_cast<std::ptrdiff_t>(NumberOfWorkerThreads), VoxelSpaceBlocksBarrierCompletion{ this });

    const std::vector<int> CPUsForWorkerThreads = (VoxelSpaceBlocksOptions.PinWorkerThreadsToCPUs == true ? CellEngineThreadPinning::GetCPUsForThreads() : std::vector<int>{});

    std::vector<std::jthread> WorkerThreads;
    WorkerThreads.reserve(NumberOfWorkerThreads);
    try
    {
        for (UnsignedInt WorkerIndex = 0; WorkerIndex < NumberOfWorkerThreads; WorkerIndex++)
            WorkerThreads.emplace_back(&CellEngineSimulationParallelTasksExecutionManager::ExecuteWorkerThreadForVoxelSpaceBlocks, this, WorkerIndex, WorkersSimulationSpaces[WorkerIndex], &SyncPoint, CPUsForWorkerThreads.empty() == true ? -1 : CPUsForWorkerThreads[WorkerIndex % CPUsForWorkerThreads.size()]);
    }
    catch (const std::exception& ExceptionObject)
    {
        // a thread could not be created - the barrier stops waiting for it and the started threads do the whole work (dynamic scheduling)
        LoggersManagerObject.LogError(STREAM("Only " << WorkerThreads.size() << " of " << NumberOfWorkerThreads << " threads started: " << ExceptionObject.what()));
        for (UnsignedInt NotStartedThreadIndex = WorkerThreads.size(); NotStartedThreadIndex < NumberOfWorkerThreads; NotStartedThreadIndex++)
            SyncPoint.arrive_and_drop();
    }
}

// [VOXEL THREADS 2026-12] NEW: all steps of the execution done by the worker threads - indexes of parallel tasks of the workers, buffers of deferred work and the state
// of the execution are prepared, the logs are switched off and the worker threads do all the steps
void CellEngineSimulationParallelTasksExecutionManager::ExecuteAllStepsInVoxelSpaceBlocksInWorkerThreads(const UnsignedInt NumberOfSteps, std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpaces)
{
    RestoreWorkersSimulationSpacesAfterExecution RestoreWorkersSimulationSpacesAfterExecutionObject{ WorkersSimulationSpaces, std::vector<ThreadIdType>(WorkersSimulationSpaces.size()), *VoxelSpaceBlocksState };

    SetIndexesOfParallelTasksOfWorkerSimulationSpacesForExecution(WorkersSimulationSpaces, RestoreWorkersSimulationSpacesAfterExecutionObject.FormerParallelTaskIndexes);
    ClearDeferredWorkOfAllVoxelSpaceBlocks();
    SetStartValuesOfStateForExecutionInVoxelSpaceBlocks(NumberOfSteps);

    CellEngineUseful::SwitchOffLogs();

    StartWorkerThreadsAndWaitForEndOfAllStepsInVoxelSpaceBlocks(WorkersSimulationSpaces);
}

// [VOXEL THREADS 2026-12] NEW: counters of all worker threads added to the statistics of the execution and the number of particles counted after the execution
void CellEngineSimulationParallelTasksExecutionManager::SumCountersOfWorkerThreadsToStatisticsOfExecutionInVoxelSpaceBlocks()
{
    auto& State = *VoxelSpaceBlocksState;
    auto& ExecutionStatistics = State.ExecutionStatistics;

    for (const auto& WorkerData : State.WorkersData)
    {
        ExecutionStatistics.DiffusionMovesTried += WorkerData.DiffusionMovesTried;
        ExecutionStatistics.DiffusionMovesDone += WorkerData.DiffusionMovesDone;
        ExecutionStatistics.ReactionSectorsTried += WorkerData.ReactionSectorsTried;
        ExecutionStatistics.ReactionsExecuted += WorkerData.ReactionsExecuted;
        ExecutionStatistics.ReactionsDeferredToSuperBlocks += WorkerData.ReactionsDeferredToSuperBlocks;
        ExecutionStatistics.ReactionsDeferredToSerialPhase += WorkerData.ReactionsDeferredToSerialPhase;
        ExecutionStatistics.DiffusionDeferredToSuperBlocks += WorkerData.DiffusionDeferredToSuperBlocks;
        ExecutionStatistics.DiffusionDeferredToSerialPhase += WorkerData.DiffusionDeferredToSerialPhase;
        ExecutionStatistics.MigratedParticles += WorkerData.MigratedParticles;
        ExecutionStatistics.CentersCorrected += WorkerData.CentersCorrected;
        ExecutionStatistics.ParticlesNotFoundByUniqueId += WorkerData.ParticlesNotFoundByUniqueId;
        ExecutionStatistics.WritesOutsideExclusiveRegion += WorkerData.WritesOutsideExclusiveRegion;
        ExecutionStatistics.ErrorsCounter += WorkerData.ErrorsCounter;
    }

    ExecutionStatistics.NumberOfParticlesAfterExecution = CountParticlesInVoxelSpaceBlocks();
}

// [VOXEL THREADS 2026-12] NEW (with FIX of ERROR 5 OF 5): times measured by the worker threads in their own objects joined in one sum (and zeroed, so they are never added twice)
CellEngineSimulationExecutionMeasureTimeStatisticsData CellEngineSimulationParallelTasksExecutionManager::JoinMeasuredTimesOfWorkerThreadsInVoxelSpaceBlocks()
{
    CellEngineSimulationExecutionMeasureTimeStatisticsData MeasureTimeStatisticsOfExecution;

    for (auto& WorkerData : VoxelSpaceBlocksState->WorkersData)
    {
        MeasureTimeStatisticsOfExecution.AddMeasureTime(WorkerData.MeasureTimeStatisticsOfThread);
        WorkerData.MeasureTimeStatisticsOfThread.ZeroMeasureTime();
    }

    return MeasureTimeStatisticsOfExecution;
}

// [VOXEL THREADS 2026-12] NEW: counters of reactions of workers (NumberOfExecutedReactions, ...) and counters of diffusion are added to the main object as in the former threads version
void CellEngineSimulationParallelTasksExecutionManager::AddResultsOfExecutionInVoxelSpaceBlocksToVariablesOfMainObject(const UnsignedInt NumberOfSteps)
{
    const auto& ExecutionStatistics = VoxelSpaceBlocksState->ExecutionStatistics;

    GatherAllParallelExecutionVariables();
    NumberOfParticlesMovedInDiffusionWithinInOneSectorWithinOneParallelTask += ExecutionStatistics.DiffusionMovesDone;
    NumberOfParticlesMovedInDiffusion += ExecutionStatistics.DiffusionMovesDone;
    FirstDiffusionStepStampOfCurrentRun += NumberOfSteps;
}

// [VOXEL THREADS 2026-12] NEW: statistics of reactions saved by workers go to the current step of statistics of the main object (and are cleared, so they are never added twice)
void CellEngineSimulationParallelTasksExecutionManager::JoinStatisticsOfReactionsFromWorkerSimulationSpaces(CellEngineVoxelSimulationSpace& MainVoxelSimulationSpace, const std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpaces)
{
    if (MainVoxelSimulationSpace.SimulationStepNumber == 0 || MainVoxelSimulationSpace.SimulationStepNumber > MainVoxelSimulationSpace.SavedReactionsMap.size())
        return;

    auto& SavedReactionsOfMain = MainVoxelSimulationSpace.SavedReactionsMap[MainVoxelSimulationSpace.SimulationStepNumber - 1];
    for (auto* WorkerSimulationSpace : WorkersSimulationSpaces)
        if (WorkerSimulationSpace->SimulationStepNumber > 0 && WorkerSimulationSpace->SimulationStepNumber <= WorkerSimulationSpace->SavedReactionsMap.size())
        {
            auto& SavedReactionsOfWorker = WorkerSimulationSpace->SavedReactionsMap[WorkerSimulationSpace->SimulationStepNumber - 1];
            for (const auto& [ReactionId, ReactionStatisticsObject] : SavedReactionsOfWorker)
            {
                auto& ReactionStatisticsOfMain = SavedReactionsOfMain[ReactionId];
                ReactionStatisticsOfMain.ChemicalReactionId = ReactionId;
                ReactionStatisticsOfMain.Counter += ReactionStatisticsObject.Counter;
            }
            SavedReactionsOfWorker.clear();
        }
}

// [VOXEL THREADS 2026-12] NEW: particles are gathered from the blocks to the main container and the time of gathering is saved in the statistics of the execution
void CellEngineSimulationParallelTasksExecutionManager::GatherParticlesFromVoxelSpaceBlocksToMainContainerAndMeasureTime()
{
    const auto StartTimeOfGathering = chrono::steady_clock::now();
    GatherParticlesFromVoxelSpaceBlocksToMainContainer();
    VoxelSpaceBlocksState->ExecutionStatistics.TimeOfGatheringParticlesInSeconds = chrono::duration<double>(chrono::steady_clock::now() - StartTimeOfGathering).count();
}

// [VOXEL THREADS 2026-12] NEW: summary of the execution in the log - parameters, particles, moves, reactions, deferred work, times and measured times of the threads
void CellEngineSimulationParallelTasksExecutionManager::PrintStatisticsOfExecutionInVoxelSpaceBlocks(const CellEngineSimulationExecutionMeasureTimeStatisticsData& MeasureTimeStatisticsOfExecution) const
{
    const auto& ExecutionStatistics = VoxelSpaceBlocksState->ExecutionStatistics;

    LoggersManagerObject.Log(STREAM("SIMULATION IN VOXEL SPACE BLOCKS - steps = " << ExecutionStatistics.NumberOfSteps << " threads = " << ExecutionStatistics.NumberOfWorkerThreads << " blocks = " << ExecutionStatistics.NumberOfBlocks << " (" << ExecutionStatistics.SizeOfBlockX << "x" << ExecutionStatistics.SizeOfBlockY << "x" << ExecutionStatistics.SizeOfBlockZ << ") super block = " << ExecutionStatistics.BlocksInSuperBlockInEachDimension << "^3 blocks"));
    LoggersManagerObject.Log(STREAM("particles before = " << ExecutionStatistics.NumberOfParticlesBeforeExecution << " after = " << ExecutionStatistics.NumberOfParticlesAfterExecution << " moves tried = " << ExecutionStatistics.DiffusionMovesTried << " done = " << ExecutionStatistics.DiffusionMovesDone << " sectors tried = " << ExecutionStatistics.ReactionSectorsTried << " reactions executed = " << ExecutionStatistics.ReactionsExecuted << " migrated = " << ExecutionStatistics.MigratedParticles << " far migrated = " << ExecutionStatistics.FarMigratedParticles << " corrected centers = " << ExecutionStatistics.CentersCorrected));
    LoggersManagerObject.Log(STREAM("deferred reactions to super blocks = " << ExecutionStatistics.ReactionsDeferredToSuperBlocks << " to serial phase = " << ExecutionStatistics.ReactionsDeferredToSerialPhase << " deferred diffusion to super blocks = " << ExecutionStatistics.DiffusionDeferredToSuperBlocks << " to serial phase = " << ExecutionStatistics.DiffusionDeferredToSerialPhase << " steps with super blocks phases = " << ExecutionStatistics.StepsWithSuperBlocksPhases << " errors = " << ExecutionStatistics.ErrorsCounter));
    // [VOXEL THREADS DNA 2026-12] NEW: both counters should stay 0 - a unique id not found in the block of a worker, and a write refused because it would leave the exclusive region
    LoggersManagerObject.Log(STREAM("particles not found by unique id = " << ExecutionStatistics.ParticlesNotFoundByUniqueId << " writes refused outside exclusive region = " << ExecutionStatistics.WritesOutsideExclusiveRegion));
    LoggersManagerObject.Log(STREAM("time of sending = " << ExecutionStatistics.TimeOfSendingParticlesInSeconds << " s simulation = " << ExecutionStatistics.TimeOfSimulationInSeconds << " s (serial phases = " << ExecutionStatistics.TimeOfSerialPhasesInSeconds << " s) gathering = " << ExecutionStatistics.TimeOfGatheringParticlesInSeconds << " s"));
    // [VOXEL THREADS 2026-12] NEW (with FIX of ERROR 5 OF 5): measured times of this execution - sums of all worker threads
    MeasureTimeStatisticsOfExecution.PrintMeasureTime();
}

// [VOXEL THREADS 2026-12] NEW: MAIN FUNCTION - N steps of simulation (chemical reactions and diffusion) of the whole voxel space in colored blocks with C++ threads.
// For the voxel space it replaces GenerateNStepsOfSimulationWithSendingParticlesToThreadsAndGatheringParticlesToMainThreadForWholeCellSpace.
void CellEngineSimulationParallelTasksExecutionManager::GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(const UnsignedInt NumberOfSteps)
{
    try
    {
        auto* MainVoxelSimulationSpace = GetMainVoxelSimulationSpaceForExecutionInVoxelSpaceBlocks();
        if (MainVoxelSimulationSpace == nullptr)
            return;

        std::vector<CellEngineVoxelSimulationSpace*> WorkersSimulationSpaces = GetSimulationSpacesOfWorkerThreadsForVoxelSpaceBlocks(MainVoxelSimulationSpace);
        if (WorkersSimulationSpaces.empty() == true)
        {
            LoggersManagerObject.LogError(STREAM("No simulation space objects for threads - CreateSimulationSpaceForParallelExecution must be called first"));
            return;
        }
        const UnsignedInt NumberOfWorkerThreads = WorkersSimulationSpaces.size();

        CellEngineConfigDataObject.MultiThreaded = true;
        SetZeroForAllParallelExecutionVariables();

        PrepareVoxelSpaceBlocksForThreads(NumberOfWorkerThreads);

        auto& State = *VoxelSpaceBlocksState;
        SetStartValuesOfStatisticsOfExecutionInVoxelSpaceBlocks(NumberOfSteps, NumberOfWorkerThreads);

        SendParticlesFromMainContainerToVoxelSpaceBlocksAndMeasureTime();

        PrepareRequiredLevelsOfChemicalReactionsForVoxelSpaceBlocks();
        PrepareHopProbabilitiesOfParticlesKindsForVoxelSpaceBlocks();
        PrepareKindsWhoseReactionsWalkChainsForVoxelSpaceBlocks();
        State.ExecutionStatistics.BlocksInSuperBlockInEachDimension = State.BlocksInSuperBlockInEachDimension;
        State.ExecutionStatistics.NumberOfParticlesBeforeExecution = CountParticlesInVoxelSpaceBlocks();

        const auto StartTimeOfSimulation = chrono::steady_clock::now();
        ExecuteAllStepsInVoxelSpaceBlocksInWorkerThreads(NumberOfSteps, WorkersSimulationSpaces);
        State.ExecutionStatistics.TimeOfSimulationInSeconds = chrono::duration<double>(chrono::steady_clock::now() - StartTimeOfSimulation).count();

        SumCountersOfWorkerThreadsToStatisticsOfExecutionInVoxelSpaceBlocks();

        // [VOXEL THREADS 2026-12] NEW (with FIX of ERROR 5 OF 5): times measured by the worker threads joined in one sum and added to the object of time statistics
        // of this thread (thread_local CellEngineExecutionTimeStatisticsObject) - the workers have finished, so no synchronization is needed
        const CellEngineSimulationExecutionMeasureTimeStatisticsData MeasureTimeStatisticsOfExecution = JoinMeasuredTimesOfWorkerThreadsInVoxelSpaceBlocks();
        CellEngineExecutionTimeStatisticsObject.AddMeasureTime(MeasureTimeStatisticsOfExecution);

        AddResultsOfExecutionInVoxelSpaceBlocksToVariablesOfMainObject(NumberOfSteps);

        if (VoxelSpaceBlocksOptions.JoinReactionsStatisticsAfterExecution == true)
            JoinStatisticsOfReactionsFromWorkerSimulationSpaces(*MainVoxelSimulationSpace, WorkersSimulationSpaces);

        if (VoxelSpaceBlocksOptions.GatherParticlesToMainContainerAfterExecution == true)
            GatherParticlesFromVoxelSpaceBlocksToMainContainerAndMeasureTime();

        if (VoxelSpaceBlocksOptions.CheckConsistencyOfVoxelSpaceAfterExecution == true)
            State.ExecutionStatistics.ErrorsCounter += CheckConsistencyOfVoxelSpaceAndParticles(true);

        if (VoxelSpaceBlocksOptions.PrintStatistics == true)
            PrintStatisticsOfExecutionInVoxelSpaceBlocks(MeasureTimeStatisticsOfExecution);
    }
    CATCH("generating n steps of simulation in voxel space blocks in threads")
}

// [VOXEL THREADS 2026-12] NEW: number of threads of a parallel scan of the whole voxel space (debug check and fingerprint) - all CPUs of the machine
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::GetNumberOfThreadsForScanOfVoxelSpace()
{
    return std::max<UnsignedInt>(1, std::thread::hardware_concurrency());
}

// [VOXEL THREADS 2026-12] NEW: one particle of the debug check - key of the map, unique id used twice, voxels outside the space or not containing the unique id of the particle,
// center different from the center of the bounding box of its voxels
void CellEngineSimulationParallelTasksExecutionManager::CheckConsistencyOfOneParticleAndItsVoxels(const UniqueIdUInt64Type ParticleUniqueId, const Particle& ParticleObject, CellEngineVoxelSimulationSpace& MainVoxelSimulationSpace, const bool PrintErrors, std::unordered_set<UniqueIdUInt64Type>& AllParticlesUniqueIds, UnsignedInt& NumberOfVoxelsOfParticles, UnsignedInt& NumberOfParticlesWithCenterDifferentFromVoxels, UnsignedInt& NumberOfErrors)
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;

    if (ParticleUniqueId == 0 || ParticleUniqueId != ParticleObject.ParticleUniqueId)
    {
        NumberOfErrors++;
        if (PrintErrors == true)
            LoggersManagerObject.LogError(STREAM("Consistency: key of map " << ParticleUniqueId << " differs from unique id of particle " << ParticleObject.ParticleUniqueId));
        return;
    }

    if (AllParticlesUniqueIds.insert(ParticleUniqueId).second == false)
    {
        NumberOfErrors++;
        if (PrintErrors == true)
            LoggersManagerObject.LogError(STREAM("Consistency: particle " << ParticleUniqueId << " exists twice"));
        return;
    }

    for (const auto& [X, Y, Z] : ParticleObject.ListOfVoxels)
        if (X >= SizeOfSpace || Y >= SizeOfSpace || Z >= SizeOfSpace || MainVoxelSimulationSpace.GetSpaceVoxelForOuterClass(X, Y, Z) != ParticleUniqueId)
        {
            NumberOfErrors++;
            if (PrintErrors == true && NumberOfErrors < 20)
                LoggersManagerObject.LogError(STREAM("Consistency: voxel (" << X << "," << Y << "," << Z << ") of particle " << ParticleUniqueId << " contains " << (X < SizeOfSpace && Y < SizeOfSpace && Z < SizeOfSpace ? MainVoxelSimulationSpace.GetSpaceVoxelForOuterClass(X, Y, Z) : 0)));
        }

    NumberOfVoxelsOfParticles += ParticleObject.ListOfVoxels.size();

    if (ParticleObject.ListOfVoxels.empty() == false && (CellEngineVoxelSimulationSpace::GetCenterOfBoundingBoxOfVoxels(ParticleObject.ListOfVoxels) == ParticleObject.Center) == false)
        NumberOfParticlesWithCenterDifferentFromVoxels++;
}

// [VOXEL THREADS 2026-12] NEW: every not empty voxel must belong to an existing particle (no "ghost voxels") - parallel scan of the whole space, every thread takes
// every NumberOfThreadsForScan-th plane of X
void CellEngineSimulationParallelTasksExecutionManager::CountNotEmptyAndGhostVoxelsOfVoxelSpaceInThreads(CellEngineVoxelSimulationSpace& MainVoxelSimulationSpace, const std::unordered_set<UniqueIdUInt64Type>& AllParticlesUniqueIds, UnsignedInt& NumberOfNotEmptyVoxels, UnsignedInt& NumberOfGhostVoxels)
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;
    const UnsignedInt NumberOfThreadsForScan = GetNumberOfThreadsForScanOfVoxelSpace();

    std::vector<UnsignedInt> NotEmptyVoxelsOfThreads(NumberOfThreadsForScan, 0), GhostVoxelsOfThreads(NumberOfThreadsForScan, 0);
    {
        std::vector<std::jthread> ScanThreads;
        for (UnsignedInt ThreadIndex = 0; ThreadIndex < NumberOfThreadsForScan; ThreadIndex++)
            ScanThreads.emplace_back([&, ThreadIndex]()
            {
                UnsignedInt NotEmptyVoxels = 0, GhostVoxels = 0;
                for (UnsignedInt X = ThreadIndex; X < SizeOfSpace; X += NumberOfThreadsForScan)
                    for (UnsignedInt Y = 0; Y < SizeOfSpace; Y++)
                        for (UnsignedInt Z = 0; Z < SizeOfSpace; Z++)
                            if (const SimulationSpaceVoxel VoxelValue = MainVoxelSimulationSpace.GetSpaceVoxelForOuterClass(X, Y, Z); VoxelValue != 0)
                            {
                                NotEmptyVoxels++;
                                if (AllParticlesUniqueIds.contains(VoxelValue) == false)
                                    GhostVoxels++;
                            }
                NotEmptyVoxelsOfThreads[ThreadIndex] = NotEmptyVoxels;
                GhostVoxelsOfThreads[ThreadIndex] = GhostVoxels;
            });
    }

    NumberOfNotEmptyVoxels = std::accumulate(NotEmptyVoxelsOfThreads.begin(), NotEmptyVoxelsOfThreads.end(), UnsignedInt{ 0 });
    NumberOfGhostVoxels = std::accumulate(GhostVoxelsOfThreads.begin(), GhostVoxelsOfThreads.end(), UnsignedInt{ 0 });
}

// [VOXEL THREADS 2026-12] NEW: debug check - every voxel of every particle contains its unique id, every not empty voxel belongs to an existing particle,
// no particle exists twice. Returns the number of errors.
UnsignedInt CellEngineSimulationParallelTasksExecutionManager::CheckConsistencyOfVoxelSpaceAndParticles(const bool PrintErrors)
{
    UnsignedInt NumberOfErrors = 0;

    try
    {
        auto* MainVoxelSimulationSpace = dynamic_cast<CellEngineVoxelSimulationSpace*>(this);
        if (MainVoxelSimulationSpace == nullptr)
            return 1;

        std::unordered_set<UniqueIdUInt64Type> AllParticlesUniqueIds;
        UnsignedInt NumberOfParticles = 0, NumberOfVoxelsOfParticles = 0, NumberOfParticlesWithCenterDifferentFromVoxels = 0;

        ForEveryParticleInMainContainerAndInVoxelSpaceBlocks([&](const UniqueIdUInt64Type ParticleUniqueId, const Particle& ParticleObject)
        {
            NumberOfParticles++;
            CheckConsistencyOfOneParticleAndItsVoxels(ParticleUniqueId, ParticleObject, *MainVoxelSimulationSpace, PrintErrors, AllParticlesUniqueIds, NumberOfVoxelsOfParticles, NumberOfParticlesWithCenterDifferentFromVoxels, NumberOfErrors);
        });

        UnsignedInt NumberOfNotEmptyVoxels = 0, NumberOfGhostVoxels = 0;
        CountNotEmptyAndGhostVoxelsOfVoxelSpaceInThreads(*MainVoxelSimulationSpace, AllParticlesUniqueIds, NumberOfNotEmptyVoxels, NumberOfGhostVoxels);

        NumberOfErrors += NumberOfGhostVoxels;
        if (NumberOfNotEmptyVoxels != NumberOfVoxelsOfParticles)
            NumberOfErrors++;

        LoggersManagerObject.Log(STREAM("CONSISTENCY OF VOXEL SPACE: particles = " << NumberOfParticles << " voxels of particles = " << NumberOfVoxelsOfParticles << " not empty voxels = " << NumberOfNotEmptyVoxels << " ghost voxels = " << NumberOfGhostVoxels << " particles with center different from voxels = " << NumberOfParticlesWithCenterDifferentFromVoxels << " ERRORS = " << NumberOfErrors));
    }
    CATCH("checking consistency of voxel space and particles")

    return NumberOfErrors;
}

// [VOXEL THREADS 2026-12] NEW: hash of one particle - its unique id, its kind and the hash of its voxels (independent of the order of voxels in the list)
std::uint64_t CellEngineSimulationParallelTasksExecutionManager::GetFingerprintOfOneParticle(const UniqueIdUInt64Type ParticleUniqueId, const Particle& ParticleObject)
{
    std::uint64_t HashOfVoxels = 0;
    for (const auto& [X, Y, Z] : ParticleObject.ListOfVoxels)
        HashOfVoxels = MixBitsForVoxelSpaceBlocks(HashOfVoxels ^ ((static_cast<std::uint64_t>(X) << 32) | (static_cast<std::uint64_t>(Y) << 16) | static_cast<std::uint64_t>(Z)));

    return HashForVoxelSpaceBlocks(ParticleUniqueId, ParticleObject.ParticleKindId, HashOfVoxels, ParticleObject.ListOfVoxels.size());
}

// [VOXEL THREADS 2026-12] NEW: sum of hashes of all not empty voxels of the space - parallel scan, every thread takes every NumberOfThreadsForScan-th plane of X
std::uint64_t CellEngineSimulationParallelTasksExecutionManager::ComputeSumOfHashesOfNotEmptyVoxelsOfVoxelSpaceInThreads(CellEngineVoxelSimulationSpace& MainVoxelSimulationSpace)
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;
    const UnsignedInt NumberOfThreadsForScan = GetNumberOfThreadsForScanOfVoxelSpace();

    std::vector<std::uint64_t> SumOfVoxelsHashesOfThreads(NumberOfThreadsForScan, 0);
    {
        std::vector<std::jthread> ScanThreads;
        for (UnsignedInt ThreadIndex = 0; ThreadIndex < NumberOfThreadsForScan; ThreadIndex++)
            ScanThreads.emplace_back([&, ThreadIndex]()
            {
                std::uint64_t SumOfVoxelsHashes = 0;
                for (UnsignedInt X = ThreadIndex; X < SizeOfSpace; X += NumberOfThreadsForScan)
                    for (UnsignedInt Y = 0; Y < SizeOfSpace; Y++)
                        for (UnsignedInt Z = 0; Z < SizeOfSpace; Z++)
                            if (const SimulationSpaceVoxel VoxelValue = MainVoxelSimulationSpace.GetSpaceVoxelForOuterClass(X, Y, Z); VoxelValue != 0)
                                SumOfVoxelsHashes += HashForVoxelSpaceBlocks(X, Y, Z, VoxelValue);
                SumOfVoxelsHashesOfThreads[ThreadIndex] = SumOfVoxelsHashes;
            });
    }

    return std::accumulate(SumOfVoxelsHashesOfThreads.begin(), SumOfVoxelsHashesOfThreads.end(), std::uint64_t{ 0 });
}

// [VOXEL THREADS 2026-12] NEW: hash of the whole state (particles and voxels) independent of the order in containers - to compare results of executions with different numbers of threads
std::uint64_t CellEngineSimulationParallelTasksExecutionManager::ComputeFingerprintOfVoxelSpaceAndParticles()
{
    std::uint64_t Fingerprint = 0;

    try
    {
        auto* MainVoxelSimulationSpace = dynamic_cast<CellEngineVoxelSimulationSpace*>(this);
        if (MainVoxelSimulationSpace == nullptr)
            return 0;

        // independent of order of particles in containers (sum and xor of hashes of particles) - compares results of executions with different numbers of threads
        std::uint64_t SumOfParticlesHashes = 0, XorOfParticlesHashes = 0, NumberOfParticles = 0;

        ForEveryParticleInMainContainerAndInVoxelSpaceBlocks([&](const UniqueIdUInt64Type ParticleUniqueId, const Particle& ParticleObject)
        {
            const std::uint64_t HashOfParticle = GetFingerprintOfOneParticle(ParticleUniqueId, ParticleObject);
            SumOfParticlesHashes += HashOfParticle;
            XorOfParticlesHashes ^= MixBitsForVoxelSpaceBlocks(HashOfParticle);
            NumberOfParticles++;
        });

        Fingerprint = HashForVoxelSpaceBlocks(SumOfParticlesHashes, XorOfParticlesHashes, ComputeSumOfHashesOfNotEmptyVoxelsOfVoxelSpaceInThreads(*MainVoxelSimulationSpace), NumberOfParticles);
    }
    CATCH("computing fingerprint of voxel space and particles")

    return Fingerprint;
}

// [VOXEL THREADS 2026-12] END OF NEW CODE - parallel execution of the voxel space in colored blocks
