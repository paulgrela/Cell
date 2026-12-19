
#ifndef CELL_ENGINE_SIMULATION_PARALLEL_EXECUTION_MANAGER_H
#define CELL_ENGINE_SIMULATION_PARALLEL_EXECUTION_MANAGER_H

#include <latch>
#include <barrier>

#include "CellEngineTypes.h"
#include "CellEngineBasicParticlesOperations.h"
#include "CellEngineVoxelSpaceBlocksForThreads.h"    // [VOXEL THREADS 2026-12] NEW: options, blocks and state of the parallel execution in colored blocks

class CellEngineSimulationSpace;
class CellEngineVoxelSimulationSpace;    // [VOXEL THREADS 2026-12] NEW: forward declaration for the functions of worker threads
struct ChemicalReactionStatistics;

class CellEngineSimulationParallelTasksExecutionManager : virtual public CellEngineBasicParticlesOperations
{
public:
    static void MoveParticlesOfEveryThreadToMemoryOfItsNUMANode(ParticlesContainer<Particle>& Particles);

public:
    template <class SimulationSpaceType>
    static void CreateSimulationSpaceForParallelExecution(SimulationSpaceForParallelExecutionContainer<CellEngineSimulationSpace>& CellEngineSimulationSpaceForThreadsObjectsPointer, ParticlesContainer<Particle>& Particles);
public:
    static void SetProperParallelTasksPositionsAndProperParallelTasksIndexesForEveryParticlesSector(ParticlesContainer<Particle>& ParticlesSectors);
protected:
    virtual bool CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMPIMultiProcessDiffusion(const ParticleSenderStructForParallelMultiTaskingExecution& ThreadsParticleSenderToInsert, UniqueIdUInt64Type& UniqueIdOfNewCreatedParticle) = 0;
    virtual bool CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMultiThreadedDiffusion(const ParticleSenderStructForParallelMultiTaskingExecution& ThreadsParticleSenderToInsert, const Particle& ParticleObject) = 0;
public:
    [[nodiscard]] SignedInt GetProcessPrevNeighbor(SignedInt ThreadXIndex, SignedInt ThreadYIndex, SignedInt ThreadZIndex) const;
    [[nodiscard]] SignedInt GetProcessNextNeighbor(SignedInt ThreadXIndex, SignedInt ThreadYIndex, SignedInt ThreadZIndex) const;
    void CreateDataForEveryMPIProcessForParallelExecution();
    void CreateDataForEveryThreadForParallelExecution();
public:
    SignedInt GetProcessNeighbor(SignedInt ThreadXIndex, SignedInt ThreadYIndex, SignedInt ThreadZIndex) const;
public:
    virtual void GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInMPIProcesses(bool InBounds, UnsignedInt StartSectorXPosParam, UnsignedInt StartSectorYPosParam, UnsignedInt StartSectorZPosParam, RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam) = 0;
    virtual void GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInThreads(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, bool InBounds, UnsignedInt StartSectorXPosParam, UnsignedInt StartSectorYPosParam, UnsignedInt StartSectorZPosParam, RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam) = 0;
    virtual void GenerateOneStepOfDiffusionForSelectedSpaceForExecutionNonParallel(bool InBounds, UnsignedInt StartSectorXPosParam, UnsignedInt StartSectorYPosParam, UnsignedInt StartSectorZPosParam, RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam) = 0;
public:
    virtual void GenerateOneRandomReactionForSelectedSpace(RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam, bool FindParticlesInProximityBool) = 0;
public:
    void ExchangeParticlesBetweenThreads(UnsignedInt StepOutside, bool StateOfSimulationSpaceDivisionForThreads, bool PrintInfo) const;
    void ExchangeParticlesBetweenThreadsParallelInsert(UnsignedInt StepOutside, bool StateOfSimulationSpaceDivisionForThreads, bool PrintInfo) const;
    void ExchangeParticlesBetweenThreadsParallelExtract(UnsignedInt StepOutside, bool StateOfSimulationSpaceDivisionForThreads, bool PrintInfo) const;
public:
    void CheckParticlesCenters(bool PrintAllParticles);
    void GatherParticlesFromThreadsToParticlesInMainThread();
    void FirstSendParticlesForThreads(bool PrintCenterOfParticleWithThreadIndex, bool PrintTime);
public:
    void GatherCancelledParticlesIndexesFromThreads();
    void GatherParticlesFromThreads();
public:
    void SaveFormerParticlesAsVectorElements();
public:
    void JoinReactionsStatisticsFromThreads(std::vector<std::map<UnsignedInt, ChemicalReactionStatistics>>& SavedReactionsMap, UnsignedInt SimulationStepNumber) const;
private:
    void GenerateOneStepOfSimulationForWholeCellSpaceInOneThreadInVoxelSimulationSpace(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, UnsignedInt ThreadXIndex, UnsignedInt ThreadYIndex, UnsignedInt ThreadZIndex, bool StateOfSimulationSpaceDivisionForThreads, UnsignedInt Step2);
    void GenerateOneStepOfSimulationForWholeCellSpaceInOneThreadInFullAtomSimulationSpace(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, UnsignedInt ThreadXIndex, UnsignedInt ThreadYIndex, UnsignedInt ThreadZIndex, UnsignedInt NumberOfStepsInside, UnsignedInt StepOutside, barrier<>* SyncPoint, UnsignedInt Step2);
    void GenerateOneStepOfSimulationForWholeCellSpaceInOneThread(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, UnsignedInt NumberOfStepsInside, UnsignedInt StepOutside, UnsignedInt ThreadXIndex, UnsignedInt ThreadYIndex, UnsignedInt ThreadZIndex, bool StateOfSimulationSpaceDivisionForThreads, barrier<>* SyncPoint);
    void ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInThreadsInVoxelSimulationSpace(barrier<>* SyncPoint, bool* StateOfSimulationSpaceDivisionForThreads, ThreadIdType CurrentThreadIndexParam, const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, UnsignedInt StepOutside) const;
    void GenerateNStepsOfSimulationForWholeCellSpaceInOneThread(barrier<>* SyncPoint, bool* StateOfSimulationSpaceDivisionForThreads, UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam, const std::shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, latch* AllThreadsReady);
public:
    void GenerateNStepsOfSimulationForWholeCellSpaceInThreads(UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside);
    void GenerateNStepsOfSimulationWithSendingParticlesToThreadsAndGatheringParticlesToMainThreadForWholeCellSpace(UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside, bool PrintTime);
private:
    void GenerateOneStepOfSimulationForWholeCellSpaceInMPIProcess(UnsignedInt NumberOfStepsInside, UnsignedInt StepOutside, UnsignedInt ThreadXIndex, UnsignedInt ThreadYIndex, UnsignedInt ThreadZIndex);
    void GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam);
public:
    void GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside);
private:
    static void SychronizeSimulationExecutedInThreads(barrier<>* SyncPoint, const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData);
    void ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInThreadsInFullAtomSimulationSpace(barrier<>* SyncPoint, const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam) const;
private:
    void ExchangeParticlesBetweenThreadsAndSychronizeSimulationExecutedInMPIProcessesInFullAtomSimulationSpace();
private:
    void ExchangeParticlesBetweenMPIProcessesNotSymmetrical();
    void ExchangeParticlesBetweenMPIProcessesGroup1();
    void ExchangeParticlesBetweenMPIProcessesGroup2();
private:
    void ExchangeParticlesBetweenMPIProcessesSymmetrical();
    void ExchangeParticlesBetweenMPIProcessesStartReceivingParticlesFromAllNeighbors();
    void ExchangeParticlesBetweenMPIProcessesSendParticlesToAllNeighbors();
    void ExchangeParticlesBetweenMPIProcessesPhase1InsertReceivedParticlesAndSendAnswers();
    void ExchangeParticlesBetweenMPIProcessesPhase2RemoveOwnParticlesInsertedByNeighbors();
    void ExchangeParticlesBetweenMPIProcessesWaitForAllSendsAndClearParticlesToSend();
private:
    int PrepareParticlesToSendToNeighborMPIProcess(UnsignedInt NeighborIndex, UnsignedInt MaxNumberOfParticlesInOneMessage);
    void InsertParticlesReceivedFromNeighborMPIProcess(UnsignedInt NeighborIndex, int NumberOfReceivedParticles);
    void RemoveParticlesInsertedByNeighborMPIProcess(UnsignedInt NeighborIndex, int NumberOfAnswers);
public:
    void ExchangeParticlesBetweenThreadsConditionalVariableTwoMutexes(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam) const;
    void ExchangeParticlesBetweenThreadsGroup1ConditionalVariableTwoMutexes(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData) const;
    void ExchangeParticlesBetweenThreadsGroup2ConditionalVariableTwoMutexes(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam) const;
public:
    void ExchangeParticlesBetweenThreadsConditionalVariableOneMutex(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam) const;
    void ExchangeParticlesBetweenThreadsGroup1ConditionalVariableOneMutex(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData) const;
    void ExchangeParticlesBetweenThreadsGroup2ConditionalVariableOneMutex(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam,  UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam) const;
public:
    void SynchronizeWithNeighborByLocalBarrier(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData) const;
    void ExchangeParticlesBetweenThreadsLocalBarrier(const std::shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam) const;
    void ExchangeParticlesBetweenThreadsOneGlobalBarrier(std::barrier<>* SyncPoint, const std::shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam) const;
public:
    void ExchangeParticlesBetweenThreadsByBarrierPhase1(const std::shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, ThreadIdType CurrentThreadIndexParam, UnsignedInt ThreadXIndexParam, UnsignedInt ThreadYIndexParam, UnsignedInt ThreadZIndexParam) const;
    static void ExchangeParticlesBetweenThreadsByBarrierPhase2(const std::shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData);
public:
    void CountAllParticlesInMPI();
    void SetZeroForAllParallelExecutionVariables();
    void GatherAllParallelExecutionVariables();
    void PrintAllExecutionVariables(UnsignedInt PhaseId);
private:
    ParticlesContainer<Particle> GatherParticlesToExchangeBetweenThreads(UnsignedInt TypeOfGet, UnsignedInt ThreadXIndex, UnsignedInt ThreadYIndex, UnsignedInt ThreadZIndex, UnsignedInt& ExchangedParticleCounter, bool StateOfSimulationSpaceDivisionForThreads, bool PrintInfo) const;
public:
    // [VOXEL THREADS 2026-12] BEGIN OF NEW DECLARATIONS - parallel execution of the voxel space with C++ threads in COLORED BLOCKS
    // (algorithm described in CellEngineSimulationParallelTasksExecutionManager.cpp at "BEGIN OF NEW CODE")
    VoxelSpaceBlocksParallelExecutionOptions VoxelSpaceBlocksOptions;    // options of the algorithm - can be changed before every run (e.g. from ImGui)
public:
    void GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(UnsignedInt NumberOfSteps);                                         // MAIN FUNCTION - N steps (reactions + diffusion) with threads
    void GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside);  // the same, steps = outside * inside
    void SendParticlesFromMainContainerToVoxelSpaceBlocks();             // main container -> maps of blocks (nodes are moved, never copied)
    void GatherParticlesFromVoxelSpaceBlocksToMainContainer();           // maps of blocks -> main container (nodes are moved, never copied)
    UnsignedInt CheckConsistencyOfVoxelSpaceAndParticles(bool PrintErrors);    // debug: voxels vs particles, returns number of errors
    std::uint64_t ComputeFingerprintOfVoxelSpaceAndParticles();                  // hash of the whole state - compares runs with different numbers of threads
    [[nodiscard]] const VoxelSpaceBlocksRunStatistics& GetStatisticsOfLastRunInVoxelSpaceBlocks() const;   // statistics of the last run
    // [VOXEL THREADS 2026-12] NEW (used by the ImGui menu VoxelSpaceBlocksSimulationMenu): true between send and gather - then the main container of particles is empty
    [[nodiscard]] bool AreParticlesInVoxelSpaceBlocks() const
    {
        return VoxelSpaceBlocksState != nullptr && VoxelSpaceBlocksState->ParticlesAreInBlocks == true;
    }
private:
    // preparation of a run
    void PrepareVoxelSpaceBlocksForThreads(UnsignedInt NumberOfWorkerThreads);       // geometry, blocks, colors, generators of unique ids, seed, buffers of workers
    void PrepareRequiredLevelsOfChemicalReactionsForVoxelSpaceBlocks();             // size of super blocks and level required by every reaction
    // threads and stages of a step
    friend struct VoxelSpaceBlocksBarrierCompletion;                                // completion function of std::barrier calls ExecuteCompletionOfStageInVoxelSpaceBlocks
    void RunWorkerThreadForVoxelSpaceBlocks(UnsignedInt WorkerIndex, CellEngineVoxelSimulationSpace* WorkerSimulationSpace, std::barrier<VoxelSpaceBlocksBarrierCompletion>* SyncPoint, int CPUForThread);   // function of one worker thread
    void ExecuteCompletionOfStageInVoxelSpaceBlocks() noexcept;                     // switches stages (one thread, while the others wait at the barrier)
    // work in stages
    void ProcessVoxelSpaceBlockInBlocksPhase(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);       // reactions + diffusion of one block
    void ProcessVoxelSpaceSuperBlockInSuperBlocksPhase(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, UnsignedInt SuperBlockIndex, VoxelSpaceBlocksWorkerData& WorkerData);  // deferred work of one super block
    void ProcessSerialPhaseOfVoxelSpaceBlocks(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData);                                       // deferred work for the serial phase
    void ProcessDeferredWorkOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData);   // deferred reactions and diffusion of one block
    void MigrateParticlesOfVoxelSpaceBlockPass1ExtractLeavingParticles(VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);   // migration pass 1: particles leaving the block -> outboxes
    void MigrateParticlesOfVoxelSpaceBlockPass2InsertArrivingParticles(VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);   // migration pass 2: outboxes of neighbors -> the block
    void MigrateFarParticlesOfVoxelSpaceBlocks();                                                                                                    // particles which moved further than to a neighbor (serial)
private:
    // helpers
    void BeginProcessingOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const SimulationSpaceSectorBounds& AllowedRegion);   // block -> object of worker (O(1) swap)
    void EndProcessingOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block);                                                        // object of worker -> block (O(1) swap)
    void CollectParticlesOfSectorOfVoxelSpaceBlock(const ParticlesDetailedContainer<Particle>& ParticlesOfBlock, const VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock, std::vector<UniqueIdUInt64Type>& ParticlesInSector) const;   // candidates of a sector
    [[nodiscard]] UnsignedInt GetIndexOfVoxelSpaceBlockForPoint(const vector3_Real32& Point) const;                                                    // block of a point
    [[nodiscard]] UnsignedInt GetIndexOfSectorInVoxelSpaceBlockForPoint(const VoxelSpaceBlockForThreads& Block, const vector3_Real32& Point) const;    // sector of a point inside a block
    [[nodiscard]] SimulationSpaceSectorBounds GetBoundsOfSectorInVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock) const;   // bounds of a reaction sector
    [[nodiscard]] SimulationSpaceSectorBounds GetAllowedRegionOfVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block) const;                        // exclusive region of a block
    [[nodiscard]] SimulationSpaceSectorBounds GetAllowedRegionOfVoxelSpaceSuperBlock(UnsignedInt SuperBlockIndex) const;                               // exclusive region of a super block
    [[nodiscard]] SimulationSpaceSectorBounds GetWholeVoxelSpaceAsAllowedRegion() const;                                                               // region of the serial phase
    [[nodiscard]] std::uint8_t GetRequiredLevelOfParticleInVoxelSpaceBlocks(const Particle& ParticleObject, bool ParticleIsCandidateForReaction) const;   // 1 - blocks, 2 - super blocks, 3 - serial phase
    // [VOXEL THREADS 2026-12] CHANGED (with FIX of ERROR 3 OF 5): last parameter was "bool ExtentOfNewProduct" - now the placement of the product is given directly
    [[nodiscard]] std::uint8_t GetRequiredLevelOfVoxelsExtentInVoxelSpaceBlocks(UnsignedInt ExtentX, UnsignedInt ExtentY, UnsignedInt ExtentZ, bool ExtentOfNewProductPlacedInRandomPosition) const;   // level by size
    void DeferReactionOfSectorOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock, UnsignedInt ReactionIdNum, std::uint8_t RequiredLevel, VoxelSpaceBlocksWorkerData& WorkerData);   // reaction -> later level
    void DeferDiffusionOfParticleOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block, UniqueIdUInt64Type ParticleUniqueId, std::uint8_t RequiredLevel, VoxelSpaceBlocksWorkerData& WorkerData);                        // diffusion -> later level
    [[nodiscard]] std::tuple<SignedInt, SignedInt, SignedInt> GetDiffusionVectorOfParticleInVoxelSpaceBlocks(UniqueIdUInt64Type ParticleUniqueId) const;   // random vector from hash(seed, step, particle)
    void PrepareOrderOfColorsAndBlocksForNextStepInVoxelSpaceBlocks();                                                                                    // random order of colors, order of blocks
    [[nodiscard]] std::uint64_t GetSeedForSectorOfVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock, std::uint8_t Level) const;   // seed from hash(seed, step, sector)
private:
    std::unique_ptr<VoxelSpaceBlocksStateForThreads> VoxelSpaceBlocksState;    // blocks, maps of particles, counters - created at the first run, kept between runs
    // [VOXEL THREADS 2026-12] END OF NEW DECLARATIONS
private:
    SimulationSpaceForParallelExecutionContainer<CellEngineSimulationSpace>& SimulationSpaceDataForThreads;
public:
    CellEngineSimulationParallelTasksExecutionManager();
};

#endif
