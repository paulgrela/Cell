
#ifndef CELL_ENGINE_SIMULATION_PARALLEL_EXECUTION_MANAGER_H
#define CELL_ENGINE_SIMULATION_PARALLEL_EXECUTION_MANAGER_H

#include <latch>
#include <barrier>

#include "CellEngineTypes.h"
#include "CellEngineBasicParticlesOperations.h"
#include "CellEngineVoxelSpaceBlocksForThreads.h"

class CellEngineSimulationSpace;
class CellEngineVoxelSimulationSpace;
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
    // NEW PARALLEL EXECUTION OF THE VOXEL SPACE WITH C++ THREADS - COLORED BLOCKS (description in CellEngineSimulationParallelTasksExecutionManager.cpp)
    VoxelSpaceBlocksParallelExecutionOptions VoxelSpaceBlocksOptions;
public:
    void GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(UnsignedInt NumberOfSteps);
    void GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside);
    void SendParticlesFromMainContainerToVoxelSpaceBlocks();
    void GatherParticlesFromVoxelSpaceBlocksToMainContainer();
    UnsignedInt CheckConsistencyOfVoxelSpaceAndParticles(bool PrintErrors);
    std::uint64_t ComputeFingerprintOfVoxelSpaceAndParticles();
    [[nodiscard]] const VoxelSpaceBlocksRunStatistics& GetStatisticsOfLastRunInVoxelSpaceBlocks() const;
private:
    void PrepareVoxelSpaceBlocksForThreads(UnsignedInt NumberOfWorkerThreads);
    void PrepareRequiredLevelsOfChemicalReactionsForVoxelSpaceBlocks();
    friend struct VoxelSpaceBlocksBarrierCompletion;
    void RunWorkerThreadForVoxelSpaceBlocks(UnsignedInt WorkerIndex, CellEngineVoxelSimulationSpace* WorkerSimulationSpace, std::barrier<VoxelSpaceBlocksBarrierCompletion>* SyncPoint, int CPUForThread);
    void ExecuteCompletionOfStageInVoxelSpaceBlocks() noexcept;
    void ProcessVoxelSpaceBlockInBlocksPhase(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);
    void ProcessVoxelSpaceSuperBlockInSuperBlocksPhase(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, UnsignedInt SuperBlockIndex, VoxelSpaceBlocksWorkerData& WorkerData);
    void ProcessSerialPhaseOfVoxelSpaceBlocks(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData);
    void ProcessDeferredWorkOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData);
    void MigrateParticlesOfVoxelSpaceBlockPass1ExtractLeavingParticles(VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);
    void MigrateParticlesOfVoxelSpaceBlockPass2InsertArrivingParticles(VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);
    void MigrateFarParticlesOfVoxelSpaceBlocks();
private:
    void BeginProcessingOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const SimulationSpaceSectorBounds& AllowedRegion);
    void EndProcessingOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block);
    void CollectParticlesOfSectorOfVoxelSpaceBlock(const ParticlesDetailedContainer<Particle>& ParticlesOfBlock, const VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock, std::vector<UniqueIdUInt64Type>& ParticlesInSector) const;
    [[nodiscard]] UnsignedInt GetIndexOfVoxelSpaceBlockForPoint(const vector3_Real32& Point) const;
    [[nodiscard]] UnsignedInt GetIndexOfSectorInVoxelSpaceBlockForPoint(const VoxelSpaceBlockForThreads& Block, const vector3_Real32& Point) const;
    [[nodiscard]] SimulationSpaceSectorBounds GetBoundsOfSectorInVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock) const;
    [[nodiscard]] SimulationSpaceSectorBounds GetAllowedRegionOfVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block) const;
    [[nodiscard]] SimulationSpaceSectorBounds GetAllowedRegionOfVoxelSpaceSuperBlock(UnsignedInt SuperBlockIndex) const;
    [[nodiscard]] SimulationSpaceSectorBounds GetWholeVoxelSpaceAsAllowedRegion() const;
    [[nodiscard]] std::uint8_t GetRequiredLevelOfParticleInVoxelSpaceBlocks(const Particle& ParticleObject, bool ParticleIsCandidateForReaction) const;
    [[nodiscard]] std::uint8_t GetRequiredLevelOfVoxelsExtentInVoxelSpaceBlocks(UnsignedInt ExtentX, UnsignedInt ExtentY, UnsignedInt ExtentZ, bool ExtentOfNewProduct) const;
    void DeferReactionOfSectorOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock, UnsignedInt ReactionIdNum, std::uint8_t RequiredLevel, VoxelSpaceBlocksWorkerData& WorkerData);
    void DeferDiffusionOfParticleOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block, UniqueIdUInt64Type ParticleUniqueId, std::uint8_t RequiredLevel, VoxelSpaceBlocksWorkerData& WorkerData);
    [[nodiscard]] std::tuple<SignedInt, SignedInt, SignedInt> GetDiffusionVectorOfParticleInVoxelSpaceBlocks(UniqueIdUInt64Type ParticleUniqueId) const;
    void PrepareOrderOfColorsAndBlocksForNextStepInVoxelSpaceBlocks();
    [[nodiscard]] std::uint64_t GetSeedForSectorOfVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock, std::uint8_t Level) const;
private:
    std::unique_ptr<VoxelSpaceBlocksStateForThreads> VoxelSpaceBlocksState;
private:
    SimulationSpaceForParallelExecutionContainer<CellEngineSimulationSpace>& SimulationSpaceDataForThreads;
public:
    CellEngineSimulationParallelTasksExecutionManager();
};

#endif
