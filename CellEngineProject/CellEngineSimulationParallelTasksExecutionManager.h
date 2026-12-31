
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
    VoxelSpaceBlocksParallelExecutionOptions VoxelSpaceBlocksOptions;    // options of the algorithm - can be changed before every execution (e.g. from ImGui)
public:
    [[nodiscard]] static std::uint8_t GetRequiredLevelOfSpecialReactionFunctionForVoxelSpaceBlocks(const ChemicalReaction& ReactionObject);   // [VOXEL THREADS DNA 2026-12] NEW: what the special function of a reaction writes decides its level (1 blocks, 2 super blocks, 3 serial phase)
    void GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(UnsignedInt NumberOfSteps);                                         // MAIN FUNCTION - N steps (reactions + diffusion) with threads
    void GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(UnsignedInt NumberOfStepsOutside, UnsignedInt NumberOfStepsInside);  // the same, steps = outside * inside
    void SendParticlesFromMainContainerToVoxelSpaceBlocks();             // main container -> maps of blocks (nodes are moved, never copied)
private:
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of SendParticlesFromMainContainerToVoxelSpaceBlocks and of GatherParticlesFromVoxelSpaceBlocksToMainContainer
    void SendOneParticleFromMainContainerToItsVoxelSpaceBlock(ParticleNodeHandleType&& Node);                                          // one particle -> block of its center
    void UpdateMaximalExtentOfParticlesSentToVoxelSpaceBlocks(const Particle& ParticleObject);                                         // the largest sizes of existing particles
    void ReserveUniqueIdOfParticleSentToVoxelSpaceBlockInGeneratorOfItsPrefix(UniqueIdUInt64Type ParticleUniqueId);                    // existing unique id never created again
    void GatherParticlesOfOneVoxelSpaceBlockToMainContainer(VoxelSpaceBlockForThreads& Block, ParticlesDetailedContainer<Particle>& ParticlesInMainContainer, UnsignedInt& NumberOfConflicts);   // one block -> main container
    void GatherParticlesKeptAsideToMainContainer(ParticlesDetailedContainer<Particle>& ParticlesInMainContainer);                      // particles which were not in any block
public:
    void GatherParticlesFromVoxelSpaceBlocksToMainContainer();           // maps of blocks -> main container (nodes are moved, never copied)
    UnsignedInt CheckConsistencyOfVoxelSpaceAndParticles(bool PrintErrors);    // debug: voxels vs particles, returns number of errors
    std::uint64_t ComputeFingerprintOfVoxelSpaceAndParticles();                  // hash of the whole state - compares executions with different numbers of threads
private:
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of CheckConsistencyOfVoxelSpaceAndParticles and of ComputeFingerprintOfVoxelSpaceAndParticles
    [[nodiscard]] static UnsignedInt GetNumberOfThreadsForScanOfVoxelSpace();                                                          // all CPUs of the machine
    void CheckConsistencyOfOneParticleAndItsVoxels(UniqueIdUInt64Type ParticleUniqueId, const Particle& ParticleObject, CellEngineVoxelSimulationSpace& MainVoxelSimulationSpace, bool PrintErrors, std::unordered_set<UniqueIdUInt64Type>& AllParticlesUniqueIds, UnsignedInt& NumberOfVoxelsOfParticles, UnsignedInt& NumberOfParticlesWithCenterDifferentFromVoxels, UnsignedInt& NumberOfErrors);   // one particle of the debug check
    void CountNotEmptyAndGhostVoxelsOfVoxelSpaceInThreads(CellEngineVoxelSimulationSpace& MainVoxelSimulationSpace, const std::unordered_set<UniqueIdUInt64Type>& AllParticlesUniqueIds, UnsignedInt& NumberOfNotEmptyVoxels, UnsignedInt& NumberOfGhostVoxels);   // parallel scan of the whole space
    [[nodiscard]] static std::uint64_t GetFingerprintOfOneParticle(UniqueIdUInt64Type ParticleUniqueId, const Particle& ParticleObject);   // hash of one particle
    [[nodiscard]] std::uint64_t ComputeSumOfHashesOfNotEmptyVoxelsOfVoxelSpaceInThreads(CellEngineVoxelSimulationSpace& MainVoxelSimulationSpace);   // parallel scan of the whole space
    // [VOXEL THREADS 2026-12] NEW (refactoring): calls FunctionForParticleObject(unique id, particle) for every particle of the main container, of the blocks and of the particles
    // kept aside - used by the debug check and by the fingerprint
    template <class FunctionForParticle> void ForEveryParticleInMainContainerAndInVoxelSpaceBlocks(FunctionForParticle&& FunctionForParticleObject)
    {
        for (const auto& [ParticleUniqueId, ParticleObject] : Particles[0][0][0].Particles)
            FunctionForParticleObject(ParticleUniqueId, ParticleObject);

        if (VoxelSpaceBlocksState != nullptr)
        {
            for (const auto& Block : VoxelSpaceBlocksState->Blocks)
                for (const auto& [ParticleUniqueId, ParticleObject] : Block.Particles)
                    FunctionForParticleObject(ParticleUniqueId, ParticleObject);

            for (const auto& Node : VoxelSpaceBlocksState->ParticlesWithoutVoxels)
                FunctionForParticleObject(Node.key(), Node.mapped());
        }
    }
public:
    [[nodiscard]] const VoxelSpaceBlocksExecutionStatistics& GetStatisticsOfLastExecutionInVoxelSpaceBlocks() const;   // statistics of the last execution
    // [VOXEL THREADS 2026-12] NEW (used by the ImGui menu VoxelSpaceBlocksSimulationMenu): true between send and gather - then the main container of particles is empty
    [[nodiscard]] bool AreParticlesInVoxelSpaceBlocks() const
    {
        return VoxelSpaceBlocksState != nullptr && VoxelSpaceBlocksState->ParticlesAreInBlocks == true;
    }
private:
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads
    [[nodiscard]] CellEngineVoxelSimulationSpace* GetMainVoxelSimulationSpaceForExecutionInVoxelSpaceBlocks();                       // object from which an execution may be started, nullptr = not possible
    [[nodiscard]] std::vector<CellEngineVoxelSimulationSpace*> GetSimulationSpacesOfWorkerThreadsForVoxelSpaceBlocks(const CellEngineVoxelSimulationSpace* MainVoxelSimulationSpace);   // objects of threads used as workers
    void SetStartValuesOfStatisticsOfExecutionInVoxelSpaceBlocks(UnsignedInt NumberOfSteps, UnsignedInt NumberOfWorkerThreads);      // empty statistics with parameters and geometry
    [[nodiscard]] UnsignedInt CountParticlesInVoxelSpaceBlocks() const;                                                              // number of all particles kept in the blocks
    void SendParticlesFromMainContainerToVoxelSpaceBlocksAndMeasureTime();                                                           // sending with the time saved in the statistics
    void ExecuteAllStepsInVoxelSpaceBlocksInWorkerThreads(UnsignedInt NumberOfSteps, std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpaces);   // all steps done by the worker threads
    void SetIndexesOfParallelTasksOfWorkerSimulationSpacesForExecution(const std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpaces, std::vector<ThreadIdType>& FormerParallelTaskIndexes);   // indexes 1, 2, ... for workers
    void ClearDeferredWorkOfAllVoxelSpaceBlocks();                                                                                   // empty buffers of deferred reactions and diffusion
    void SetStartValuesOfStateForExecutionInVoxelSpaceBlocks(UnsignedInt NumberOfSteps);                                             // counters, atomic variables, order of colors of the first step
    void StartWorkerThreadsAndWaitForEndOfAllStepsInVoxelSpaceBlocks(const std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpaces);   // worker threads do all the steps
    void SumCountersOfWorkerThreadsToStatisticsOfExecutionInVoxelSpaceBlocks();                                                      // counters of workers -> statistics of the execution
    [[nodiscard]] CellEngineSimulationExecutionMeasureTimeStatisticsData JoinMeasuredTimesOfWorkerThreadsInVoxelSpaceBlocks();       // measured times of workers joined in one sum
    void AddResultsOfExecutionInVoxelSpaceBlocksToVariablesOfMainObject(UnsignedInt NumberOfSteps);                                   // counters of reactions and diffusion -> main object
    void JoinStatisticsOfReactionsFromWorkerSimulationSpaces(CellEngineVoxelSimulationSpace& MainVoxelSimulationSpace, const std::vector<CellEngineVoxelSimulationSpace*>& WorkersSimulationSpaces);   // statistics of reactions -> main object
    void GatherParticlesFromVoxelSpaceBlocksToMainContainerAndMeasureTime();                                                         // gathering with the time saved in the statistics
    void PrintStatisticsOfExecutionInVoxelSpaceBlocks(const CellEngineSimulationExecutionMeasureTimeStatisticsData& MeasureTimeStatisticsOfExecution) const;   // summary of the execution in the log
private:
    // preparation of an execution
    void PrepareVoxelSpaceBlocksForThreads(UnsignedInt NumberOfWorkerThreads);       // geometry, blocks, colors, generators of unique ids, seed, buffers of workers
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of PrepareVoxelSpaceBlocksForThreads
    [[nodiscard]] static UnsignedInt GetSizeOfSectorForVoxelSpaceBlocks(UnsignedInt SizeOfSectorInConfig, UnsignedInt SizeOfSpace);   // size of a reaction sector in one dimension
    [[nodiscard]] UnsignedInt GetSizeOfBlockForVoxelSpaceBlocks(UnsignedInt SizeOfSector) const;                                      // multiple of the sector, from MinimalSizeOfBlock
    [[nodiscard]] bool HaveVoxelSpaceBlocksToBeBuiltAgain(UnsignedInt SizeOfSpace, UnsignedInt SizeOfBlockX, UnsignedInt SizeOfBlockY, UnsignedInt SizeOfBlockZ, UnsignedInt SizeOfSectorX, UnsignedInt SizeOfSectorY, UnsignedInt SizeOfSectorZ) const;   // changed geometry
    void SaveParticlesAndCountersOfUniqueIdsOfOldVoxelSpaceBlocks();                                                                  // particles -> main container, counters saved
    void SetGeometryOfVoxelSpaceBlocks(UnsignedInt SizeOfSpace, UnsignedInt SizeOfBlockX, UnsignedInt SizeOfBlockY, UnsignedInt SizeOfBlockZ, UnsignedInt SizeOfSectorX, UnsignedInt SizeOfSectorY, UnsignedInt SizeOfSectorZ);   // sizes, halos, numbers of blocks
    void BuildAllVoxelSpaceBlocksWithTheirColors();                                                                                   // all blocks with 8 colors
    void BuildOneVoxelSpaceBlock(UnsignedInt BlockXIndex, UnsignedInt BlockYIndex, UnsignedInt BlockZIndex);                          // indexes, bounds, generator of unique ids, color
    void SetSeedOfVoxelSpaceBlocksFromOptions();                                                                                      // seed from the options or drawn once
    void PrepareDataOfWorkerThreadsForVoxelSpaceBlocks(UnsignedInt NumberOfWorkerThreads);                                            // one data object per worker thread
    void PrepareRequiredLevelsOfChemicalReactionsForVoxelSpaceBlocks();             // size of super blocks and level required by every reaction
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of PrepareRequiredLevelsOfChemicalReactionsForVoxelSpaceBlocks
    [[nodiscard]] static UnsignedInt GetHaloNeededByProductOfReaction(UnsignedInt Extent, bool PlacedInRandomPosition);               // halo needed by one product
    void GetMaximalHaloNeededByProductsOfAllReactions(UnsignedInt& MaximalHaloNeededByProductsX, UnsignedInt& MaximalHaloNeededByProductsY, UnsignedInt& MaximalHaloNeededByProductsZ) const;   // the largest halo of any product
    [[nodiscard]] UnsignedInt GetNumberOfBlocksInSuperBlockInEachDimension() const;                                                   // k of a super block of k x k x k blocks
    void BuildAllVoxelSpaceSuperBlocksWithTheirColors(UnsignedInt BlocksInSuperBlock);                                                // super blocks with 8 colors
    [[nodiscard]] bool DoesReactionRequireSerialPhaseByItsKindsOfParticles(const ChemicalReaction& ReactionObject) const;             // nucleic acids, linked particles, special function
    void MoveLinkedGroupOfParticlesInDiffusionInsideVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, UniqueIdUInt64Type ParticleUniqueId, Particle& ParticleObject, VoxelSpaceBlocksWorkerData& WorkerData) const;   // [VOXEL THREADS DNA 2026-12] NEW: a complex of linked particles diffuses as one body
    [[nodiscard]] std::uint8_t GetRequiredLevelOfChemicalReactionForVoxelSpaceBlocks(const ChemicalReaction& ReactionObject) const;   // level required by one reaction
    void PrepareRequiredLevelOfEveryChemicalReactionForVoxelSpaceBlocks();                                                            // levels of all reactions
    // threads and stages of a step
    friend struct VoxelSpaceBlocksBarrierCompletion;                                // completion function of std::barrier calls ExecuteCompletionOfStageInVoxelSpaceBlocks
    void ExecuteWorkerThreadForVoxelSpaceBlocks(UnsignedInt WorkerIndex, CellEngineVoxelSimulationSpace* WorkerSimulationSpace, std::barrier<VoxelSpaceBlocksBarrierCompletion>* SyncPoint, int CPUForThread);   // function of one worker thread
    void ExecuteCompletionOfStageInVoxelSpaceBlocks() noexcept;                     // switches stages (one thread, while the others wait at the barrier)
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of ExecuteCompletionOfStageInVoxelSpaceBlocks and of ExecuteWorkerThreadForVoxelSpaceBlocks
    void SwitchToNextStageOfStepInVoxelSpaceBlocks();                                                   // blocks -> (super blocks) -> serial phase -> migration -> next step
    void ExecuteSerialPhaseAndSwitchToMigrationInVoxelSpaceBlocks();                                    // serial phase executed by this one thread
    void FinishStepAndPrepareNextStepInVoxelSpaceBlocks();                                              // far migration, flags cleared, order of colors of the next step
    [[nodiscard]] UnsignedInt TakeIndexOfNextWorkItemInVoxelSpaceBlocks();                              // atomic counter - dynamic scheduling between the threads
    void ExecuteWorkItemsOfCurrentStageInVoxelSpaceBlocks(UnsignedInt Stage, CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData);   // work of one thread in the current stage
    void ProcessBlocksOfColorOfCurrentPhaseInVoxelSpaceBlocks(UnsignedInt Stage, CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData);        // blocks of the color of the phase
    void ProcessSuperBlocksOfColorOfCurrentPhaseInVoxelSpaceBlocks(UnsignedInt Stage, CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData);   // super blocks of the color of the phase
    void ProcessMigrationPass1OfVoxelSpaceBlocksInCurrentStage(VoxelSpaceBlocksWorkerData& WorkerData);  // all blocks - extracting leaving particles
    void ProcessMigrationPass2OfVoxelSpaceBlocksInCurrentStage(VoxelSpaceBlocksWorkerData& WorkerData);  // all blocks - inserting arriving particles
    static void HandOverMeasuredTimesOfWorkerThreadInVoxelSpaceBlocks(VoxelSpaceBlocksWorkerData& WorkerData);   // measured times of the thread handed over at its end
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of ProcessVoxelSpaceBlockInBlocksPhase
    [[nodiscard]] static bool AreChemicalReactionsExecutedInSimulation();                 // type of simulation is not "only diffusion"
    [[nodiscard]] static bool IsDiffusionExecutedInSimulation();                          // type of simulation is not "only reactions"
    static void ClearDeferredWorkOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block);     // buffers of deferred reactions and diffusion of one block
    void ClearBuffersOfSectorsAndOfDiffusionOfWorker(VoxelSpaceBlocksWorkerData& WorkerData) const;   // candidates of sectors and list of particles to diffuse
    [[nodiscard]] std::uint8_t GetRequiredLevelOfParticleOfVoxelSpaceBlockAndCorrectItsCenter(const VoxelSpaceBlockForThreads& Block, Particle& ParticleObject, VoxelSpaceBlocksWorkerData& WorkerData) const;   // level by size, center corrected
    void AddParticleOfVoxelSpaceBlockToSectorForChemicalReactions(const VoxelSpaceBlockForThreads& Block, UniqueIdUInt64Type ParticleUniqueId, const Particle& ParticleObject, std::uint8_t RequiredLevelOfExtent, VoxelSpaceBlocksWorkerData& WorkerData) const;   // candidate of the sector of its center
    void CollectParticlesOfVoxelSpaceBlockToSectorsAndToListOfDiffusion(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, const VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData) const;   // ONE PASS over particles of the block
    void ExecuteChemicalReactionsInAllSectorsOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);           // one reaction in every sector
    void ExecuteOneRandomChemicalReactionInSectorOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndex, VoxelSpaceBlocksWorkerData& WorkerData);   // one reaction in one sector
    void ExecuteDiffusionOfAllParticlesOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);                 // diffusion of particles of the block
    void MoveParticleInDiffusionInsideVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, UniqueIdUInt64Type ParticleUniqueId, Particle& ParticleObject, VoxelSpaceBlocksWorkerData& WorkerData) const;   // one particle moved by its random vector
    // work in stages
    void ProcessVoxelSpaceBlockInBlocksPhase(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, VoxelSpaceBlocksWorkerData& WorkerData);       // reactions + diffusion of one block
    void ProcessVoxelSpaceSuperBlockInSuperBlocksPhase(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, UnsignedInt SuperBlockIndex, VoxelSpaceBlocksWorkerData& WorkerData);  // deferred work of one super block
    void ProcessSerialPhaseOfVoxelSpaceBlocks(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlocksWorkerData& WorkerData);                                       // deferred work for the serial phase
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of ProcessDeferredWorkOfVoxelSpaceBlock
    [[nodiscard]] static UnsignedInt GetIndexOfListOfDeferredWorkForLevel(std::uint8_t Level);     // [0] - super blocks phases, [1] - serial phase
    void MarkThatDeferredWorkExistsForLevel(std::uint8_t RequiredLevel);                           // the stage of this level will be executed in this step
    [[nodiscard]] bool DoesDeferredReactionOfSectorOfVoxelSpaceBlockRequireSerialPhase(const ParticlesDetailedContainer<Particle>& ParticlesOfBlock, const std::vector<UniqueIdUInt64Type>& ParticlesInSector, const DeferredReactionInVoxelSpaceBlockSector& DeferredReaction) const;   // sector or chosen reaction needs level 3
    void ExecuteDeferredChemicalReactionsOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData);   // all deferred sectors of the block
    void ExecuteDeferredChemicalReactionInSectorOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, const DeferredReactionInVoxelSpaceBlockSector& DeferredReaction, std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData);   // one deferred sector
    void ExecuteDeferredDiffusionOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData);   // all deferred particles of the block
    void ProcessDeferredWorkOfVoxelSpaceBlock(CellEngineVoxelSimulationSpace& WorkerSimulationSpace, VoxelSpaceBlockForThreads& Block, std::uint8_t CurrentLevel, VoxelSpaceBlocksWorkerData& WorkerData);   // deferred reactions and diffusion of one block
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of MigrateParticlesOfVoxelSpaceBlockPass1ExtractLeavingParticles
    [[nodiscard]] bool ExtractParticleLeavingVoxelSpaceBlockToOutbox(VoxelSpaceBlockForThreads& Block, ParticlesDetailedContainer<Particle>::iterator ParticleIterator);   // one particle -> outbox of its direction
    static void SortParticlesInOutboxesOfVoxelSpaceBlock(VoxelSpaceBlockForThreads& Block);                                                                                // outboxes sorted by unique id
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
    [[nodiscard]] std::tuple<SignedInt, SignedInt, SignedInt> GetDiffusionVectorOfParticleInVoxelSpaceBlocks(UniqueIdUInt64Type ParticleUniqueId, UniqueIdUInt32Type ParticleKindId) const;   // random vector from hash(seed, step, particle)
    void PrepareOrderOfColorsAndBlocksForNextStepInVoxelSpaceBlocks();                                                                                    // random order of colors, order of blocks
    [[nodiscard]] std::uint64_t GetSeedForSectorOfVoxelSpaceBlock(const VoxelSpaceBlockForThreads& Block, UnsignedInt SectorIndexInBlock, std::uint8_t Level) const;   // seed from hash(seed, step, sector)
    // [DIFFUSION 2026-12] NEW: one hop probability per kind of particle, so that a large particle moves more slowly than a small one
    void PrepareHopProbabilitiesOfParticlesKindsForVoxelSpaceBlocks();
    // [REACTIONS WHICH WALK A CHAIN 2026-12] NEW: marks the kinds whose reactions read or write along a chain of nucleic acid, so that such
    // a reaction is executed in the serial phase even when the particle itself carries no link, as a polymerase before it docks does not
    void PrepareKindsWhoseReactionsWalkChainsForVoxelSpaceBlocks();                                                             // table filled once, from the radius of every kind
    [[nodiscard]] std::uint32_t GetHopThresholdOfParticleKind(UniqueIdUInt32Type ParticleKindId) const;                            // 0 = never hops, 2^32-1 = hops at every step
private:
    std::unique_ptr<VoxelSpaceBlocksStateForThreads> VoxelSpaceBlocksState;    // blocks, maps of particles, counters - created at the first execution, kept between executions
protected:
    // [THE SERIAL PHASE READS EVERY BLOCK 2026-12] NEW: read access to the blocks, so that a reaction running in the serial phase can find a
    // particle linked to it wherever in the space it lies. Nothing is changed through this - the blocks stay private and are only looked into.
    [[nodiscard]] VoxelSpaceBlocksStateForThreads* GetStateOfVoxelSpaceBlocksForReactionsWithLinks() const { return VoxelSpaceBlocksState.get(); }
private:
    // [DIFFUSION 2026-12] NEW: indexed by ParticleKindId. Empty means every particle hops at every step, which is what the code did before.
    std::vector<std::uint32_t> HopThresholdsOfParticlesKinds;
    // [REACTIONS WHICH WALK A CHAIN 2026-12] NEW: one byte for every kind, so the hot path costs one reading and no search
    std::vector<std::uint8_t> KindsWhoseReactionsWalkChains;
    // [VOXEL THREADS 2026-12] END OF NEW DECLARATIONS
private:
    SimulationSpaceForParallelExecutionContainer<CellEngineSimulationSpace>& SimulationSpaceDataForThreads;
public:
    CellEngineSimulationParallelTasksExecutionManager();
};

#endif
