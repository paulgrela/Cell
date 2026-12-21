#ifndef CELL_ENGINE_VOXEL_SPACE_BLOCKS_FOR_THREADS_H
#define CELL_ENGINE_VOXEL_SPACE_BLOCKS_FOR_THREADS_H

#include <array>
#include <atomic>
#include <limits>
#include <tuple>
#include <vector>
#include <cstdint>

#include "CellEngineTypes.h"
#include "CellEngineParticle.h"
#include "CellEngineParticleUniqueIdGenerator.h"
#include "CellEngineSimulationExecutionMeasureTimeStatisticsData.h"

// [VOXEL THREADS 2026-12] NEW FILE - the whole file is new (types used by the parallel execution of the voxel space in colored blocks)
//
// PARALLEL SIMULATION OF THE VOXEL SPACE WITH STANDARD C++ THREADS - "COLORED BLOCKS" (sublattice / checkerboard decomposition).
// The whole algorithm is described in CellEngineSimulationParallelTasksExecutionManager.cpp at "BEGIN OF NEW CODE".
// In short: one shared voxel cube, the space is divided into blocks, the blocks get 8 colors (parity of block indexes in x, y, z), in one phase all threads
// process only blocks of one color, so two blocks processed at the same time are always separated by a whole block and the exclusive regions
// (block + halo of half a block) of all threads are disjoint - no mutex is needed for voxels nor for particles. Particles are kept in maps of blocks.

// options of the algorithm - member VoxelSpaceBlocksOptions of CellEngineSimulationParallelTasksExecutionManager, can be changed before every execution
struct VoxelSpaceBlocksParallelExecutionOptions
{
    UnsignedInt NumberOfWorkerThreads = 0;                              // 0 = all thread objects (NumberOfXParallelTasksInSimulation * Y * Z); more is not possible
    UnsignedInt MinimalSizeOfBlock = 0;                                 // 0 = size of reaction sector (32); a block is always a multiple of the reaction sector
    bool NucleicAcidsAndLinkedParticlesReactionsInSerialPhase = false;  // [VOXEL THREADS DNA 2026-12] CHANGED: true = the old conservative rule - every sector which holds a nucleic acid or a linked
                                                                       // particle, and every reaction with a special function, goes to the serial phase. false (new) = every reaction gets the level
                                                                       // it needs from its special function: walking and reading the chain and the continue reactions of transcription and translation
                                                                       // in the blocks level, docking to DNA or RNA in the super blocks level, cutting and linking of strands in the serial phase
    bool PinWorkerThreadsToCPUs = true;                                 // worker thread w is bound to CellEngineThreadPinning::GetCPUsForThreads()[w]
    bool JoinReactionsStatisticsAfterExecution = true;                        // SavedReactionsMap of workers is added to the main object and cleared
    bool GatherParticlesToMainContainerAfterExecution = true;                 // false = particles stay in blocks for the next execution (faster), but main container is empty
    bool CheckConsistencyOfVoxelSpaceAfterExecution = false;                  // debug: O(size of space) check that voxels and particles agree
    bool PrintStatistics = true;                                        // one summary of the execution in the log
    std::uint64_t Seed = 0;                                             // 0 = random seed; any other value gives executions identical for any number of threads
};

// result of CellEngineVoxelSimulationSpace::GenerateOneRandomReactionForVoxelSpaceBlockSector
enum class ResultOfReactionInVoxelSpaceBlockSector : std::uint8_t
{
    NoReactionPossible = 0,
    ReactionExecuted = 1,
    ReactionNotExecuted = 2,
    ReactionDeferredToHigherLevel = 3                                   // chosen reaction needs a larger exclusive region - it is executed in a later level
};

// levels of work: 1 - blocks (exclusive region = block + half of block), 2 - super blocks (k x k x k blocks + half of super block),
// 3 - serial phase (one thread, whole space). Everything that does not fit into the exclusive region of a level goes to the next level.
constexpr std::uint8_t VoxelSpaceBlocksLevelOfBlocks = 1;
constexpr std::uint8_t VoxelSpaceBlocksLevelOfSuperBlocks = 2;
constexpr std::uint8_t VoxelSpaceBlocksLevelOfSerialPhase = 3;

constexpr UnsignedInt NoChosenReactionInVoxelSpaceBlockSector = std::numeric_limits<UnsignedInt>::max();    // deferred sector without chosen reaction (chosen later)

// unique id of a particle created in a block = ((block index + 1) << 44) | counter of the block
constexpr unsigned NumberOfBitsOfCounterInParticleUniqueIdCreatedInVoxelSpaceBlock = 44;

// reaction of one sector deferred to a later level
struct DeferredReactionInVoxelSpaceBlockSector
{
    UnsignedInt SectorIndexInBlock = 0;                                 // sector inside the block
    UnsignedInt ReactionIdNum = NoChosenReactionInVoxelSpaceBlockSector; // reaction already chosen or NoChosenReactionInVoxelSpaceBlockSector
};

// node of a map of particles - extracted from one map and inserted to another, so a particle is moved between blocks without copying
using ParticleNodeHandleType = ParticlesDetailedContainer<Particle>::node_type;

// one block of the voxel space (alignas(64) - two blocks never share a cache line, so threads working on neighbor blocks do not disturb each other)
struct alignas(64) VoxelSpaceBlockForThreads
{
    UnsignedInt BlockIndex = 0;                                         // (BlockXIndex * NumberOfBlocksY + BlockYIndex) * NumberOfBlocksZ + BlockZIndex
    UnsignedInt BlockXIndex = 0, BlockYIndex = 0, BlockZIndex = 0;      // color = (BlockXIndex & 1) + 2 * (BlockYIndex & 1) + 4 * (BlockZIndex & 1)
    UnsignedInt StartX = 0, StartY = 0, StartZ = 0;                     // first voxel of the block
    UnsignedInt EndX = 0, EndY = 0, EndZ = 0;                           // exclusive
    UnsignedInt SuperBlockIndex = 0;                                    // super block containing this block
public:
    ParticlesDetailedContainer<Particle> Particles;                     // particles whose centers lie in this block (nodes - addresses never change)
    CellEngineParticleUniqueIdGenerator ParticleUniqueIdGenerator;      // prefix = block index + 1 - unique ids of products independent of threads
public:
    std::array<std::vector<ParticleNodeHandleType>, 27> OutgoingParticles;     // outboxes of migration - index (dx + 1) * 9 + (dy + 1) * 3 + (dz + 1) of the neighbor
    std::vector<ParticleNodeHandleType> FarOutgoingParticles;                 // particles which went further than to a neighbor block (rare)
public:
    std::array<std::vector<DeferredReactionInVoxelSpaceBlockSector>, 2> DeferredReactions;  // [0] - to super blocks phases, [1] - to serial phase
    std::array<std::vector<UniqueIdUInt64Type>, 2> DeferredDiffusion;                       // [0] - to super blocks phases, [1] - to serial phase
};

// counters and buffers of one worker thread (alignas(64) - no false sharing between threads)
struct alignas(64) VoxelSpaceBlocksWorkerData
{
    UnsignedInt ProcessedBlocks = 0;
    UnsignedInt DiffusionMovesTried = 0;
    UnsignedInt DiffusionMovesDone = 0;
    UnsignedInt ReactionSectorsTried = 0;
    UnsignedInt ReactionsExecuted = 0;
    UnsignedInt ReactionsDeferredToSuperBlocks = 0;
    UnsignedInt ReactionsDeferredToSerialPhase = 0;
    UnsignedInt DiffusionDeferredToSuperBlocks = 0;
    UnsignedInt DiffusionDeferredToSerialPhase = 0;
    UnsignedInt MigratedParticles = 0;
    UnsignedInt CentersCorrected = 0;                                   // particles whose Center differed from the center of their voxels (corrected)
    UnsignedInt ParticlesNotFoundByUniqueId = 0;                        // [VOXEL THREADS DNA 2026-12] NEW: unique ids asked for in this worker which its block did not hold
    UnsignedInt WritesOutsideExclusiveRegion = 0;                       // [VOXEL THREADS DNA 2026-12] NEW: writes refused because they would leave the exclusive region of the block
public:
    std::vector<Particle*> GroupOfLinkedParticles;                      // [VOXEL THREADS DNA 2026-12] NEW: buffer of one complex of linked particles - reused, so no allocation during the execution
    UnsignedInt ErrorsCounter = 0;
public:
    // [VOXEL THREADS 2026-12] NEW (with FIX of ERROR 5 OF 5): times measured in the worker thread (its own thread_local CellEngineExecutionTimeStatisticsObject),
    // handed over at the end of the thread and joined by the thread which started the execution
    CellEngineSimulationExecutionMeasureTimeStatisticsData MeasureTimeStatisticsOfThread;
public:
    std::vector<std::vector<UniqueIdUInt64Type>> ParticlesInSectorsOfBlock;     // buffers reused by the worker: candidates of every sector of the current block
    std::vector<std::uint8_t> RequiredLevelOfSectorsOfBlock;                    // level required by every sector of the current block
    std::vector<std::pair<UniqueIdUInt64Type, std::uint8_t>> ParticlesToDiffuse;    // (unique id, required level) of particles of the current block
    std::vector<UniqueIdUInt64Type> ParticlesInDeferredSector;                  // candidates of a deferred sector
};

// statistics of one execution - sums of counters of all workers (GetStatisticsOfLastExecutionInVoxelSpaceBlocks)
struct VoxelSpaceBlocksExecutionStatistics
{
    UnsignedInt NumberOfSteps = 0;
    UnsignedInt NumberOfWorkerThreads = 0;
    UnsignedInt NumberOfBlocks = 0;
    UnsignedInt SizeOfBlockX = 0, SizeOfBlockY = 0, SizeOfBlockZ = 0;
    UnsignedInt BlocksInSuperBlockInEachDimension = 0;
    UnsignedInt NumberOfParticlesBeforeExecution = 0;
    UnsignedInt NumberOfParticlesAfterExecution = 0;
    UnsignedInt DiffusionMovesTried = 0;
    UnsignedInt DiffusionMovesDone = 0;
    UnsignedInt ReactionSectorsTried = 0;
    UnsignedInt ReactionsExecuted = 0;
    UnsignedInt ReactionsDeferredToSuperBlocks = 0;
    UnsignedInt ReactionsDeferredToSerialPhase = 0;
    UnsignedInt DiffusionDeferredToSuperBlocks = 0;
    UnsignedInt DiffusionDeferredToSerialPhase = 0;
    UnsignedInt StepsWithSuperBlocksPhases = 0;
    UnsignedInt MigratedParticles = 0;
    UnsignedInt FarMigratedParticles = 0;
    UnsignedInt CentersCorrected = 0;
    UnsignedInt ParticlesNotFoundByUniqueId = 0;                        // [VOXEL THREADS DNA 2026-12] NEW: unique ids asked for in a block which does not hold them (no ghost particle is created any more)
    UnsignedInt WritesOutsideExclusiveRegion = 0;                       // [VOXEL THREADS DNA 2026-12] NEW: writes refused because they would leave the exclusive region of the block - such a reaction is cancelled
    UnsignedInt ErrorsCounter = 0;
    double TimeOfSendingParticlesInSeconds = 0;
    double TimeOfSimulationInSeconds = 0;
    double TimeOfSerialPhasesInSeconds = 0;
    double TimeOfGatheringParticlesInSeconds = 0;
};

class CellEngineSimulationParallelTasksExecutionManager;
class CellEngineVoxelSimulationSpace;

// completion function of std::barrier - executed by one thread when all threads arrived, before they are released (it must be noexcept)
struct VoxelSpaceBlocksBarrierCompletion
{
    CellEngineSimulationParallelTasksExecutionManager* Manager = nullptr;
    void operator()() const noexcept;
};

// whole state of the algorithm - created at the first execution and kept between executions (member VoxelSpaceBlocksState of the manager)
struct VoxelSpaceBlocksStateForThreads
{
    // geometry
    UnsignedInt SizeOfSpace = 0;
    UnsignedInt SizeOfSectorX = 0, SizeOfSectorY = 0, SizeOfSectorZ = 0;
    UnsignedInt SizeOfBlockX = 0, SizeOfBlockY = 0, SizeOfBlockZ = 0;
    UnsignedInt NumberOfBlocksX = 0, NumberOfBlocksY = 0, NumberOfBlocksZ = 0;
    UnsignedInt NumberOfSectorsInBlockX = 0, NumberOfSectorsInBlockY = 0, NumberOfSectorsInBlockZ = 0;
    UnsignedInt HaloOfBlockX = 0, HaloOfBlockY = 0, HaloOfBlockZ = 0;  // half of the block size - exclusive region = block + halo
    UnsignedInt BlocksInSuperBlockInEachDimension = 2;                 // k - super block = k x k x k blocks
    UnsignedInt NumberOfSuperBlocksX = 0, NumberOfSuperBlocksY = 0, NumberOfSuperBlocksZ = 0;
    UnsignedInt HaloOfSuperBlockX = 0, HaloOfSuperBlockY = 0, HaloOfSuperBlockZ = 0;
public:
    std::vector<VoxelSpaceBlockForThreads> Blocks;                      // all blocks
    std::array<std::vector<UnsignedInt>, 8> BlocksOfColor;              // indexes of blocks of every color (work of one phase)
    std::vector<std::vector<UnsignedInt>> BlocksOfSuperBlock;           // indexes of blocks of every super block (sorted)
    std::array<std::vector<UnsignedInt>, 8> SuperBlocksOfColor;         // indexes of super blocks of every color
public:
    std::vector<std::uint8_t> RequiredLevelOfReactionAtPosition;        // index = position in ChemicalReactionsManagerObject.ChemicalReactions
    std::vector<UniqueIdUInt64Type> LastCounterOfParticleUniqueIdOfPrefix;  // survives changes of geometry - ids are never issued twice
public:
    std::vector<ParticleNodeHandleType> ParticlesWithoutVoxels;         // kept aside during the execution (they have no position), returned by gather
    std::vector<ParticleNodeHandleType> ParticlesWithWrongUniqueIds;    // key 0 or key != ParticleUniqueId (e.g. created by operator[]), returned by gather
    bool ParticlesAreInBlocks = false;                                  // true between send and gather
public:
    // control of an execution - changed only before the execution or in the completion function of the barrier (when all threads wait)
    std::uint64_t Seed = 0;                                             // seed of all random numbers of the simulation
    std::uint64_t GlobalStepCounter = 0;                                // number of steps since the seed was set (continues between executions)
    UnsignedInt NumberOfStepsInExecution = 0;
    UnsignedInt CurrentStepInExecution = 0;
    UnsignedInt CurrentStage = 0;                                       // 0..7 blocks phases, 8..15 super blocks phases, 16 and 17 migration passes
    std::array<UnsignedInt, 8> OrderOfColorsInCurrentStep{ 0, 1, 2, 3, 4, 5, 6, 7 };
    bool SuperBlocksPhasesActiveInCurrentStep = false;
    UnsignedInt NumberOfWorkerThreads = 0;
    CellEngineVoxelSimulationSpace* WorkerSimulationSpaceForSerialPhase = nullptr;   // object of worker 0 - used in the serial phase
    std::uint64_t SeedGivenInOptions = 0;                               // to detect change of Seed in options
public:
    UnsignedInt FormerSizeOfSpace = 0, FormerSizeOfBlockX = 0, FormerSizeOfBlockY = 0, FormerSizeOfBlockZ = 0;    // to detect change of geometry
    UnsignedInt MaximalExtentOfParticlesX = 1, MaximalExtentOfParticlesY = 1, MaximalExtentOfParticlesZ = 1;    // largest particle - size of super blocks
public:
    // the only shared variables written by many threads at the same time (alignas(64) - each in its own cache line)
    alignas(64) std::atomic<UnsignedInt> NextWorkItemIndex{ 0 };       // dynamic scheduling: next block / super block to take in the current stage
    alignas(64) std::atomic<bool> WorkForSuperBlocksExists{ false };   // something was deferred to super blocks in this step
    alignas(64) std::atomic<bool> WorkForSerialPhaseExists{ false };   // something was deferred to the serial phase in this step
public:
    std::vector<VoxelSpaceBlocksWorkerData> WorkersData;               // one per worker thread
    VoxelSpaceBlocksExecutionStatistics ExecutionStatistics;
};

#endif
