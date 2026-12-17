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

// PARALLEL SIMULATION OF THE VOXEL SPACE WITH STANDARD C++ THREADS - "COLORED BLOCKS" (sublattice / checkerboard decomposition).
// The whole algorithm is described in CellEngineSimulationParallelTasksExecutionManager.cpp above GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads.
// In short: one shared voxel cube, the space is divided into blocks, the blocks get 8 colors (parity of block indexes in x, y, z), in one phase all threads
// process only blocks of one color, so two blocks processed at the same time are always separated by a whole block and the exclusive regions
// (block + halo of half a block) of all threads are disjoint - no mutex is needed for voxels nor for particles. Particles are kept in maps of blocks.

struct VoxelSpaceBlocksParallelExecutionOptions
{
    UnsignedInt NumberOfWorkerThreads = 0;                              // 0 = all thread objects (NumberOfXParallelTasksInSimulation * Y * Z); more is not possible
    UnsignedInt MinimalSizeOfBlock = 0;                                 // 0 = size of reaction sector (32); a block is always a multiple of the reaction sector
    bool NucleicAcidsAndLinkedParticlesReactionsInSerialPhase = true;   // true = DNA / RNA, linked particles and reactions with special functions react in the serial phase
    bool PinWorkerThreadsToCPUs = true;
    bool JoinReactionsStatisticsAfterRun = true;
    bool GatherParticlesToMainContainerAfterRun = true;                 // false = particles stay in blocks for the next run (faster), but main container is empty
    bool CheckConsistencyOfVoxelSpaceAfterRun = false;                  // debug: O(size of space) check that voxels and particles agree
    bool PrintStatistics = true;
    std::uint64_t Seed = 0;                                             // 0 = random seed; any other value gives runs identical for any number of threads
};

enum class ResultOfReactionInVoxelSpaceBlockSector : std::uint8_t
{
    NoReactionPossible = 0,
    ReactionExecuted = 1,
    ReactionNotExecuted = 2,
    ReactionDeferredToHigherLevel = 3
};

constexpr std::uint8_t VoxelSpaceBlocksLevelOfBlocks = 1;
constexpr std::uint8_t VoxelSpaceBlocksLevelOfSuperBlocks = 2;
constexpr std::uint8_t VoxelSpaceBlocksLevelOfSerialPhase = 3;

constexpr UnsignedInt NoChosenReactionInVoxelSpaceBlockSector = std::numeric_limits<UnsignedInt>::max();

constexpr unsigned NumberOfBitsOfCounterInParticleUniqueIdCreatedInVoxelSpaceBlock = 44;

struct DeferredReactionInVoxelSpaceBlockSector
{
    UnsignedInt SectorIndexInBlock = 0;
    UnsignedInt ReactionIdNum = NoChosenReactionInVoxelSpaceBlockSector;
};

using ParticleNodeHandleType = ParticlesDetailedContainer<Particle>::node_type;

struct alignas(64) VoxelSpaceBlockForThreads
{
    UnsignedInt BlockIndex = 0;
    UnsignedInt BlockXIndex = 0, BlockYIndex = 0, BlockZIndex = 0;
    UnsignedInt StartX = 0, StartY = 0, StartZ = 0;
    UnsignedInt EndX = 0, EndY = 0, EndZ = 0;                           // exclusive
    UnsignedInt SuperBlockIndex = 0;
public:
    ParticlesDetailedContainer<Particle> Particles;                     // particles whose centers lie in this block (nodes - addresses never change)
    CellEngineParticleUniqueIdGenerator ParticleUniqueIdGenerator;      // prefix = block index + 1 - unique ids of products independent of threads
public:
    std::array<std::vector<ParticleNodeHandleType>, 27> OutgoingParticles;
    std::vector<ParticleNodeHandleType> FarOutgoingParticles;
public:
    std::array<std::vector<DeferredReactionInVoxelSpaceBlockSector>, 2> DeferredReactions;  // [0] - to super blocks phases, [1] - to serial phase
    std::array<std::vector<UniqueIdUInt64Type>, 2> DeferredDiffusion;                       // [0] - to super blocks phases, [1] - to serial phase
};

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
    UnsignedInt CentersCorrected = 0;
    UnsignedInt ErrorsCounter = 0;
public:
    std::vector<std::vector<UniqueIdUInt64Type>> ParticlesInSectorsOfBlock;     // buffers reused by the worker
    std::vector<std::uint8_t> RequiredLevelOfSectorsOfBlock;
    std::vector<std::pair<UniqueIdUInt64Type, std::uint8_t>> ParticlesToDiffuse;
    std::vector<UniqueIdUInt64Type> ParticlesInDeferredSector;
};

struct VoxelSpaceBlocksRunStatistics
{
    UnsignedInt NumberOfSteps = 0;
    UnsignedInt NumberOfWorkerThreads = 0;
    UnsignedInt NumberOfBlocks = 0;
    UnsignedInt SizeOfBlockX = 0, SizeOfBlockY = 0, SizeOfBlockZ = 0;
    UnsignedInt BlocksInSuperBlockInEachDimension = 0;
    UnsignedInt NumberOfParticlesBeforeRun = 0;
    UnsignedInt NumberOfParticlesAfterRun = 0;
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

struct VoxelSpaceBlocksStateForThreads
{
    UnsignedInt SizeOfSpace = 0;
    UnsignedInt SizeOfSectorX = 0, SizeOfSectorY = 0, SizeOfSectorZ = 0;
    UnsignedInt SizeOfBlockX = 0, SizeOfBlockY = 0, SizeOfBlockZ = 0;
    UnsignedInt NumberOfBlocksX = 0, NumberOfBlocksY = 0, NumberOfBlocksZ = 0;
    UnsignedInt NumberOfSectorsInBlockX = 0, NumberOfSectorsInBlockY = 0, NumberOfSectorsInBlockZ = 0;
    UnsignedInt HaloOfBlockX = 0, HaloOfBlockY = 0, HaloOfBlockZ = 0;
    UnsignedInt BlocksInSuperBlockInEachDimension = 2;
    UnsignedInt NumberOfSuperBlocksX = 0, NumberOfSuperBlocksY = 0, NumberOfSuperBlocksZ = 0;
    UnsignedInt HaloOfSuperBlockX = 0, HaloOfSuperBlockY = 0, HaloOfSuperBlockZ = 0;
public:
    std::vector<VoxelSpaceBlockForThreads> Blocks;
    std::array<std::vector<UnsignedInt>, 8> BlocksOfColor;
    std::vector<std::vector<UnsignedInt>> BlocksOfSuperBlock;
    std::array<std::vector<UnsignedInt>, 8> SuperBlocksOfColor;
public:
    std::vector<std::uint8_t> RequiredLevelOfReactionAtPosition;        // index = position in ChemicalReactionsManagerObject.ChemicalReactions
    std::vector<UniqueIdUInt64Type> LastCounterOfParticleUniqueIdOfPrefix;  // survives changes of geometry - ids are never issued twice
public:
    std::vector<ParticleNodeHandleType> ParticlesWithoutVoxels;
    std::vector<ParticleNodeHandleType> ParticlesWithWrongUniqueIds;
    bool ParticlesAreInBlocks = false;
public:
    std::uint64_t Seed = 0;
    std::uint64_t GlobalStepCounter = 0;
    UnsignedInt NumberOfStepsInRun = 0;
    UnsignedInt CurrentStepInRun = 0;
    UnsignedInt CurrentStage = 0;
    std::array<UnsignedInt, 8> OrderOfColorsInCurrentStep{ 0, 1, 2, 3, 4, 5, 6, 7 };
    bool SuperBlocksPhasesActiveInCurrentStep = false;
    UnsignedInt NumberOfWorkerThreads = 0;
    CellEngineVoxelSimulationSpace* WorkerSimulationSpaceForSerialPhase = nullptr;
    std::uint64_t SeedGivenInOptions = 0;
public:
    UnsignedInt FormerSizeOfSpace = 0, FormerSizeOfBlockX = 0, FormerSizeOfBlockY = 0, FormerSizeOfBlockZ = 0;
    UnsignedInt MaximalExtentOfParticlesX = 1, MaximalExtentOfParticlesY = 1, MaximalExtentOfParticlesZ = 1;
public:
    alignas(64) std::atomic<UnsignedInt> NextWorkItemIndex{ 0 };
    alignas(64) std::atomic<bool> WorkForSuperBlocksExists{ false };
    alignas(64) std::atomic<bool> WorkForSerialPhaseExists{ false };
public:
    std::vector<VoxelSpaceBlocksWorkerData> WorkersData;
    VoxelSpaceBlocksRunStatistics RunStatistics;
};

#endif
