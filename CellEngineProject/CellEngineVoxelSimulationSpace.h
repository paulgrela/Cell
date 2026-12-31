
#ifndef CELL_ENGINE_VOXEL_SIMULATION_SPACE_H
#define CELL_ENGINE_VOXEL_SIMULATION_SPACE_H

#include "CellEngineTypes.h"
#include "CellEngineSimulationSpace.h"
#include "CellEngineVoxelSimulationSpaceStatistics.h"
#include "CellEngineTestParticlesInVoxelSpaceGenerator.h"
#include "CellEngineChemicalReactionsInVoxelSimulationSpace.h"

class CellEngineVoxelSimulationSpace : public CellEngineSimulationSpace, public CellEngineTestParticlesInVoxelSpaceGenerator, public CellEngineChemicalReactionsInVoxelSimulationSpace, public CellEngineVoxelSimulationSpaceStatistics
{
protected:
    UnsignedInt XMinGlobal{}, XMaxGlobal{}, YMinGlobal{}, YMaxGlobal{}, ZMinGlobal{}, ZMaxGlobal{};
public:
    SimulationSpaceVoxel GetSpaceVoxelForOuterClass(UnsignedInt X, UnsignedInt Y, UnsignedInt Z) const;
    Particle& GetParticleFromIndexForOuterClass(UniqueIdUInt64Type ParticleUniqueId);
private:
    ParticlesContainer<Particle>& Particles;
private:
    // [VOXEL THREADS 2026-12] NEW: true only in the object which allocated the voxel space (main object) - objects of threads only borrow SpacePointer and must not free it
    bool OwnsMemoryOfVoxelSpace = false;
private:
    // [VOXEL THREADS 2026-12] NEW: state of the object of a worker thread while it processes one block of the voxel space (set by SetProcessingOfVoxelSpaceBlock)
    bool ProcessingOfVoxelSpaceBlockIsActive = false;                                  // true = GetBoundsForThreadSector() returns the region below
    SimulationSpaceSectorBounds AllowedRegionOfCurrentlyProcessedVoxelSpaceBlock{ .StartXPos = 0, .StartYPos = 0, .StartZPos = 0, .SizeX = 0, .SizeY = 0, .SizeZ = 0, .EndXPos = 0, .EndYPos = 0, .EndZPos = 0 };   // exclusive region = block + halo
    MainSetType<UnsignedInt> FoundParticlesUniqueIdsInVoxelSpaceBlockSector;          // buffer reused for every sector (no allocation per sector)
public:
    // [VOXEL THREADS 2026-12] NEW: center of the bounding box of voxels of a particle (voxel coordinates) - particles are assigned to blocks by it
    [[nodiscard]] static vector3_Real32 GetCenterOfBoundingBoxOfVoxels(const ListOfVoxelsType& ListOfVoxels);
public:
    // [VOXEL THREADS 2026-12] NEW: functions used by CellEngineSimulationParallelTasksExecutionManager for the parallel execution in voxel space blocks (colored blocks):
    // switch on / off processing of one block with its exclusive region
    void SetProcessingOfVoxelSpaceBlock(bool ProcessingOfVoxelSpaceBlockIsActiveParam, const SimulationSpaceSectorBounds& AllowedRegionParam);
    // diffusion move of one particle, only inside the exclusive region and only into free voxels
    bool MoveParticleByVectorInsideAllowedRegionOfVoxelSpaceBlock(Particle& ParticleObject, SignedInt VectorX, SignedInt VectorY, SignedInt VectorZ);
    bool MoveLinkedGroupOfParticlesByVectorInsideAllowedRegionOfVoxelSpaceBlock(const std::vector<Particle*>& GroupOfLinkedParticles, SignedInt VectorX, SignedInt VectorY, SignedInt VectorZ);   // [VOXEL THREADS DNA 2026-12] NEW: a complex of linked particles moves as one body
    // one random reaction in one sector (may return the chosen reaction as deferred to a level with a larger exclusive region)
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of GenerateOneRandomReactionForVoxelSpaceBlockSector
    [[nodiscard]] UnsignedInt ChooseOneRandomReactionFromPossibleReactions(const std::set<UnsignedInt>& PossibleReactionsIdNums);                   // one reaction drawn from the possible ones
    [[nodiscard]] bool IsChosenReactionDeferredToHigherLevelInVoxelSpaceBlock(UnsignedInt ChosenReactionIdNum, const std::vector<std::uint8_t>* RequiredLevelOfReactions, std::uint8_t CurrentLevel, std::uint8_t& RequiredLevelOfChosenReaction);   // needs a larger exclusive region
    ResultOfReactionInVoxelSpaceBlockSector GenerateOneRandomReactionForVoxelSpaceBlockSector(const std::vector<UniqueIdUInt64Type>& ParticlesInSector, const SimulationSpaceSectorBounds& SectorBounds, const std::vector<std::uint8_t>* RequiredLevelOfReactions, std::uint8_t CurrentLevel, UnsignedInt& ChosenReactionIdNum, std::uint8_t& RequiredLevelOfChosenReaction);
    // execution of a reaction chosen before (deferred) with the current particles of the sector
    bool ExecuteChosenReactionForVoxelSpaceBlockSector(const std::vector<UniqueIdUInt64Type>& ParticlesInSector, const SimulationSpaceSectorBounds& SectorBounds, UnsignedInt ReactionIdNum);
private:
    // [VOXEL THREADS 2026-12] NEW: fills "particles found in proximity" from the list of particles of a sector (instead of scanning voxels of the sector)
    void SetParticlesFoundInProximityForVoxelSpaceBlockSector(const std::vector<UniqueIdUInt64Type>& ParticlesInSector, const SimulationSpaceSectorBounds& SectorBounds);
public:
    [[nodiscard]] static RealType ConvertToGraphicsCoordinate(UnsignedInt CoordinateParam);
    [[nodiscard]] static UnsignedInt ConvertToSpaceCoordinate(double CoordinateParam);
public:
    [[nodiscard]] std::stringstream PrintSpaceMinMaxValues() const;
public:
    void SetAtomInVoxelSimulationSpace(UniqueIdUInt64Type ParticleUniqueId, const CellEngineAtom& AppliedAtom);
    Particle& GetParticleFromUniqueIdForGenerator(UniqueIdUInt64Type ParticleUniqueId) override;
public:
    void ClearVoxelSpaceAndParticles() override;
public:
    void ClearWholeVoxelSpace() const;
    void ClearSelectedSpace(UnsignedInt StartXPosParam, UnsignedInt StartYPosParam, UnsignedInt StartZPosParam, UnsignedInt StepXParam, UnsignedInt StepYParam, UnsignedInt StepZParam, UnsignedInt SizeXParam, UnsignedInt SizeYParam, UnsignedInt SizeZParam) const;
protected:
    void FillParticleElementsInSpace(UniqueIdUInt64Type ParticleUniqueId, const ParticleKind& ParticleKindObjectForProduct, RealType VectorX, RealType VectorY, RealType VectorZ) override;
    void FillParticleElementInSpace(UniqueIdUInt64Type ParticleUniqueId, vector3_Real32 NewPointElement) override;

    bool MoveParticleByVectorIfSpaceIsEmptyAndIsInBounds(Particle &ParticleObject, ParticlesContainer<Particle>& ParticlesInSector, vector<ParticleToBeMovedFromOneSectorToAnotherSector>& ListOfParticlesToChangeSectors, RealType VectorX, RealType VectorY, RealType VectorZ, RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam) override;
    bool CheckIfSpaceIsEmptyAndIsInBoundsForParticleElementsReactions(const ParticleKind& ParticleKindObjectForProduct, ParticlesContainer<Particle>& ParticlesInSector, RealType VectorX, RealType VectorY, RealType VectorZ, const SimulationSpaceSectorBounds& SimulationSpaceSectorBoundsObjectParam) override;
    bool CheckIfSpaceIsEmptyAndIsInBoundsForParticleElementsDiffusion(const ParticleKind& ParticleKindObjectForProduct, ParticlesContainer<Particle>& ParticlesInSector, RealType VectorX, RealType VectorY, RealType VectorZ, const SimulationSpaceSectorBounds& SimulationSpaceSectorBoundsObjectParam) override;
protected:
    bool CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMPIMultiProcessDiffusion(const ParticleSenderStructForParallelMultiTaskingExecution& MPIParticleSenderToInsert, UniqueIdUInt64Type& UniqueIdOfNewCreatedParticle) override
    {
        return true;
    }
    bool CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMultiThreadedDiffusion(const ParticleSenderStructForParallelMultiTaskingExecution& MPIParticleSenderToInsert, const Particle& Particle) override
    {
        return true;
    }
protected:
    SimulationSpaceSectorBounds GetBoundsForThreadSector() override;
public:
    void GenerateNStepsOfDiffusionForWholeCellSpace(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, bool InBounds, RealType XStartParam, RealType YStartParam, RealType ZStartParam, RealType XStepParam, RealType YStepParam, RealType ZStepParam, RealType XSizeParam, RealType YSizeParam, RealType ZSizeParam, RealType NumberOfSimulationSteps) override;
    void GenerateNStepsOfOneRandomReactionForWholeCellSpace(RealType XStartParam, RealType YStartParam, RealType ZStartParam, RealType XStepParam, RealType YStepParam, RealType ZStepParam, RealType XSizeParam, RealType YSizeParam, RealType ZSizeParam, RealType NumberOfSimulationSteps) override;
public:
    void GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInThreads(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, bool InBounds, UnsignedInt StartSectorXPosParam, UnsignedInt StartSectorYPosParam, UnsignedInt StartSectorZPosParam, RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam) override;
    void GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInMPIProcesses(bool InBounds, UnsignedInt StartSectorXPosParam, UnsignedInt StartSectorYPosParam, UnsignedInt StartSectorZPosParam, RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam) override
    {
    }
    void GenerateOneStepOfDiffusionForSelectedSpaceForExecutionNonParallel(bool InBounds, UnsignedInt StartSectorXPosParam, UnsignedInt StartSectorYPosParam, UnsignedInt StartSectorZPosParam, RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam) override
    {
    }
    void GenerateOneRandomReactionForSelectedSpace(RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam, bool FindParticlesInProximityBool) override;
public:
    void GenerateOneStepOfElectricDiffusionForSelectedSpace(TypesOfLookingForParticlesInProximity TypeOfLookingForParticles, UnsignedInt AdditionalSpaceBoundFactor, double MultiplyElectricChargeFactor, UniqueIdUInt64Type StartParticleUniqueIdParam, UniqueIdUInt64Type EndParticleUniqueIdParam, UnsignedInt StartXPosParam, UnsignedInt StartYPosParam, UnsignedInt StartZPosParam, UnsignedInt SizeXParam, UnsignedInt SizeYParam, UnsignedInt SizeZParam);
    void GenerateOneStepOfElectricDiffusionForSelectedRangeOfParticles(TypesOfLookingForParticlesInProximity TypeOfLookingForParticles, UnsignedInt AdditionalSpaceBoundFactor, double MultiplyElectricChargeFactor, UniqueIdUInt64Type StartParticleUniqueIdParam, UniqueIdUInt64Type EndParticleUniqueIdParam, UnsignedInt StartXPosParam, UnsignedInt StartYPosParam, UnsignedInt StartZPosParam, UnsignedInt SizeXParam, UnsignedInt SizeYParam, UnsignedInt SizeZParam);
public:
    void GenerateNStepsOfDiffusionForBigPartOfCellSpace(bool InBounds, UnsignedInt SizeNMultiplyFactor, UnsignedInt XStartParam, UnsignedInt YStartParam, UnsignedInt ZStartParam, UnsignedInt XStepParam, UnsignedInt YStepParam, UnsignedInt ZStepParam, UnsignedInt XSizeParam, UnsignedInt YSizeParam, UnsignedInt ZSizeParam, UnsignedInt NumberOfSimulationSteps);
    void GenerateNStepsOfOneRandomReactionForBigPartOfCellSpace(UnsignedInt SizeNMultiplyFactor, UnsignedInt XStartParam, UnsignedInt YStartParam, UnsignedInt ZStartParam, UnsignedInt XStepParam, UnsignedInt YStepParam, UnsignedInt ZStepParam, UnsignedInt XSizeParam, UnsignedInt YSizeParam, UnsignedInt ZSizeParam, UnsignedInt NumberOfSimulationSteps);
    void GenerateOneChosenReactionForSelectedSpace(RealType ReactionId, RealType StartXPosParam, RealType StartYPosParam, RealType StartZPosParam, RealType SizeXParam, RealType SizeYParam, RealType SizeZParam);
    void GenerateNStepsOfOneChosenReactionForWholeCellSpace(UnsignedInt ReactionId, UnsignedInt XStartParam, UnsignedInt YStartParam, UnsignedInt ZStartParam, UnsignedInt XStepParam, UnsignedInt YStepParam, UnsignedInt ZStepParam, UnsignedInt XSizeParam, UnsignedInt YSizeParam, UnsignedInt ZSizeParam, UnsignedInt NumberOfSimulationSteps);
    void GenerateOneStepOfDiffusionForSelectedRangeOfParticles(UniqueIdUInt64Type StartParticleUniqueIdParam, UniqueIdUInt64Type EndParticleUniqueIdParam, UnsignedInt StartXPosParam, UnsignedInt StartYPosParam, UnsignedInt StartZPosParam, UnsignedInt SizeXParam, UnsignedInt SizeYParam, UnsignedInt SizeZParam);
public:
    template <class T>
    static void CheckParticlesIndexes(ParticlesDetailedContainer<T>& FormerParticlesIndexes, const string& FormerState);
    void CheckCancelledParticlesIndexes();
    void CheckFormerExistedParticlesIndexes();
public:
    // [PROTEIN CREATED AT START OF TRANSLATION 2026-12] NEW: the answer of the VOXEL SPACE to the virtual method of
    // CellEngineChemicalReactionsInBasicSimulationSpace - this is the only space which really creates the particle, by writing one voxel.
    UniqueIdUInt64Type AddNewSingleParticleOfChosenKindAtChosenCenterInSimulationSpace(UniqueIdUInt32Type ParticleKindIdOfNewParticle, const vector3_Real32& CenterOfNewParticle) override;
    // [WHAT TOUCHES A BIG PARTICLE 2026-12] NEW: adds to the particles of this sector those which really touch the big particles of this sector,
    // found by reading the voxels in a shell around each big particle. Gives back how many were added.
    UnsignedInt AddParticlesWhichTouchBigParticlesOfSectorToProximity(const std::vector<UniqueIdUInt64Type>& ParticlesInSector);
    // [THE SERIAL PHASE READS EVERY BLOCK 2026-12] NEW: the answer of the voxel space - during the serial phase the particle is looked for in
    // EVERY block of the space and not only in the container of the thread which is working.
    Particle* FindParticleForReactionWithLinks(UniqueIdUInt64Type ParticleUniqueId) override;
    // how often a linked particle had to be fetched out of another block, so that the use of this can be seen in the statistics
    static inline std::atomic<UnsignedInt> NumberOfLinkedParticlesFoundInAnotherBlock{};
    static inline std::atomic<UnsignedInt> NumberOfTimesTheSearchOfEveryBlockWasEntered{};
    static inline std::atomic<UnsignedInt> NumberOfTimesTheSearchOfEveryBlockReallyLookedInTheBlocks{};
    // only for a test: how many blocks there are and how many particles each holds just now
    [[nodiscard]] std::string GetWhereTheParticlesAreForTest();
    // [WHAT TOUCHES A BIG PARTICLE 2026-12] NEW: how many big particles were examined and how many touching particles were added altogether, so
    // that a test can see whether this is doing anything at all
    // these are shared by every worker thread, because each thread works on its own object of the space and a counter of its own would be read
    // as zero from outside
    static inline std::atomic<UnsignedInt> NumberOfBigParticlesExaminedForTouching{};
    static inline std::atomic<UnsignedInt> NumberOfParticlesAddedBecauseTheyTouchABigParticle{};
    // [WHAT TOUCHES A BIG PARTICLE 2026-12] NEW: the radius of a particle in voxels, worked out from how many voxels it fills
    [[nodiscard]] static UnsignedInt GetRadiusInVoxelsOfParticleFromNumberOfItsVoxels(std::size_t NumberOfVoxelsOfParticle);
public:
    explicit CellEngineVoxelSimulationSpace(ParticlesContainer<Particle>& ParticlesParam, bool GetMemoryForVoxelSpace, ThreadIdType ParallelTaskIndexParam, const ParallelTaskPosType& CurrentParallelTaskPosParam);
    ~CellEngineVoxelSimulationSpace() override;
};

#endif
