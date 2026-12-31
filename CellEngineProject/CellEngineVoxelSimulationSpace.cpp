
#include <numbers>
#include "CellEngineVoxelSimulationSpace.h"
#include "CellEngineChemicalReactionsManager.h"
#include "CellEngineDataBuilderForVoxelSimulationSpace.h"
#include "CellEngineSimulationExecutionMeasureTimeStatisticsData.h"

using namespace std;

SimulationSpaceVoxel CellEngineVoxelSimulationSpace::GetSpaceVoxelForOuterClass(const UnsignedInt X, const UnsignedInt Y, const UnsignedInt Z) const
{
    return GetSpaceVoxel(X, Y, Z);
}

Particle& CellEngineVoxelSimulationSpace::GetParticleFromIndexForOuterClass(const UniqueIdUInt64Type ParticleUniqueId)
{
    return GetParticleFromUniqueId(ParticleUniqueId);
}

[[nodiscard]] RealType CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(const UnsignedInt CoordinateParam)
{
    return static_cast<RealType>(static_cast<SignedInt>(CoordinateParam) - (static_cast<SignedInt>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension / 2))) * CellEngineConfigDataObject.DivisionFactorForSimulationSpace;
};

[[nodiscard]] UnsignedInt CellEngineVoxelSimulationSpace::ConvertToSpaceCoordinate(const double CoordinateParam)
{
    return static_cast<UnsignedInt>(round(CoordinateParam) / CellEngineConfigDataObject.DivisionFactorForSimulationSpace) + (CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension / 2);
};

CellEngineVoxelSimulationSpace::CellEngineVoxelSimulationSpace(ParticlesContainer<Particle>& ParticlesParam, const bool GetMemoryForVoxelSpace, const ThreadIdType ParallelTaskIndexParam, const ParallelTaskPosType& CurrentParallelTaskPosParam) : Particles(ParticlesParam), CellEngineBasicParticlesOperations(ParticlesParam), CellEngineChemicalReactionsInSimulationSpace(ParticlesParam), CellEngineChemicalReactionsInVoxelSimulationSpace(ParticlesParam), CellEngineSimulationSpace(ParticlesParam), CellEngineTestParticlesInVoxelSpaceGenerator(ParticlesParam), CellEngineVoxelSimulationSpaceStatistics()
{
    try
    {
        CurrentParallelTaskIndex = ParallelTaskIndexParam;
        CurrentParallelTaskPos = CurrentParallelTaskPosParam;

        LoggersManagerObject.Log(STREAM("CurrentThreadIndexes = " << CurrentParallelTaskIndex << " (" << CurrentParallelTaskPos.PosX << "," << CurrentParallelTaskPos.PosY << "," << CurrentParallelTaskPos.PosZ << ")" << std::endl));

        if (GetMemoryForVoxelSpace == true)
        {
            Genomes.resize(2);
            GenomesLines.resize(2);

            SpacePointer = malloc(sizeof(Space_2048_2048_2048));
            OwnsMemoryOfVoxelSpace = true;    // [VOXEL THREADS 2026-12] NEW: only this (main) object frees the voxel space in the destructor

            XMinGlobal = YMinGlobal = ZMinGlobal = 10000;
            XMaxGlobal = YMaxGlobal = ZMaxGlobal = 0;

            SetValueToVoxelsForCuboidSelectedSpace(nullptr, GetZeroSimulationSpaceVoxel(), 0, 0, 0, 1, 1, 1, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
        }
        else
        {
            SpacePointer = CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SpacePointer;
        }
    }
    CATCH("execution of constructor of voxel simulation space")
}

CellEngineVoxelSimulationSpace::~CellEngineVoxelSimulationSpace()
{
    try
    {
        // [VOXEL THREADS 2026-12] FIX: objects of threads only borrow the voxel space of the main object (SpacePointer copied in the constructor),
        // so only the owner may free it. Before: free(SpacePointer); in every object - double free when thread objects were destroyed.
        if (OwnsMemoryOfVoxelSpace == true)
            free(SpacePointer);
        SpacePointer = nullptr;
    }
    CATCH("execution of destructor of voxel simulation space")
}

[[nodiscard]] stringstream CellEngineVoxelSimulationSpace::PrintSpaceMinMaxValues() const
{
    stringstream ss;
    ss << "CELL SPACE LIMITS PARAMETERS [ Xmin = " << to_string(XMinGlobal) << " ][ Xmax = " << to_string(XMaxGlobal) << " ][ Ymin = " << to_string(YMinGlobal) << " ][ Ymax = " << to_string(YMaxGlobal) << " ][ Zmin = " << to_string(ZMinGlobal) << " ][ Zmax = " << to_string(XMaxGlobal) << " ] " << endl;
    return ss;
}

void CellEngineVoxelSimulationSpace::FillParticleElementsInSpace(const UniqueIdUInt64Type ParticleUniqueId, const ParticleKind& ParticleKindObjectForProduct, const RealType VectorX, const RealType VectorY, const RealType VectorZ)
{
    try
    {
        GetParticleFromUniqueId(ParticleUniqueId).ListOfVoxels.clear();

        for (const auto& NewPointElement : ParticleKindObjectForProduct.ListOfVoxels)
            FillParticleElementInSpace(ParticleUniqueId, { NewPointElement.X + VectorX, NewPointElement.Y + VectorY, NewPointElement.Z + VectorZ });

        // [VOXEL THREADS 2026-12] FIX: center of a new particle. Before: GetMinMaxCoordinatesForParticle<UnsignedInt, vector3_16>(GetParticleFromUniqueId(ParticleUniqueId), ...);
        Particle& FilledParticleObject = GetParticleFromUniqueId(ParticleUniqueId);

        GetMinMaxCoordinatesForParticle<UnsignedInt, vector3_16>(FilledParticleObject, &Particle::ListOfVoxels, &ParticleKind::ListOfVoxels, false);

        // GetMinMaxCoordinatesForParticle restores the former center, which for a new product is (0,0,0) - the center of a particle in the voxel
        // space must be the center of the bounding box of its voxels (parallel execution assigns particles to blocks by it and
        // NewParticlePlacedInPositionDeterminedFromPositionOfFormerReactantParticle places products relative to centers of reactants)
        FilledParticleObject.Center = GetCenterOfBoundingBoxOfVoxels(FilledParticleObject.ListOfVoxels);
    }
    CATCH("filling particle elements in space")
}

// [VOXEL THREADS 2026-12] NEW: center of the bounding box of voxels of a particle (in voxel coordinates) - the same value as GetMinMaxCoordinatesForParticle computes.
// Particles are assigned to blocks of the voxel space by this center.
vector3_Real32 CellEngineVoxelSimulationSpace::GetCenterOfBoundingBoxOfVoxels(const ListOfVoxelsType& ListOfVoxels)
{
    if (ListOfVoxels.empty() == true)
        return vector3_Real32{ .X = 0, .Y = 0, .Z = 0 };

    UnsignedInt MinX = ListOfVoxels.front().X, MaxX = MinX, MinY = ListOfVoxels.front().Y, MaxY = MinY, MinZ = ListOfVoxels.front().Z, MaxZ = MinZ;
    for (const auto& [X, Y, Z] : ListOfVoxels)
    {
        MinX = min<UnsignedInt>(MinX, X); MaxX = max<UnsignedInt>(MaxX, X);
        MinY = min<UnsignedInt>(MinY, Y); MaxY = max<UnsignedInt>(MaxY, Y);
        MinZ = min<UnsignedInt>(MinZ, Z); MaxZ = max<UnsignedInt>(MaxZ, Z);
    }

    // the same rounding as in GetMinMaxCoordinatesForParticle
    return vector3_Real32{ .X = static_cast<RealType>(MinX + (MaxX - MinX) / 2), .Y = static_cast<RealType>(MinY + (MaxY - MinY) / 2), .Z = static_cast<RealType>(MinZ + (MaxZ - MinZ) / 2) };
}

// [VOXEL THREADS 2026-12] NEW: switches this object (object of a worker thread) into processing of one block of the voxel space and sets the exclusive region of the thread
// (block + halo). While it is active GetBoundsForThreadSector() returns this region, so placing of products of reactions never goes outside of it.
void CellEngineVoxelSimulationSpace::SetProcessingOfVoxelSpaceBlock(const bool ProcessingOfVoxelSpaceBlockIsActiveParam, const SimulationSpaceSectorBounds& AllowedRegionParam)
{
    ProcessingOfVoxelSpaceBlockIsActive = ProcessingOfVoxelSpaceBlockIsActiveParam;
    AllowedRegionOfCurrentlyProcessedVoxelSpaceBlock = AllowedRegionParam;
}

// [VOXEL THREADS 2026-12] NEW: diffusion move of one particle by a vector, only if all new voxels are free and lie inside the exclusive region of the current block.
// It uses the existing MoveParticleByVectorIfVoxelSpaceIsEmptyAndIsInBounds (which now checks bounds before reading voxels).
bool CellEngineVoxelSimulationSpace::MoveParticleByVectorInsideAllowedRegionOfVoxelSpaceBlock(Particle& ParticleObject, const SignedInt VectorX, const SignedInt VectorY, const SignedInt VectorZ)
{
    const SimulationSpaceSectorBounds& Region = AllowedRegionOfCurrentlyProcessedVoxelSpaceBlock;

    return MoveParticleByVectorIfVoxelSpaceIsEmptyAndIsInBounds(ParticleObject, VectorX, VectorY, VectorZ, static_cast<UnsignedInt>(Region.StartXPos), static_cast<UnsignedInt>(Region.StartYPos), static_cast<UnsignedInt>(Region.StartZPos), static_cast<UnsignedInt>(Region.SizeX), static_cast<UnsignedInt>(Region.SizeY), static_cast<UnsignedInt>(Region.SizeZ));
}

// [VOXEL THREADS DNA 2026-12] NEW: does this point lie inside the exclusive region (block + halo) which the thread processing this block may touch?
static inline bool IsPointInsideAllowedRegionOfVoxelSpaceBlock(const UnsignedInt PosX, const UnsignedInt PosY, const UnsignedInt PosZ, const SimulationSpaceSectorBounds& Region)
{
    return static_cast<RealType>(PosX) >= Region.StartXPos && static_cast<RealType>(PosX) < Region.StartXPos + Region.SizeX && static_cast<RealType>(PosY) >= Region.StartYPos && static_cast<RealType>(PosY) < Region.StartYPos + Region.SizeY && static_cast<RealType>(PosZ) >= Region.StartZPos && static_cast<RealType>(PosZ) < Region.StartZPos + Region.SizeZ;
}

// [VOXEL THREADS DNA 2026-12] NEW: is this voxel held by one of the particles of the group which is moved now? (then it is free for the group)
static inline bool IsVoxelHeldByLinkedGroupOfParticles(const SimulationSpaceVoxel VoxelValue, const std::vector<Particle*>& GroupOfLinkedParticles)
{
    return std::ranges::any_of(GroupOfLinkedParticles, [VoxelValue](const Particle* ParticleOfGroup){ return ParticleOfGroup->ParticleUniqueId == VoxelValue; });
}

// [VOXEL THREADS DNA 2026-12] NEW: all particles linked together (a protein - RNA complex, a ribosome with its protein in building) are ONE body - they are moved
// by one vector together or not at all, otherwise diffusion would tear a complex apart. The move is done only when every new voxel of every particle of the group
// is free (or held by the group itself) and lies inside the exclusive region of the block processed now.
bool CellEngineVoxelSimulationSpace::MoveLinkedGroupOfParticlesByVectorInsideAllowedRegionOfVoxelSpaceBlock(const std::vector<Particle*>& GroupOfLinkedParticles, const SignedInt VectorX, const SignedInt VectorY, const SignedInt VectorZ)
{
    try
    {
        const SimulationSpaceSectorBounds& Region = AllowedRegionOfCurrentlyProcessedVoxelSpaceBlock;

        for (const Particle* ParticleOfGroup : GroupOfLinkedParticles)
            for (const auto& [X, Y, Z] : ParticleOfGroup->ListOfVoxels)
            {
                // the particles of the group must lie inside the exclusive region BEFORE the move as well - a particle of another block belongs to another thread.
                // Only this case is counted as a write refused outside the region: it means that the level of this complex was too low, which should never happen,
                // because the level is taken from the bounding box of the whole complex. A NEW position outside the region is normal - the complex simply does not move now.
                if (IsPointInsideAllowedRegionOfVoxelSpaceBlock(X, Y, Z, Region) == false)
                {
                    NumberOfWritesRefusedOutsideAllowedRegionInThread++;

                    return false;
                }

                if (IsPointInsideAllowedRegionOfVoxelSpaceBlock(static_cast<UnsignedInt>(X + VectorX), static_cast<UnsignedInt>(Y + VectorY), static_cast<UnsignedInt>(Z + VectorZ), Region) == false)
                    return false;

                if (const auto VoxelValue = GetSpaceVoxel(static_cast<UnsignedInt>(X + VectorX), static_cast<UnsignedInt>(Y + VectorY), static_cast<UnsignedInt>(Z + VectorZ)); VoxelValue != GetZeroSimulationSpaceVoxel() && IsVoxelHeldByLinkedGroupOfParticles(VoxelValue, GroupOfLinkedParticles) == false)
                    return false;
            }

        // all voxels of the group are taken away first and only then written at the new positions - a particle of the group must not erase a voxel written by another one
        for (Particle* ParticleOfGroup : GroupOfLinkedParticles)
            SetAllVoxelsInListOfVoxelsToValue(ParticleOfGroup->ListOfVoxels, GetZeroSimulationSpaceVoxel());

        for (Particle* ParticleOfGroup : GroupOfLinkedParticles)
        {
            MoveAllVoxelsInParticleVoxelListByVector(*ParticleOfGroup, VectorX, VectorY, VectorZ);
            SetAllVoxelsInListOfVoxelsToValue(ParticleOfGroup->ListOfVoxels, ParticleOfGroup->ParticleUniqueId);
            ParticleOfGroup->SetCenterCoordinates(ParticleOfGroup->Center.X + static_cast<float>(VectorX), ParticleOfGroup->Center.Y + static_cast<float>(VectorY), ParticleOfGroup->Center.Z + static_cast<float>(VectorZ));
        }

        return true;
    }
    CATCH("moving linked group of particles by vector inside allowed region of voxel space block")

    return false;
}

// [VOXEL THREADS 2026-12] NEW: fills the containers of "particles found in proximity" (as FindParticlesInProximityOfSimulationSpaceForSelectedSpace does)
// from a given list of particles of a sector, and sets the bounds of the sector for placing products of the reaction.
// only for a test: says how many blocks there are and how many particles each of them holds just now
std::string CellEngineVoxelSimulationSpace::GetWhereTheParticlesAreForTest()
{
    std::string Answer;

    const VoxelSpaceBlocksStateForThreads* const StateOfBlocks = PointerToTheStateOfVoxelSpaceBlocksForReactionsWithLinks != nullptr ? static_cast<const VoxelSpaceBlocksStateForThreads*>(PointerToTheStateOfVoxelSpaceBlocksForReactionsWithLinks) : GetStateOfVoxelSpaceBlocksForReactionsWithLinks();

    if (StateOfBlocks == nullptr)
        return "there is no state of blocks at all";

    UnsignedInt NumberOfParticlesInAllBlocks = 0;

    for (const auto& Block : StateOfBlocks->Blocks)
        NumberOfParticlesInAllBlocks += Block.Particles.size();

    Answer = "blocks = " + std::to_string(StateOfBlocks->Blocks.size()) + " , particles in all the blocks together = " + std::to_string(NumberOfParticlesInAllBlocks)
           + " , particles kept aside without voxels = " + std::to_string(StateOfBlocks->ParticlesWithoutVoxels.size())
           + " , in the container of this object = " + std::to_string(GetParticles().size())
           + " , particles are in blocks now = " + (StateOfBlocks->ParticlesAreInBlocks ? "YES" : "NO");

    return Answer;
}

// [THE SERIAL PHASE READS EVERY BLOCK 2026-12] NEW - finds the particle of this unique id for a reaction which has to reach a particle linked to
// it, looking in EVERY block of the space while the serial phase is running.
//
// WHY THIS IS NEEDED, from the beginning. Every particle of the cell is handed out to exactly ONE block, chosen by where its centre lies, and a
// thread working on a block can see only the particles of that block. A link very often leads to a particle lying somewhere else - a polymerase
// standing on the chromosome is exactly that, because the chromosome winds through the whole cell and its nucleotides are spread over every
// block. So the particle was simply not there to be found, the reaction was judged impossible, and no transcription could ever add a letter.
// Measured before this: of 599 tests of the ingredients, 593 were refused ONLY because a linked particle could not be found.
//
// WHY IT IS SAFE HERE AND NOWHERE ELSE. During the serial phase every other worker thread waits in the barrier - the code of that phase says so
// of its own exclusive region - so nothing anywhere is being changed by anybody else and any container may be read. Outside that phase this must
// not be done, and an earlier attempt to do it at any time stopped the program at once. The flag says which case we are in.
//
// WHY NOTHING HAS TO BE MOVED. The particle is given back exactly where it lies; it is not carried into this thread's container. The order of the
// stages of a step is: phases of blocks, then the serial phase, then migration pass one. So if this reaction moves a particle far enough for its
// centre to leave its block, the migration which runs immediately afterwards notices that by itself and hands the particle over properly, with
// the sorted outboxes which keep the result the same whatever the number of threads. Nothing about migration has to be written here.
Particle* CellEngineVoxelSimulationSpace::FindParticleForReactionWithLinks(const UniqueIdUInt64Type ParticleUniqueId)
{
    COUNT_FOR_DIAGNOSIS(NumberOfTimesTheSearchOfEveryBlockWasEntered++;)
    if (Particle* const ParticleFoundInTheContainerOfThisThread = FindParticleFromUniqueId(ParticleUniqueId); ParticleFoundInTheContainerOfThisThread != nullptr)
        return ParticleFoundInTheContainerOfThisThread;

    VoxelSpaceBlocksStateForThreads* const StateOfBlocks = PointerToTheStateOfVoxelSpaceBlocksForReactionsWithLinks != nullptr ? static_cast<VoxelSpaceBlocksStateForThreads*>(PointerToTheStateOfVoxelSpaceBlocksForReactionsWithLinks) : GetStateOfVoxelSpaceBlocksForReactionsWithLinks();

    if (ItIsTheSerialPhaseOfVoxelSpaceBlocksNow == false || StateOfBlocks == nullptr)
        return nullptr;

    COUNT_FOR_DIAGNOSIS(NumberOfTimesTheSearchOfEveryBlockReallyLookedInTheBlocks++;)
    for (auto& Block : StateOfBlocks->Blocks)
    {
        const auto ParticleIterator = Block.Particles.find(ParticleUniqueId);

        if (ParticleIterator != Block.Particles.end() && ParticleIterator->second.ParticleUniqueId == ParticleUniqueId)
        {
            COUNT_FOR_DIAGNOSIS(NumberOfLinkedParticlesFoundInAnotherBlock++;)
            return &ParticleIterator->second;
        }
    }

    // a particle which was put aside because it has no voxels at all is kept apart from the blocks
    for (auto& NodeOfParticleWithoutVoxels : StateOfBlocks->ParticlesWithoutVoxels)
        if (NodeOfParticleWithoutVoxels.empty() == false && NodeOfParticleWithoutVoxels.key() == ParticleUniqueId)
        {
            COUNT_FOR_DIAGNOSIS(NumberOfLinkedParticlesFoundInAnotherBlock++;)
            return &NodeOfParticleWithoutVoxels.mapped();
        }

    return nullptr;
}

// [WHAT TOUCHES A BIG PARTICLE 2026-12] NEW - the radius of a particle in voxels, worked out from how many voxels it fills.
//
// A ball of radius R holds about four thirds of pi times R to the third power voxels, so the radius is the cube root of three quarters of the
// number of voxels divided by pi. This costs one cube root and saves looking the kind of the particle up in the table of kinds.
UnsignedInt CellEngineVoxelSimulationSpace::GetRadiusInVoxelsOfParticleFromNumberOfItsVoxels(const std::size_t NumberOfVoxelsOfParticle)
{
    // [THE RADIUS OF A PARTICLE 2026-12] the formula itself now lives in one single place, so that this and the place where the protein is born
    // can never disagree about how wide a particle is
    return CellEngineUseful::GetRadiusInVoxelsOfParticleFromNumberOfItsVoxels(NumberOfVoxelsOfParticle);
}

// [WHAT TOUCHES A BIG PARTICLE 2026-12] NEW - adds the particles which really touch the big particles of this sector.
//
// HOW IT WORKS, STEP BY STEP.
//   1. Every particle of this sector is looked at, and the ones which are small are passed over at once - a small particle is well served by the
//      sector it lies in, and the great majority of particles are small, so almost nothing is done here in the ordinary case.
//   2. For a big particle, its radius is worked out from the number of voxels it fills, and the voxels which form a SHELL around it are read -
//      those whose distance from its centre lies between its own radius and its radius plus the reach.
//   3. Every number found written in such a voxel is another particle standing against the surface of this one. Those are added to the particles
//      which may react here.
//   4. A particle whose centre lies outside the piece of space this worker thread is allowed to write into is NOT added, because a reaction with
//      it would try to write where this thread must not write.
//
// The voxels themselves are the map of who is where, so no list has to be searched: the shell is simply read out of the space.
UnsignedInt CellEngineVoxelSimulationSpace::AddParticlesWhichTouchBigParticlesOfSectorToProximity(const std::vector<UniqueIdUInt64Type>& ParticlesInSector)
{
    UnsignedInt NumberOfParticlesAdded = 0;

    try
    {
        const SignedInt ReachAroundBigParticle = static_cast<SignedInt>(CellEngineConfigDataObject.ReachInVoxelsAroundBigParticleForProximity);
        const UnsignedInt SmallestRadiusCountedAsBig = CellEngineConfigDataObject.SmallestRadiusInVoxelsOfParticleCountedAsBig;
        const SignedInt SizeOfSpace = static_cast<SignedInt>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

        const SimulationSpaceSectorBounds BoundsOfAllowedRegion = GetBoundsForThreadSector();

        for (const auto ParticleUniqueIdOfBigParticle : ParticlesInSector)
        {
            const Particle* const ParticleOfBig = FindParticleFromUniqueId(ParticleUniqueIdOfBigParticle);

            if (ParticleOfBig == nullptr || ParticleOfBig->ListOfVoxels.empty() == true)
                continue;

            const UnsignedInt RadiusOfBigParticle = GetRadiusInVoxelsOfParticleFromNumberOfItsVoxels(ParticleOfBig->ListOfVoxels.size());

            if (RadiusOfBigParticle < SmallestRadiusCountedAsBig)
                continue;

            COUNT_FOR_DIAGNOSIS(NumberOfBigParticlesExaminedForTouching++;)
            const SignedInt CenterX = static_cast<SignedInt>(ParticleOfBig->Center.X);
            const SignedInt CenterY = static_cast<SignedInt>(ParticleOfBig->Center.Y);
            const SignedInt CenterZ = static_cast<SignedInt>(ParticleOfBig->Center.Z);

            const SignedInt OuterDistance = static_cast<SignedInt>(RadiusOfBigParticle) + ReachAroundBigParticle;
            const SignedInt InnerDistanceSquared = (static_cast<SignedInt>(RadiusOfBigParticle) - 1) * (static_cast<SignedInt>(RadiusOfBigParticle) - 1);
            const SignedInt OuterDistanceSquared = OuterDistance * OuterDistance;

            for (SignedInt OffsetZ = -OuterDistance; OffsetZ <= OuterDistance; OffsetZ++)
                for (SignedInt OffsetY = -OuterDistance; OffsetY <= OuterDistance; OffsetY++)
                    for (SignedInt OffsetX = -OuterDistance; OffsetX <= OuterDistance; OffsetX++)
                    {
                        const SignedInt DistanceSquared = OffsetX * OffsetX + OffsetY * OffsetY + OffsetZ * OffsetZ;

                        if (DistanceSquared < InnerDistanceSquared || DistanceSquared > OuterDistanceSquared)
                            continue;

                        const SignedInt PosX = CenterX + OffsetX, PosY = CenterY + OffsetY, PosZ = CenterZ + OffsetZ;

                        if (PosX < 0 || PosY < 0 || PosZ < 0 || PosX >= SizeOfSpace || PosY >= SizeOfSpace || PosZ >= SizeOfSpace)
                            continue;

                        const auto ParticleUniqueIdFoundInVoxel = GetSpaceVoxel(static_cast<UnsignedInt>(PosX), static_cast<UnsignedInt>(PosY), static_cast<UnsignedInt>(PosZ));

                        if (ParticleUniqueIdFoundInVoxel == GetZeroSimulationSpaceVoxel() || ParticleUniqueIdFoundInVoxel == ParticleUniqueIdOfBigParticle)
                            continue;

                        if (FoundParticlesUniqueIdsInVoxelSpaceBlockSector.contains(ParticleUniqueIdFoundInVoxel) == true)
                            continue;

                        const Particle* const ParticleFound = FindParticleFromUniqueId(ParticleUniqueIdFoundInVoxel);

                        if (ParticleFound == nullptr)
                            continue;

                        // a particle whose centre lies outside the region this thread may write into is left alone
                        if (ParticleFound->Center.X < BoundsOfAllowedRegion.StartXPos || ParticleFound->Center.X >= BoundsOfAllowedRegion.StartXPos + BoundsOfAllowedRegion.SizeX
                         || ParticleFound->Center.Y < BoundsOfAllowedRegion.StartYPos || ParticleFound->Center.Y >= BoundsOfAllowedRegion.StartYPos + BoundsOfAllowedRegion.SizeY
                         || ParticleFound->Center.Z < BoundsOfAllowedRegion.StartZPos || ParticleFound->Center.Z >= BoundsOfAllowedRegion.StartZPos + BoundsOfAllowedRegion.SizeZ)
                            continue;

                        SaveParticleFoundInProximity(ParticleUniqueIdFoundInVoxel, FoundParticlesUniqueIdsInVoxelSpaceBlockSector, true);

                        NumberOfParticlesAdded++;
                        COUNT_FOR_DIAGNOSIS(NumberOfParticlesAddedBecauseTheyTouchABigParticle++;)
                    }
        }
    }
    CATCH("adding particles which touch big particles of sector to proximity")

    return NumberOfParticlesAdded;
}

void CellEngineVoxelSimulationSpace::SetParticlesFoundInProximityForVoxelSpaceBlockSector(const std::vector<UniqueIdUInt64Type>& ParticlesInSector, const SimulationSpaceSectorBounds& SectorBounds)
{
    try
    {
        // instead of scanning all voxels of the sector - the candidates are the particles of the block whose centers lie in the sector
        // (a particle occupying many sectors is a candidate only in one of them, so it gets only one chance to react in one step)
        MakingZeroSizeForContainersForFoundParticlesInProximity();

        FoundParticlesUniqueIdsInVoxelSpaceBlockSector.clear();
        for (const auto ParticleUniqueId : ParticlesInSector)
            SaveParticleFoundInProximity(ParticleUniqueId, FoundParticlesUniqueIdsInVoxelSpaceBlockSector, true);

        // [WHAT TOUCHES A BIG PARTICLE 2026-12] ADDED - beside the particles which happen to lie in this sector, the particles which really TOUCH
        // the big particles of this sector are added as well. See the note at the setting in the configuration for why a sector alone is not
        // enough for a particle which is wider than a sector.
        if (CellEngineConfigDataObject.AddParticlesWhichTouchBigParticlesToProximity == true)
            AddParticlesWhichTouchBigParticlesOfSectorToProximity(ParticlesInSector);

        ActualSimulationSpaceSectorBoundsObject = SectorBounds;
    }
    CATCH("setting particles found in proximity for voxel space block sector")
}

// [VOXEL THREADS 2026-12] NEW: one reaction drawn with equal probability from the reactions possible in this sector
UnsignedInt CellEngineVoxelSimulationSpace::ChooseOneRandomReactionFromPossibleReactions(const set<UnsignedInt>& PossibleReactionsIdNums)
{
    uniform_int_distribution<UnsignedInt> UniformDistributionObjectUint64t(0, PossibleReactionsIdNums.size() - 1);

    return *next(begin(PossibleReactionsIdNums), static_cast<SignedInt>(GetRandomValue<uniform_int_distribution, UnsignedInt>(UniformDistributionObjectUint64t)));
}

// [VOXEL THREADS 2026-12] NEW: does the chosen reaction need a larger exclusive region than the current level has? Then it is not executed now but deferred
// to a higher level (its level is given back in RequiredLevelOfChosenReaction).
bool CellEngineVoxelSimulationSpace::IsChosenReactionDeferredToHigherLevelInVoxelSpaceBlock(const UnsignedInt ChosenReactionIdNum, const std::vector<std::uint8_t>* RequiredLevelOfReactions, const std::uint8_t CurrentLevel, std::uint8_t& RequiredLevelOfChosenReaction)
{
    if (RequiredLevelOfReactions == nullptr)
        return false;

    const auto ReactionIter = ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.find(ChosenReactionIdNum);
    if (ReactionIter == ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.end() || ReactionIter->second >= RequiredLevelOfReactions->size())
        return false;

    if ((*RequiredLevelOfReactions)[ReactionIter->second] <= CurrentLevel)
        return false;

    RequiredLevelOfChosenReaction = (*RequiredLevelOfReactions)[ReactionIter->second];

    return true;
}

// [VOXEL THREADS 2026-12] NEW: one random reaction in one sector of a block - the equivalent of GenerateOneRandomReactionForSelectedSpace for the parallel execution.
// The chosen reaction is not executed but returned as deferred (ReactionDeferredToHigherLevel) when it needs a larger exclusive region than the current level has
// (too large products, or - with option NucleicAcidsAndLinkedParticlesReactionsInSerialPhase - nucleic acids / special functions).
ResultOfReactionInVoxelSpaceBlockSector CellEngineVoxelSimulationSpace::GenerateOneRandomReactionForVoxelSpaceBlockSector(const std::vector<UniqueIdUInt64Type>& ParticlesInSector, const SimulationSpaceSectorBounds& SectorBounds, const std::vector<std::uint8_t>* RequiredLevelOfReactions, const std::uint8_t CurrentLevel, UnsignedInt& ChosenReactionIdNum, std::uint8_t& RequiredLevelOfChosenReaction)
{
    try
    {
        PrepareRandomReaction();

        if (ParticlesInSector.empty() == true)
            return ResultOfReactionInVoxelSpaceBlockSector::NoReactionPossible;

        // [A LINK MUST BE FOUND IN THE SERIAL PHASE 2026-12] ADDED - at the level of the serial phase the whole space is the exclusive region of
        // the one thread which is working and no other thread is changing anything, so a reaction may look for a particle linked to it in the
        // main container of the whole space. At every lower level it may not. The LEVEL is what gives that guarantee, so the flag is set from it.
        ItIsTheSerialPhaseOfVoxelSpaceBlocksNow = (CurrentLevel >= VoxelSpaceBlocksLevelOfSerialPhase);

        SetParticlesFoundInProximityForVoxelSpaceBlockSector(ParticlesInSector, SectorBounds);

        // the same choice as in FindAndExecuteRandomReactionProper, but the chosen reaction may be deferred to a level with a larger exclusive region
        const set<UnsignedInt> PossibleReactionsIdNums = GetAllPossibleReactionsFromParticlesInProximity();
        if (PossibleReactionsIdNums.empty() == true)
            return ResultOfReactionInVoxelSpaceBlockSector::NoReactionPossible;

        ChosenReactionIdNum = ChooseOneRandomReactionFromPossibleReactions(PossibleReactionsIdNums);

        if (IsChosenReactionDeferredToHigherLevelInVoxelSpaceBlock(ChosenReactionIdNum, RequiredLevelOfReactions, CurrentLevel, RequiredLevelOfChosenReaction) == true)
            return ResultOfReactionInVoxelSpaceBlockSector::ReactionDeferredToHigherLevel;

        // [VOXEL THREADS DNA 2026-12] NEW: a reaction which wanted to write outside the exclusive region of this block (for example a polymerase docked to a nucleotide found by
        // walking the chain far from this block) wrote nothing - the placement was refused and the reaction was cancelled - so the whole sector is given to the next level,
        // which has a larger exclusive region. This is deterministic: it depends on the positions of the particles only, never on which thread was first.
        const UnsignedInt NumberOfWritesRefusedBeforeReaction = NumberOfWritesRefusedOutsideAllowedRegionInThread;

        if (FindAndExecuteChosenReaction(ChosenReactionIdNum) == true)
            return ResultOfReactionInVoxelSpaceBlockSector::ReactionExecuted;

        if (NumberOfWritesRefusedOutsideAllowedRegionInThread > NumberOfWritesRefusedBeforeReaction && CurrentLevel < VoxelSpaceBlocksLevelOfSerialPhase)
        {
            RequiredLevelOfChosenReaction = static_cast<std::uint8_t>(CurrentLevel + 1);

            return ResultOfReactionInVoxelSpaceBlockSector::ReactionDeferredToHigherLevel;
        }

        return ResultOfReactionInVoxelSpaceBlockSector::ReactionNotExecuted;
    }
    CATCH("generating one random reaction for voxel space block sector")

    return ResultOfReactionInVoxelSpaceBlockSector::ReactionNotExecuted;
}

// [VOXEL THREADS 2026-12] NEW: executes a reaction chosen before (deferred from a former level) with the current particles of the sector.
bool CellEngineVoxelSimulationSpace::ExecuteChosenReactionForVoxelSpaceBlockSector(const std::vector<UniqueIdUInt64Type>& ParticlesInSector, const SimulationSpaceSectorBounds& SectorBounds, const UnsignedInt ReactionIdNum)
{
    // [A LINK MUST BE FOUND IN THE SERIAL PHASE 2026-12] ADDED - a reaction which was deferred and is being executed now is executed by the one
    // thread of the serial phase, so the same permission holds here. See the note in the function above.
    ItIsTheSerialPhaseOfVoxelSpaceBlocksNow = true;

    try
    {
        if (ParticlesInSector.empty() == true)
            return false;

        SetParticlesFoundInProximityForVoxelSpaceBlockSector(ParticlesInSector, SectorBounds);

        return FindAndExecuteChosenReaction(ReactionIdNum);
    }
    CATCH("executing chosen reaction for voxel space block sector")

    return false;
}

void CellEngineVoxelSimulationSpace::FillParticleElementInSpace(const UniqueIdUInt64Type ParticleUniqueId, const vector3_Real32 NewPointElement)
{
    try
    {
        SetValueToSpaceVoxelWithFillingListOfVoxelsOfParticle(&GetParticleFromUniqueId(ParticleUniqueId).ListOfVoxels, ParticleUniqueId, NewPointElement.X, NewPointElement.Y, NewPointElement.Z);
    }
    CATCH("filling particle element in space")
}

Particle& CellEngineVoxelSimulationSpace::GetParticleFromUniqueIdForGenerator(const UniqueIdUInt64Type ParticleUniqueId)
{
    return GetParticleFromUniqueId(ParticleUniqueId);
}

void CellEngineVoxelSimulationSpace::SetAtomInVoxelSimulationSpace(const UniqueIdUInt64Type ParticleUniqueId, const CellEngineAtom& AppliedAtom)
{
    try
    {
        const UnsignedInt PosX = ConvertToSpaceCoordinate(AppliedAtom.X);
        const UnsignedInt PosY = ConvertToSpaceCoordinate(AppliedAtom.Y);
        const UnsignedInt PosZ = ConvertToSpaceCoordinate(AppliedAtom.Z);

        GetMinMaxOfCoordinates<UnsignedInt>(PosX, PosY, PosZ, XMinGlobal, XMaxGlobal, YMinGlobal, YMaxGlobal, ZMinGlobal, ZMaxGlobal);

        if (GetSpaceVoxel(PosX, PosY, PosZ) == GetZeroSimulationSpaceVoxel())
            SetValueToSpaceVoxelWithFillingListOfVoxelsOfParticle(&GetParticleFromUniqueId(ParticleUniqueId).ListOfVoxels, ParticleUniqueId, PosX, PosY, PosZ);
    }
    CATCH("setting atom in voxel simulation space")
}

void CellEngineVoxelSimulationSpace::ClearSelectedSpace(const UnsignedInt StartXPosParam, const UnsignedInt StartYPosParam, const UnsignedInt StartZPosParam, const UnsignedInt StepXParam, const UnsignedInt StepYParam, const UnsignedInt StepZParam, const UnsignedInt SizeXParam, UnsignedInt SizeYParam, const UnsignedInt SizeZParam) const
{
    try
    {
        SetValueToVoxelsForCuboidSelectedSpace(nullptr, GetZeroSimulationSpaceVoxel(), StartXPosParam, StartYPosParam, StartZPosParam, StepXParam, StepYParam, StepZParam, SizeXParam, SizeYParam, SizeZParam);
    }
    CATCH("clearing selected space")
}

void CellEngineVoxelSimulationSpace::ClearWholeVoxelSpace() const
{
    try
    {
        SetValueToVoxelsForCuboidSelectedSpace(nullptr, GetZeroSimulationSpaceVoxel(), 0, 0, 0, 1, 1, 1, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
    }
    CATCH("clearing whole voxel space")
};

void CellEngineVoxelSimulationSpace::ClearVoxelSpaceAndParticles()
{
    try
    {
        GetParticles().clear();
        ClearWholeVoxelSpace();
    }
    CATCH("clearing voxel space and particles")
}

// [PROTEIN CREATED AT START OF TRANSLATION 2026-12] NEW - creates ONE new particle of the chosen kind at the chosen place in the VOXEL space.
//
// It keeps to the same rule as every other write of a worker of a block: the place is first tested against the region which this worker is
// allowed to touch, and only a place INSIDE that region is written. A place outside it is refused and counted in exactly the same counter as
// every other refused write, so a particle created by a reaction can never reach into the block of another thread.
//
// Gives back the unique number of the new particle, or zero when the place lies outside the allowed region, outside the space, or is taken.
UniqueIdUInt64Type CellEngineVoxelSimulationSpace::AddNewSingleParticleOfChosenKindAtChosenCenterInSimulationSpace(const UniqueIdUInt32Type ParticleKindIdOfNewParticle, const vector3_Real32& CenterOfNewParticle)
{
    try
    {
        const UnsignedInt PosX = static_cast<UnsignedInt>(CenterOfNewParticle.X);
        const UnsignedInt PosY = static_cast<UnsignedInt>(CenterOfNewParticle.Y);
        const UnsignedInt PosZ = static_cast<UnsignedInt>(CenterOfNewParticle.Z);

        if (PosX >= CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension || PosY >= CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension || PosZ >= CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension)
            return 0;

        if (const SimulationSpaceSectorBounds BoundsOfAllowedRegion = GetBoundsForThreadSector(); !(static_cast<RealType>(PosX) >= BoundsOfAllowedRegion.StartXPos && static_cast<RealType>(PosX) < BoundsOfAllowedRegion.StartXPos + BoundsOfAllowedRegion.SizeX && static_cast<RealType>(PosY) >= BoundsOfAllowedRegion.StartYPos && static_cast<RealType>(PosY) < BoundsOfAllowedRegion.StartYPos + BoundsOfAllowedRegion.SizeY && static_cast<RealType>(PosZ) >= BoundsOfAllowedRegion.StartZPos && static_cast<RealType>(PosZ) < BoundsOfAllowedRegion.StartZPos + BoundsOfAllowedRegion.SizeZ))
        {
            NumberOfWritesRefusedOutsideAllowedRegionInThread++;

            return 0;
        }

        if (GetSpaceVoxel(PosX, PosY, PosZ) != GetZeroSimulationSpaceVoxel())
            return 0;

        const UniqueIdUInt64Type ParticleUniqueIdOfNewParticle = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ParticleKindIdOfNewParticle, 0, -1, 0, 0, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor())));

        Particle& ParticleOfNewKind = GetParticleFromUniqueId(ParticleUniqueIdOfNewParticle);

        SetValueToVoxelsForCuboidSelectedSpace(&ParticleOfNewKind.ListOfVoxels, ParticleUniqueIdOfNewParticle, PosX, PosY, PosZ, 1, 1, 1, 1, 1, 1);

        ParticleOfNewKind.Center = vector3_Real32{ static_cast<RealType>(PosX), static_cast<RealType>(PosY), static_cast<RealType>(PosZ) };

        return ParticleUniqueIdOfNewParticle;
    }
    CATCH("adding new single particle of chosen kind at chosen center in voxel simulation space")

    return 0;
}

SimulationSpaceSectorBounds CellEngineVoxelSimulationSpace::GetBoundsForThreadSector()
{
    SimulationSpaceSectorBounds SimulationSpaceSectorBoundsObject{};

    try
    {
        // [VOXEL THREADS 2026-12] NEW: during parallel processing of a block of the voxel space a thread may touch only voxels of its exclusive region (block + halo)
        if (ProcessingOfVoxelSpaceBlockIsActive == true)
            return AllowedRegionOfCurrentlyProcessedVoxelSpaceBlock;

        if (CurrentParallelTaskIndex == 0)
            SimulationSpaceSectorBoundsObject.SetParameters(0, 0, 0, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
        else
            SimulationSpaceSectorBoundsObject.SetParametersForParallelExecutionSectors(CurrentParallelTaskPos, CellEngineConfigDataObject.SizeOfXInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfYInOneParallelTasksInSimulationSpace, CellEngineConfigDataObject.SizeOfZInOneParallelTasksInSimulationSpace);
    }
    CATCH("getting bounds for thread sector")

    return SimulationSpaceSectorBoundsObject;
}

void CellEngineVoxelSimulationSpace::GenerateOneStepOfElectricDiffusionForSelectedSpace(const TypesOfLookingForParticlesInProximity TypeOfLookingForParticles, const UnsignedInt AdditionalSpaceBoundFactor, const double MultiplyElectricChargeFactor, UniqueIdUInt64Type StartParticleUniqueIdParam, UniqueIdUInt64Type EndParticleUniqueIdParam, const UnsignedInt StartXPosParam, const UnsignedInt StartYPosParam, const UnsignedInt StartZPosParam, const UnsignedInt SizeXParam, const UnsignedInt SizeYParam, const UnsignedInt SizeZParam)
{
    try
    {
        CellEngineUseful::SwitchOffLogs();

        ElectricChargeType NeighbourPoints[3][3][3];

        FindParticlesInProximityOfSimulationSpaceForSelectedSpace(false, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);

        const auto ParticlesSortedByCapacityFoundInProximityCopy(LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity);

        for (auto& ParticleInProximityIndex : ParticlesSortedByCapacityFoundInProximityCopy)
            if (CellEngineUseful::IsDNA(GetParticleFromUniqueId(ParticleInProximityIndex).ParticleKindId) == false)
                GenerateOneStepOfElectricDiffusionForOneParticle(TypeOfLookingForParticles, AdditionalSpaceBoundFactor, MultiplyElectricChargeFactor, ParticleInProximityIndex, &NeighbourPoints, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);

        CellEngineUseful::SwitchOnLogs();
    }
    CATCH("generating one step of electric diffusion")
}

void CellEngineVoxelSimulationSpace::GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInThreads(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const bool InBounds, const UnsignedInt StartSectorXPosParam, const UnsignedInt StartSectorYPosParam, const UnsignedInt StartSectorZPosParam, const RealType StartXPosParam, const RealType StartYPosParam, const RealType StartZPosParam, const RealType SizeXParam, const RealType SizeYParam, const RealType SizeZParam)
{
    try
    {
        uniform_int_distribution<SignedInt> UniformDistributionObjectMoveParticleDirection_int64t(-1, 1);

        FindParticlesInProximityOfSimulationSpaceForSelectedSpace(false, StartSectorXPosParam, StartSectorYPosParam, StartSectorZPosParam, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType);

        for (const auto& ParticleInProximityIndex : LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity)
            if (CellEngineUseful::IsDNA(GetParticleFromUniqueId(ParticleInProximityIndex).ParticleKindId) == false)
                MoveParticleByVectorIfSpaceIsEmptyAndIsInBounds(GetParticleFromUniqueId(ParticleInProximityIndex), Particles, CurrentThreadLocalSimulationSpaceData->ListOfParticlesToChangeSectors, GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t), GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t), GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t), StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);
    }
    CATCH("generating one step of diffusion for selected space")
}

void CellEngineVoxelSimulationSpace::GenerateNStepsOfDiffusionForWholeCellSpace(const shared_ptr<CellEngineSimulationSpace>& CurrentThreadLocalSimulationSpaceData, const bool InBounds, const RealType XStartParam, const RealType YStartParam, const RealType ZStartParam, const RealType XStepParam, const RealType YStepParam, const RealType ZStepParam, const RealType XSizeParam, const RealType YSizeParam, const RealType ZSizeParam, const RealType NumberOfSimulationSteps)
{
    try
    {
        CellEngineUseful::SwitchOffLogs();

        for (UnsignedInt Step = 1; Step <= NumberOfSimulationSteps; Step++)
            for (UnsignedInt PosX = XStartParam; PosX < XSizeParam; PosX += XStepParam)
                for (UnsignedInt PosY = YStartParam; PosY < YSizeParam; PosY += YStepParam)
                    for (UnsignedInt PosZ = ZStartParam; PosZ < ZSizeParam; PosZ += ZStepParam)
                        GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInThreads(CurrentThreadLocalSimulationSpaceData, InBounds, PosX, PosY, PosZ, XStepParam, YStepParam, ZStepParam, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType);

        CheckConditionsToIncSimulationStepNumberForStatistics();

        CellEngineUseful::SwitchOnLogs();
    }
    CATCH("generating diffusion for whole cell space")
}

void CellEngineVoxelSimulationSpace::GenerateOneRandomReactionForSelectedSpace(const RealType StartXPosParam, const RealType StartYPosParam, const RealType StartZPosParam, const RealType SizeXParam, const RealType SizeYParam, const RealType SizeZParam, const bool FindParticlesInProximityBool)
{
    try
    {
        PrepareRandomReaction();

        if (FindParticlesInProximityBool == false || (FindParticlesInProximityBool == true && FindParticlesInProximityOfSimulationSpaceForSelectedSpace(true, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam) == true))
        {
            ActualSimulationSpaceSectorBoundsObject = { .StartXPos = StartXPosParam, .StartYPos = StartYPosParam, .StartZPos = StartZPosParam, .SizeX = SizeXParam, .SizeY = SizeYParam, .SizeZ = SizeZParam, .EndXPos = StartXPosParam + SizeXParam - 1, .EndYPos = StartYPosParam + SizeYParam - 1, .EndZPos = StartZPosParam + SizeZParam - 1 };

            FindAndExecuteRandomReaction(min(LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity.size(), ChemicalReactionsManagerObject.MaxNumberOfReactants));
        }
    }
    CATCH("generating random reaction for selected space")
}

void CellEngineVoxelSimulationSpace::GenerateNStepsOfOneRandomReactionForWholeCellSpace(const RealType XStartParam, const RealType YStartParam, const RealType ZStartParam, const RealType XStepParam, const RealType YStepParam, const RealType ZStepParam, const RealType XSizeParam, RealType YSizeParam, const RealType ZSizeParam, const RealType NumberOfSimulationSteps)
{
    try
    {
        CellEngineExecutionTimeStatisticsObject.PrintMeasureTime();

        const auto start_time = chrono::high_resolution_clock::now();

        CellEngineUseful::SwitchOffLogs();

        for (UnsignedInt Step = 1; Step <= NumberOfSimulationSteps; Step++)
            for (UnsignedInt PosX = XStartParam; PosX < XSizeParam; PosX += XStepParam)
                for (UnsignedInt PosY = YStartParam; PosY < YSizeParam; PosY += YStepParam)
                    for (UnsignedInt PosZ = ZStartParam; PosZ < ZSizeParam; PosZ += ZStepParam)
                        GenerateOneRandomReactionForSelectedSpace(PosX, PosY, PosZ, XStepParam, YStepParam, ZStepParam, true);

        CheckConditionsToIncSimulationStepNumberForStatistics();

        CellEngineUseful::SwitchOnLogs();

        const auto stop_time = chrono::high_resolution_clock::now();

        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, "Execution of generating random reactions in whole cell space has taken time: ","Execution in threads")));

        CellEngineExecutionTimeStatisticsObject.PrintMeasureTime();
    }
    CATCH("generating n steps of random reactions for whole cell space")
}

void CellEngineVoxelSimulationSpace::GenerateOneChosenReactionForSelectedSpace(const RealType ReactionId, const RealType StartXPosParam, const RealType StartYPosParam, const RealType StartZPosParam, const RealType SizeXParam, const RealType SizeYParam, const RealType SizeZParam)
{
    try
    {
        if (FindParticlesInProximityOfSimulationSpaceForSelectedSpace(true, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam) == true)
            if (ReactionId != 0)
            {
                ActualSimulationSpaceSectorBoundsObject = { .StartXPos = StartXPosParam, .StartYPos = StartYPosParam, .StartZPos = StartZPosParam, .SizeX = SizeXParam, .SizeY = SizeYParam, .SizeZ = SizeZParam, .EndXPos = StartXPosParam + SizeXParam - 1, .EndYPos = StartYPosParam + SizeYParam - 1, .EndZPos = StartZPosParam + SizeZParam - 1 };
                FindAndExecuteChosenReaction(ReactionId);
            }
    }
    CATCH("generating random reaction for particle")
}

void CellEngineVoxelSimulationSpace::GenerateNStepsOfOneChosenReactionForWholeCellSpace(const UnsignedInt ReactionId, const UnsignedInt XStartParam, const UnsignedInt YStartParam, const UnsignedInt ZStartParam, const UnsignedInt XStepParam, const UnsignedInt YStepParam, const UnsignedInt ZStepParam, const UnsignedInt XSizeParam, UnsignedInt YSizeParam, const UnsignedInt ZSizeParam, const UnsignedInt NumberOfSimulationSteps)
{
    try
    {
        CellEngineUseful::SwitchOffLogs();

        for (UnsignedInt Step = 1; Step <= NumberOfSimulationSteps; Step++)
            for (UnsignedInt PosX = XStartParam; PosX < XSizeParam; PosX += XStepParam)
                for (UnsignedInt PosY = YStartParam; PosY < YSizeParam; PosY += YStepParam)
                    for (UnsignedInt PosZ = ZStartParam; PosZ < ZSizeParam; PosZ += ZStepParam)
                        GenerateOneChosenReactionForSelectedSpace(ReactionId, PosX, PosY, PosZ, XStepParam, YStepParam, ZStepParam);

        CheckConditionsToIncSimulationStepNumberForStatistics();

        CellEngineUseful::SwitchOnLogs();
    }
    CATCH("generating random reactions for whole cell space")
}

void CellEngineVoxelSimulationSpace::GenerateOneStepOfDiffusionForSelectedRangeOfParticles(UniqueIdUInt64Type StartParticleUniqueIdParam, UniqueIdUInt64Type EndParticleUniqueIdParam, const UnsignedInt StartXPosParam, const UnsignedInt StartYPosParam, const UnsignedInt StartZPosParam, const UnsignedInt SizeXParam, const UnsignedInt SizeYParam, const UnsignedInt SizeZParam)
{
    try
    {
        uniform_int_distribution<SignedInt> UniformDistributionObjectMoveParticleDirection_int64t(-1, 1);

        for (UniqueIdUInt64Type ParticleUniqueId = StartParticleUniqueIdParam; ParticleUniqueId <= EndParticleUniqueIdParam; ParticleUniqueId++)
            MoveParticleByVectorIfSpaceIsEmptyAndIsInBounds(GetParticleFromUniqueId(ParticleUniqueId), Particles, CellEngineUseful::AsLvalue(vector<ParticleToBeMovedFromOneSectorToAnotherSector>()), GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t), GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t), GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t), StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);
    }
    CATCH("generating one step of diffusion for selected range of particles")
}

void CellEngineVoxelSimulationSpace::GenerateOneStepOfElectricDiffusionForSelectedRangeOfParticles(const TypesOfLookingForParticlesInProximity TypeOfLookingForParticles, const UnsignedInt AdditionalSpaceBoundFactor, const double MultiplyElectricChargeFactor, UniqueIdUInt64Type StartParticleUniqueIdParam, UniqueIdUInt64Type EndParticleUniqueIdParam, const UnsignedInt StartXPosParam, const UnsignedInt StartYPosParam, const UnsignedInt StartZPosParam, const UnsignedInt SizeXParam, const UnsignedInt SizeYParam, const UnsignedInt SizeZParam)
{
    try
    {
        CellEngineUseful::SwitchOffLogs();

        ElectricChargeType NeighbourPoints[3][3][3];

        for (UniqueIdUInt64Type ParticleUniqueId = StartParticleUniqueIdParam; ParticleUniqueId <= EndParticleUniqueIdParam; ParticleUniqueId++)
            GenerateOneStepOfElectricDiffusionForOneParticle(TypeOfLookingForParticles, AdditionalSpaceBoundFactor, MultiplyElectricChargeFactor, ParticleUniqueId, &NeighbourPoints, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);

        CellEngineUseful::SwitchOnLogs();
    }
    CATCH("generating one step of electric diffusion")
}

void CellEngineVoxelSimulationSpace::GenerateNStepsOfDiffusionForBigPartOfCellSpace(const bool InBounds, const UnsignedInt SizeNMultiplyFactor, const UnsignedInt XStartParam, const UnsignedInt YStartParam, const UnsignedInt ZStartParam, const UnsignedInt XStepParam, const UnsignedInt YStepParam, const UnsignedInt ZStepParam, const UnsignedInt XSizeParam, const UnsignedInt YSizeParam, const UnsignedInt ZSizeParam, const UnsignedInt NumberOfSimulationSteps)
{
    try
    {
        CellEngineUseful::SwitchOffLogs();

        for (UnsignedInt Step = 1; Step <= NumberOfSimulationSteps; Step++)
            for (UnsignedInt PosX = XStartParam - SizeNMultiplyFactor * XStepParam; PosX <= XStartParam + SizeNMultiplyFactor * XStepParam; PosX += XStepParam)
                for (UnsignedInt PosY = YStartParam - SizeNMultiplyFactor * YStepParam; PosY <= YStartParam + SizeNMultiplyFactor * YStepParam; PosY += YStepParam)
                    for (UnsignedInt PosZ = ZStartParam - SizeNMultiplyFactor * ZStepParam; PosZ <= ZStartParam + SizeNMultiplyFactor * ZStepParam; PosZ += ZStepParam)
                        GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInThreads(nullptr, InBounds, PosX, PosY, PosZ, XStepParam, YStepParam, ZStepParam, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType);

        CheckConditionsToIncSimulationStepNumberForStatistics();

        CellEngineUseful::SwitchOnLogs();
    }
    CATCH("generating diffusion for big part of cell")
}

void CellEngineVoxelSimulationSpace::GenerateNStepsOfOneRandomReactionForBigPartOfCellSpace(const UnsignedInt SizeNMultiplyFactor, const UnsignedInt XStartParam, const UnsignedInt YStartParam, const UnsignedInt ZStartParam, const UnsignedInt XStepParam, const UnsignedInt YStepParam, const UnsignedInt ZStepParam, const UnsignedInt XSizeParam, const UnsignedInt YSizeParam, const UnsignedInt ZSizeParam, const UnsignedInt NumberOfSimulationSteps)
{
    try
    {
        CellEngineUseful::SwitchOffLogs();

        for (UnsignedInt Step = 1; Step <= NumberOfSimulationSteps; Step++)
            for (UnsignedInt PosX = XStartParam - SizeNMultiplyFactor * XStepParam; PosX <= XStartParam + SizeNMultiplyFactor * XStepParam; PosX += XStepParam)
                for (UnsignedInt PosY = YStartParam - SizeNMultiplyFactor * YStepParam; PosY <= YStartParam + SizeNMultiplyFactor * YStepParam; PosY += YStepParam)
                    for (UnsignedInt PosZ = ZStartParam - SizeNMultiplyFactor * ZStepParam; PosZ <= ZStartParam + SizeNMultiplyFactor * ZStepParam; PosZ += ZStepParam)
                        GenerateOneRandomReactionForSelectedSpace(PosX, PosY, PosZ, XStepParam, YStepParam, ZStepParam, true);

        CheckConditionsToIncSimulationStepNumberForStatistics();

        CellEngineUseful::SwitchOnLogs();
    }
    CATCH("generating random reactions for big part of cell")
}

bool CellEngineVoxelSimulationSpace::MoveParticleByVectorIfSpaceIsEmptyAndIsInBounds(Particle &ParticleObject, ParticlesContainer<Particle>& ParticlesInSector, vector<ParticleToBeMovedFromOneSectorToAnotherSector>& ListOfParticlesToChangeSectors, const RealType VectorX, const RealType VectorY, const RealType VectorZ, const RealType StartXPosParam, const RealType StartYPosParam, const RealType StartZPosParam, const RealType SizeXParam, const RealType SizeYParam, const RealType SizeZParam)
{
    return MoveParticleByVectorIfVoxelSpaceIsEmptyAndIsInBounds(ParticleObject, VectorX, VectorY, VectorZ, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);
}

bool CellEngineVoxelSimulationSpace::CheckIfSpaceIsEmptyAndIsInBoundsForParticleElementsReactions(const ParticleKind& ParticleKindObjectForProduct, ParticlesContainer<Particle>& ParticlesInSector, const RealType VectorX, const RealType VectorY, const RealType VectorZ, const SimulationSpaceSectorBounds& SimulationSpaceSectorBoundsObjectParam)
{
    // [VOXEL THREADS 2026-12] FIX: a negative position (product placed from the center of a reactant near the border of the space) is outside of the space,
    // and conversion of a negative floating point value to an unsigned integer is undefined behaviour.
    // Before: return CheckFreeSpaceAndBoundsForListOfVoxels(ParticleKindObjectForProduct.ListOfVoxels, VectorX, VectorY, VectorZ, SimulationSpaceSectorBoundsObjectParam);
    if (VectorX < 0 || VectorY < 0 || VectorZ < 0)
        return false;

    return CheckFreeSpaceAndBoundsForListOfVoxels(ParticleKindObjectForProduct.ListOfVoxels, static_cast<UnsignedInt>(VectorX), static_cast<UnsignedInt>(VectorY), static_cast<UnsignedInt>(VectorZ), SimulationSpaceSectorBoundsObjectParam);
}

bool CellEngineVoxelSimulationSpace::CheckIfSpaceIsEmptyAndIsInBoundsForParticleElementsDiffusion(const ParticleKind& ParticleKindObjectForProduct, ParticlesContainer<Particle>& ParticlesInSector, const RealType VectorX, const RealType VectorY, const RealType VectorZ, const SimulationSpaceSectorBounds& SimulationSpaceSectorBoundsObjectParam)
{
    // [VOXEL THREADS 2026-12] FIX: the same as above for diffusion. Before: return CheckFreeSpaceAndBoundsForListOfVoxels(..., VectorX, VectorY, VectorZ, ...);
    if (VectorX < 0 || VectorY < 0 || VectorZ < 0)
        return false;

    return CheckFreeSpaceAndBoundsForListOfVoxels(ParticleKindObjectForProduct.ListOfVoxels, static_cast<UnsignedInt>(VectorX), static_cast<UnsignedInt>(VectorY), static_cast<UnsignedInt>(VectorZ), SimulationSpaceSectorBoundsObjectParam);
}

template <class T>
void CellEngineVoxelSimulationSpace::CheckParticlesIndexes(ParticlesDetailedContainer<T>& FormerParticlesIndexes, const string& FormerState)
{
    try
    {
        for (UnsignedInt PosX = 0; PosX < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension; PosX++)
            for (UnsignedInt PosY = 0; PosY < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension; PosY++)
                for (UnsignedInt PosZ = 0; PosZ < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension; PosZ++)
                {
                    SimulationSpaceVoxel SimulationSpaceVoxelObject = CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GetSpaceVoxelForOuterClass(PosX, PosY, PosZ);
                    if (SimulationSpaceVoxelObject != GetZeroSimulationSpaceVoxel())
                        if (auto FoundParticleIter = CellEngineDataFileObjectPointer->GetParticleIteratorFromUniqueIdData(SimulationSpaceVoxelObject); FoundParticleIter == CellEngineDataFileObjectPointer->GetParticleEndData())
                            if (auto FormerParticleIter = FormerParticlesIndexes.find(SimulationSpaceVoxelObject); FormerParticleIter != FormerParticlesIndexes.end())
                                LoggersManagerObject.LogInformation(STREAM("Try to draw the particle from not existing index but formerly " << FormerState << " = " << SimulationSpaceVoxelObject));
                            else
                                LoggersManagerObject.LogInformation(STREAM("Try to draw the particle from not existing index but formerly not " << FormerState <<  " = " << SimulationSpaceVoxelObject));
                }
    }
    CATCH("checking particles indexes")
}

template void CellEngineVoxelSimulationSpace::CheckParticlesIndexes(ParticlesDetailedContainer<UniqueIdUInt64Type>& FormerParticlesIndexes, const string& FormerState);
template void CellEngineVoxelSimulationSpace::CheckParticlesIndexes(ParticlesDetailedContainer<Particle>& FormerParticlesIndexes, const string& FormerState);

void CellEngineVoxelSimulationSpace::CheckCancelledParticlesIndexes()
{
    CheckParticlesIndexes<UniqueIdUInt64Type>(CancelledParticlesIndexes, "cancelled");
}

void CellEngineVoxelSimulationSpace::CheckFormerExistedParticlesIndexes()
{
    CheckParticlesIndexes<Particle>(FormerParticlesIndexes, "existed");
}
