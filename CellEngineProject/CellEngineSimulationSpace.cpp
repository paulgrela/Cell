
#include <set>
#include <map>
#include <algorithm>

#include "Combinatorics.h"
#include "CellEngineTypes.h"
#include "CellEngineUseful.h"

#include "CellEngineDataFile.h"
#include "CellEngineSimulationSpace.h"
#include "CellEngineComplexesLocationsOfGenomeLoader.h"
#include "CellEngineChemicalReactionsManager.h"
#include "CellEngineSimulationExecutionMeasureTimeStatisticsData.h"
#include "CellEngineMPIProcess.h"

#ifdef USING_MODULES
import CellEngineColors;
#else
#include "CellEngineColors.h"
#endif

constexpr bool PrintDetailsOfMakingReaction = true;

using namespace std;

template <class T>
static T sqr(T A)
{
    return A * A;
}

template <class T>
static inline void UpdateNeighbourPointsForChosenElement(T UpdateFunction)
{
    try
    {
        for (SignedInt XPos = 0; XPos <= 2; XPos++)
            for (SignedInt YPos = 0; YPos <= 2; YPos++)
                for (SignedInt ZPos = 0; ZPos <= 2; ZPos++)
                    UpdateFunction(XPos, YPos, ZPos);
    }
    CATCH("updating probability of move from electric interaction for selected particle")
}

void CellEngineSimulationSpace::UpdateProbabilityOfMoveFromElectricInteractionForSelectedParticle(const Particle& ParticleObject, ElectricChargeType (*NeighbourPoints)[3][3][3], const double MultiplyElectricChargeFactor)
{
    try
    {
        UpdateNeighbourPointsForChosenElement([&NeighbourPoints](SignedInt X, SignedInt Y, SignedInt Z){ (*NeighbourPoints)[X][Y][Z] = 0; });

        for (const auto& NeighbourParticleUniqueIdObjectToWrite : LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity)
        {
            if (const Particle& NeighbourParticleObject = GetParticleFromUniqueId(NeighbourParticleUniqueIdObjectToWrite); NeighbourParticleObject.ElectricCharge != 0)
            {
                for (SignedInt X = 0; X <= 2; X++)
                    for (SignedInt Y = 0; Y <= 2; Y++)
                        for (SignedInt Z = 0; Z <= 2; Z++)
                            if (X != 1 && Y != 1 && Z != 1)
                                if ((NeighbourParticleObject.Center.X < ParticleObject.Center.X && ParticleObject.Center.X + (X - 1) < ParticleObject.Center.X) ||
                                    (NeighbourParticleObject.Center.Y < ParticleObject.Center.Y && ParticleObject.Center.Y + (Y - 1) < ParticleObject.Center.Y) ||
                                    (NeighbourParticleObject.Center.Z < ParticleObject.Center.Z && ParticleObject.Center.Z + (Z - 1) < ParticleObject.Center.Z) ||
                                    (NeighbourParticleObject.Center.X > ParticleObject.Center.X && ParticleObject.Center.X + (X - 1) > ParticleObject.Center.X) ||
                                    (NeighbourParticleObject.Center.Y > ParticleObject.Center.Y && ParticleObject.Center.Y + (Y - 1) > ParticleObject.Center.Y) ||
                                    (NeighbourParticleObject.Center.Z > ParticleObject.Center.Z && ParticleObject.Center.Z + (Z - 1) > ParticleObject.Center.Z)
                                )
                                {
                                    (*NeighbourPoints)[X][Y][Z] += static_cast<ElectricChargeType>((-1.0 * NeighbourParticleObject.ElectricCharge * ParticleObject.ElectricCharge) * MultiplyElectricChargeFactor / sqr(DistanceOfParticles(ParticleObject, NeighbourParticleObject)));
                                    (*NeighbourPoints)[X][Y][Z] = (*NeighbourPoints)[X][Y][Z] < 0 ? 0 : (*NeighbourPoints)[X][Y][Z];

                                    DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("new value after change from neighbour = " << to_string((*NeighbourPoints)[X][Y][Z]) << " " << to_string(static_cast<ElectricChargeType>(X - 1)) << " "<< to_string(static_cast<ElectricChargeType>(Y - 1)) << " " << to_string(static_cast<ElectricChargeType>(Z - 1))));)
                                }

                DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("ParticleUniqueId of neighbour particle = " << to_string(NeighbourParticleUniqueIdObjectToWrite) << " ParticleKindId = " << to_string(GetParticleFromUniqueId(NeighbourParticleUniqueIdObjectToWrite).ParticleKindId) << " Electric Charge = " << to_string(NeighbourParticleObject.ElectricCharge) << " Electric Charge = " << to_string(ParticleObject.ElectricCharge) << " NUCLEOTIDE = " << ((CellEngineUseful::IsDNAorRNA(GetParticleFromUniqueId(NeighbourParticleUniqueIdObjectToWrite).ParticleKindId) == true) ? CellEngineUseful::GetLetterFromChainIdForDNAorRNA(NeighbourParticleObject.ChainId) : '0') << " GENOME INDEX = " << NeighbourParticleObject.GenomeIndex));)
            }
        }
    }
    CATCH("updating probability of move from electric interaction for selected particle")
}

void CellEngineSimulationSpace::GenerateOneStepOfElectricDiffusionForOneParticle(const TypesOfLookingForParticlesInProximity TypeOfLookingForParticles, const UnsignedInt AdditionalSpaceBoundFactor, const double MultiplyElectricChargeFactor, UniqueIdUInt64Type ParticleUniqueIdParam, ElectricChargeType (*NeighbourPoints)[3][3][3], const UnsignedInt StartXPosParam, const UnsignedInt StartYPosParam, const UnsignedInt StartZPosParam, const UnsignedInt SizeXParam, const UnsignedInt SizeYParam, const UnsignedInt SizeZParam)
{
    try
    {
        if (GetParticleFromUniqueId(ParticleUniqueIdParam).ElectricCharge != 0)
        {
            Particle& ParticleObject = GetParticleFromUniqueId(ParticleUniqueIdParam);

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("ParticleKindId = " << to_string(ParticleObject.ParticleKindId) << " ElectricCharge = " << to_string(ParticleObject.ElectricCharge)));)

            const auto ParticleKindObject = ParticlesKindsManagerObject.GetParticleKind(ParticleObject.ParticleKindId);

            switch (TypeOfLookingForParticles)
            {
                case TypesOfLookingForParticlesInProximity::FromChosenParticleAsCenter : FindParticlesInProximityOfSimulationSpaceForSelectedSpace(false, ParticleObject.Center.X - ParticleKindObject.XSizeDiv2 - AdditionalSpaceBoundFactor, ParticleObject.Center.Y - ParticleKindObject.YSizeDiv2 - AdditionalSpaceBoundFactor, ParticleObject.Center.Z - ParticleKindObject.ZSizeDiv2 - AdditionalSpaceBoundFactor, 2 * ParticleKindObject.XSizeDiv2 + 2 * AdditionalSpaceBoundFactor, 2 * ParticleKindObject.YSizeDiv2 + 2 * AdditionalSpaceBoundFactor, 2 * ParticleKindObject.ZSizeDiv2 + 2 * AdditionalSpaceBoundFactor); break;
                case TypesOfLookingForParticlesInProximity::InChosenSectorOfSimulationSpace : FindParticlesInProximityOfSimulationSpaceForSelectedSpace(false, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam); break;
                default: break;
            }

            UpdateProbabilityOfMoveFromElectricInteractionForSelectedParticle(ParticleObject, NeighbourPoints, MultiplyElectricChargeFactor);

            vector<vector3<SignedInt>> MoveVectors;
            UpdateNeighbourPointsForChosenElement([&MoveVectors](const SignedInt X, const SignedInt Y, const SignedInt Z){ MoveVectors.emplace_back(X - 1, Y - 1, Z - 1); });

            vector<int> DiscreteDistribution;
            DiscreteDistribution.reserve(9);

            UpdateNeighbourPointsForChosenElement([&NeighbourPoints, &DiscreteDistribution](const SignedInt X, const SignedInt Y, const SignedInt Z){ DiscreteDistribution.emplace_back((*NeighbourPoints)[X][Y][Z]); });

            #ifdef SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION
            UnsignedInt NumberOfElement = 0;
            UpdateNeighbourPointsForChosenElement([&NeighbourPoints, &MoveVectors, &NumberOfElement](const SignedInt X, const SignedInt Y, const SignedInt Z){ LoggersManagerObject.LogUnconditional(STREAM("Element[" << NumberOfElement << "] = " << to_string((*NeighbourPoints)[X][Y][Z]) + " for (X,Y,Z) = (" << to_string(MoveVectors[NumberOfElement].X) << "," << to_string(MoveVectors[NumberOfElement].Y) << "," << to_string(MoveVectors[NumberOfElement].Z) << ")")); NumberOfElement++; });
            #endif

            discrete_distribution<int> UniformDiscreteDistributionMoveParticleDirectionObject(DiscreteDistribution.begin(), DiscreteDistribution.end());

            const UnsignedInt RandomMoveVectorIndex = UniformDiscreteDistributionMoveParticleDirectionObject(mt64R);

            if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == false && CellEngineConfigDataObject.NonParallelProcessesExecution == false)
                MoveParticleByVectorIfSpaceIsEmptyAndIsInBounds(ParticleObject, Particles, CellEngineDataFileObjectPointer->CellEngineSimulationSpaceForThreadsObjectsPointer[CurrentParallelTaskPos.PosX][CurrentParallelTaskPos.PosY][CurrentParallelTaskPos.PosZ]->ListOfParticlesToChangeSectors, MoveVectors[RandomMoveVectorIndex].X, MoveVectors[RandomMoveVectorIndex].Y, MoveVectors[RandomMoveVectorIndex].Z, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);
            else
                MoveParticleByVectorIfSpaceIsEmptyAndIsInBounds(ParticleObject, Particles, ListOfParticlesToChangeSectors, MoveVectors[RandomMoveVectorIndex].X, MoveVectors[RandomMoveVectorIndex].Y, MoveVectors[RandomMoveVectorIndex].Z, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);

            DEBUG_LOG_DIFFUSION(LoggersManagerObject.LogUnconditional(STREAM("Random Index = " << to_string(RandomMoveVectorIndex) << " " << to_string(MoveVectors[RandomMoveVectorIndex].X) << " " << to_string(MoveVectors[RandomMoveVectorIndex].Y) << " " << to_string(MoveVectors[RandomMoveVectorIndex].Z) << endl));)
        }
    }
    CATCH("generating one step of electric diffusion for one particle")
}

tuple<IndexesChosenForReactionType, bool> CellEngineSimulationSpace::ChooseParticlesForReactionFromAllParticlesInProximity(const ChemicalReaction& ReactionObject)
{
    const auto start_time1 = chrono::high_resolution_clock::now();

    bool AllAreZero = false;

    IndexesChosenForReactionType ParticlesIndexesChosenForReaction;

    vector<UnsignedInt> ReactantsCounters(ReactionObject.Reactants.size());

    try
    {
        IndexesChosenForReactionType AllParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction;

        for (UnsignedInt ReactantIndex = 0; ReactantIndex < ReactionObject.Reactants.size(); ReactantIndex++)
            ReactantsCounters[ReactantIndex] = ReactionObject.Reactants[ReactantIndex].Counter;

        for (const auto& ParticleObjectIndex : LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity)
        {
            auto& ParticleObjectTestedForReaction = GetParticleFromUniqueId(ParticleObjectIndex);

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("ParticleObjectIndex = " << to_string(ParticleObjectIndex) << " ParticleKindId = " << to_string(ParticleObjectTestedForReaction.ParticleKindId) << " X = " << to_string(ParticleObjectTestedForReaction.Center.X) << " Y = " << to_string(ParticleObjectTestedForReaction.Center.Y) << " Z = " << to_string(ParticleObjectTestedForReaction.Center.Z) << " IsDNAorRNA = " << CellEngineUseful::IsDNAorRNA(ParticleObjectTestedForReaction.ParticleKindId)));)

            UnsignedInt PositionInReactants = 0;

            vector<ParticleKindForChemicalReaction>::const_iterator ReactantIterator;
            if (CellEngineUseful::IsDNAorRNA(ParticleObjectTestedForReaction.ParticleKindId) == false)
                ReactantIterator = ranges::find_if(ReactionObject.Reactants, [this, &ParticleObjectTestedForReaction](const ParticleKindForChemicalReaction& ParticleKindForReactionObjectParam){ return ParticleKindForReactionObjectParam.ParticleKindId == ParticleObjectTestedForReaction.ParticleKindId && CompareFitnessOfParticle(ParticleKindForReactionObjectParam, ParticleObjectTestedForReaction) == true; });
            else
                for (ReactantIterator = ReactionObject.Reactants.cbegin(); ReactantIterator != ReactionObject.Reactants.cend(); ++ReactantIterator)
                {
                    if (ReactantsCounters[PositionInReactants] > 0 && ReactantIterator->ToRemoveInReaction == false)
                        if (CellEngineUseful::IsDNAorRNA(ReactantIterator->ParticleKindId) == true)
                            if (CompareFitnessOfDNASequenceByNucleotidesLoop(ComparisonType::ByVectorLoop, *ReactantIterator, ParticleObjectTestedForReaction) == true)
                            {
                                NucleotidesIndexesChosenForReaction.emplace_back(ParticleObjectIndex, PositionInReactants);
                                break;
                            }

                    PositionInReactants++;
                }

            PositionInReactants = distance(ReactionObject.Reactants.cbegin(), ReactantIterator);

            if (ReactantIterator != ReactionObject.Reactants.cend() && ReactantsCounters[PositionInReactants] > 0 && ReactantIterator->ToRemoveInReaction == true)
                ParticlesIndexesChosenForReaction.emplace_back(ParticleObjectIndex, PositionInReactants);

            if (ReactantIterator != ReactionObject.Reactants.cend() && ReactantsCounters[PositionInReactants] > 0)
            {
                AllParticlesIndexesChosenForReaction.emplace_back(ParticleObjectIndex, PositionInReactants);
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("CHOSEN ParticleObjectIndex = " << to_string(ParticleObjectIndex) <<" ParticleKindId = " << to_string(ParticleObjectTestedForReaction.ParticleKindId) << " X = " << to_string(ParticleObjectTestedForReaction.Center.X) << " Y = " << to_string(ParticleObjectTestedForReaction.Center.Y) << " Z = " << to_string(ParticleObjectTestedForReaction.Center.Z) << endl));)
                ReactantsCounters[PositionInReactants]--;
            }

            AllAreZero = ranges::all_of(ReactantsCounters.cbegin(), ReactantsCounters.cend(), [](const UnsignedInt& Counter){ return Counter == 0; });
            if (AllAreZero == true)
            {
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("ALL ARE ZERO"));)
                break;
            }

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM(""));)
        }

        const auto start_time2 = chrono::high_resolution_clock::now();

        if (ReactionObject.SpecialReactionFunction != nullptr)
            ReactionObject.SpecialReactionFunction(this, AllParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);

        const auto stop_time2 = chrono::high_resolution_clock::now();

        CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForMakingChemicalReactionsSpecialFunctions += chrono::duration(stop_time2 - start_time2);
    }
    CATCH("choosing particles for reaction from all particles in proximity")

    const auto stop_time1 = chrono::high_resolution_clock::now();

    CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForChoosingParticlesForMakingChemicalReactions += chrono::duration(stop_time1 - start_time1);

    if (AllAreZero == true)
    {
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("ALL ARE ZERO AT END = " << to_string(ParticlesIndexesChosenForReaction.size()))));
        return { ParticlesIndexesChosenForReaction, true };
    }
    else
        return { IndexesChosenForReactionType(), false };
}

#if defined(SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION) || defined(SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION)
static void LogParticleData(const UniqueIdUInt64Type ParticleUniqueId, const UnsignedInt CenterIndex, const ListOfAtomsType& Centers, const ParticleKind& ParticleKindObjectForProduct, const vector3_16& ParticleKindElement)
{
    LoggersManagerObject.LogUnconditional(STREAM(endl));
    LoggersManagerObject.LogUnconditional(STREAM("I " << ParticleUniqueId << " " << Centers.size() << " " << CenterIndex << endl));
    // [VOXEL THREADS 2026-12] FIX (ERROR 3 OF 5): Centers[CenterIndex] is printed only if it exists (the function is not called anywhere now).
    // Before: the same line without the condition
    if (CenterIndex < Centers.size())
        LoggersManagerObject.LogUnconditional(STREAM("C " << Centers.size() << " " << CenterIndex << " " << Centers[CenterIndex].X << " " << Centers[CenterIndex].Y << " " << Centers[CenterIndex].Z << endl));
    LoggersManagerObject.LogUnconditional(STREAM("P " << ParticleKindObjectForProduct.XSizeDiv2 << " " << ParticleKindObjectForProduct.YSizeDiv2 << " " << ParticleKindObjectForProduct.ZSizeDiv2 << endl));
    LoggersManagerObject.LogUnconditional(STREAM("K " << ParticleKindElement.X << " " << ParticleKindElement.Y << " " << ParticleKindElement.Z << endl));
}
#endif

// [VOXEL THREADS 2026-12] NEW (refactoring): one product of a cancelled reaction is removed from the simulation space and its unique id is saved as cancelled when the option is set
void CellEngineSimulationSpace::RemoveProductOfCancelledChemicalReaction(const UniqueIdUInt64Type CreatedParticleUniqueId)
{
    RemoveParticle(CreatedParticleUniqueId, true, false, true);

    DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogOnlyToConsoleUnconditional(STREAM("Current Thread = " << CurrentParallelTaskPos.PosX << " " << CurrentParallelTaskPos.PosY << " "  << CurrentParallelTaskPos.PosZ));)

    if (CellEngineConfigDataObject.GatherCancelledParticlesIndexes == true)
    {
        if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == false && CellEngineConfigDataObject.NonParallelProcessesExecution == false)
            CellEngineDataFileObjectPointer->CellEngineSimulationSpaceForThreadsObjectsPointer[CurrentParallelTaskPos.PosX][CurrentParallelTaskPos.PosY][CurrentParallelTaskPos.PosZ]->CancelledParticlesIndexes.insert(pair(CreatedParticleUniqueId, CreatedParticleUniqueId));
        else
            CancelledParticlesIndexes.insert(pair(CreatedParticleUniqueId, CreatedParticleUniqueId));
    }
}

// [VOXEL THREADS 2026-12] NEW (refactoring): the erased reactants of a cancelled reaction are put back into the simulation space, with their voxels and with their links.
// [VOXEL THREADS 2026-12] FIX: the reactants were erased together with their voxels - after putting them back to the container their voxels must be set again,
// otherwise they exist as particles but their place in the voxel space is empty and other particles can move into it.
// Before: for (auto& Particle : ParticlesBackup) AddNewParticle(std::move(Particle));
// [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5 - cancelled reaction restored reactants with old links): the copies put back here still have pointers from the moment of their
// erase - one-sided (RemoveParticle had cut the partners' links) or dangling (a partner erased in the same reaction is now at a new address). All links
// of the restored reactants and of their partners are set again as they were before the reaction.
// Before: nothing (links of the copies were left as they were)
void CellEngineSimulationSpace::RestoreReactantsOfCancelledChemicalReaction(const vector<Particle>& ParticlesBackup)
{
    for (const auto& ParticleBackupObject : ParticlesBackup)
    {
        AddNewParticle(ParticleBackupObject);
        RestoreSpaceForParticle(ParticleBackupObject);
    }

    RestoreLinksOfParticlesAfterCancelledReaction(ParticlesBackup);
}

// [VOXEL THREADS 2026-12] NEW (refactoring): one product of a reaction is created and placed in the simulation space; when there is no free place for it the whole reaction
// is cancelled (then false is returned).
// [VOXEL THREADS 2026-12] FIX (ERROR 3 OF 5 - Centers[CenterIndex] read past the end): in the determined mode the product number CenterIndex is placed at the center of the
// removed reactant number CenterIndex - a reaction with more products than removed reactants (e.g. A -> B + C) read Centers past the end of the vector
// (undefined behaviour: garbage position, cancelled reaction or crash). A product without its reactant is now placed in a random free position in the sector,
// as in the random mode.
// Before: if (CellEngineConfigDataObject.TypeOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles == CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInNewRandomPosition)
bool CellEngineSimulationSpace::AddAndPlaceNewProductParticleOfChemicalReactionOrCancelReaction(const ParticleKindForChemicalReaction& ReactionProduct, const vector<Particle>& ParticlesBackup, vector<UniqueIdUInt64Type>& CreatedParticlesIndexes, const UnsignedInt CenterIndex, const ListOfCentersType& Centers, const chrono::high_resolution_clock::time_point start_time)
{
    DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Product nr = " << to_string(CenterIndex)));)

    const UnsignedInt ParticleUniqueId = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ReactionProduct.ParticleKindId, 1, -1, 1, 0, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor())));

    CreatedParticlesIndexes.emplace_back(ParticleUniqueId);

    auto& ParticleKindObjectForProduct = ParticlesKindsManagerObject.GetParticleKind(ReactionProduct.ParticleKindId);

    if (CellEngineConfigDataObject.TypeOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles == CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInNewRandomPosition || CenterIndex >= Centers.size())
        return PlaceNewProductParticleInSpaceInNewRandomPositionOrCancelReaction(ParticleUniqueId, ParticlesBackup, CreatedParticlesIndexes, CenterIndex, Centers, ParticleKindObjectForProduct, start_time);

    return PlaceNewProductParticleInSpaceDeterminedFromPositionOfFormerReactantParticleOrCancelReaction(ParticleUniqueId, ParticlesBackup, CreatedParticlesIndexes, CenterIndex, Centers, ParticleKindObjectForProduct, start_time);
}

bool CellEngineSimulationSpace::CancelChemicalReaction(const vector<UniqueIdUInt64Type>& CreatedParticlesIndexes, const ListOfCentersType& Centers, const vector<Particle>& ParticlesBackup, const chrono::high_resolution_clock::time_point start_time, const ParticleKind& ParticleKindObjectForProduct, const char PlaceStr)
{
    try
    {
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("CANCELLED REACTION IN BOUNDS " << PlaceStr << " = " << ActualSimulationSpaceSectorBoundsObject.StartXPos << " " << ActualSimulationSpaceSectorBoundsObject.StartYPos << " "  << ActualSimulationSpaceSectorBoundsObject.StartZPos << " " << ActualSimulationSpaceSectorBoundsObject.EndXPos << " " << ActualSimulationSpaceSectorBoundsObject.EndYPos << " " << ActualSimulationSpaceSectorBoundsObject.EndZPos << " " << ParticleKindObjectForProduct.ListOfVoxels.size() << " " << ParticleKindObjectForProduct.ListOfAtoms.size() << " " << ParticleKindObjectForProduct.ParticleKindId));)

        for (const auto& CreatedParticleUniqueId : CreatedParticlesIndexes)
            RemoveProductOfCancelledChemicalReaction(CreatedParticleUniqueId);

        NumberOfCancelledReactions++;
        RemovedParticlesInReactions -= ParticlesBackup.size();
        RestoredParticlesInCancelledReactions += ParticlesBackup.size();

        PlaceStr == 'A' ? NumberOfCancelledAReactions++ : NumberOfCancelledBReactions++;

        RestoreReactantsOfCancelledChemicalReaction(ParticlesBackup);

        const auto stop_time = chrono::high_resolution_clock::now();

        CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForMakingCancelledChemicalReactions += chrono::duration(stop_time - start_time);
    }
    CATCH("cancelling chemical reaction")

    return false;
}

bool CellEngineSimulationSpace::PlaceNewProductParticleInSpaceDeterminedFromPositionOfFormerReactantParticleOrCancelReaction(const UniqueIdUInt64Type ParticleUniqueId, const vector<Particle>& ParticlesBackup, const vector<UniqueIdUInt64Type>& CreatedParticlesIndexes, const UnsignedInt CenterIndex, const ListOfCentersType& Centers, ParticleKind& ParticleKindObjectForProduct, const chrono::high_resolution_clock::time_point start_time)
{
    try
    {
        const vector3_Real32 NewCenter(Centers[CenterIndex].X - ParticleKindObjectForProduct.XSizeDiv2, Centers[CenterIndex].Y - ParticleKindObjectForProduct.YSizeDiv2, Centers[CenterIndex].Z - ParticleKindObjectForProduct.ZSizeDiv2);

        if (CheckIfSpaceIsEmptyAndIsInBoundsForParticleElementsReactions(ParticleKindObjectForProduct, Particles, NewCenter.X, NewCenter.Y, NewCenter.Z, GetBoundsForThreadSector()) == true)
        {
            FillParticleElementsInSpace(ParticleUniqueId, ParticleKindObjectForProduct, NewCenter.X, NewCenter.Y, NewCenter.Z);
            AddedParticlesInReactions++;
        }
        else
            return CancelChemicalReaction(CreatedParticlesIndexes, Centers, ParticlesBackup, start_time, ParticleKindObjectForProduct, 'A');
    }
    CATCH("placing product particle in space in determined position or cancel reaction")

    return true;
}

bool CellEngineSimulationSpace::PlaceNewProductParticleInSpaceInNewRandomPositionOrCancelReaction(const UniqueIdUInt64Type ParticleUniqueId, const vector<Particle>& ParticlesBackup, const vector<UniqueIdUInt64Type>& CreatedParticlesIndexes, const UnsignedInt CenterIndex, const ListOfCentersType& Centers, ParticleKind& ParticleKindObjectForProduct, const chrono::high_resolution_clock::time_point start_time)
{
    try
    {
        uniform_int_distribution<SignedInt> UniformDistributionObjectMoveParticleDirectionX_int64t(ActualSimulationSpaceSectorBoundsObject.StartXPos, ActualSimulationSpaceSectorBoundsObject.EndXPos);
        uniform_int_distribution<SignedInt> UniformDistributionObjectMoveParticleDirectionY_int64t(ActualSimulationSpaceSectorBoundsObject.StartYPos, ActualSimulationSpaceSectorBoundsObject.EndYPos);
        uniform_int_distribution<SignedInt> UniformDistributionObjectMoveParticleDirectionZ_int64t(ActualSimulationSpaceSectorBoundsObject.StartZPos, ActualSimulationSpaceSectorBoundsObject.EndZPos);

        const auto SimulationSpaceSectorBoundsObject = GetBoundsForThreadSector();

        bool FoundFreePlace = false;

        UnsignedInt NumberOfTries = 0;
        while (NumberOfTries < 1000)
        {
            NumberOfTries++;

            const auto RandomVectorX = GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirectionX_int64t);
            const auto RandomVectorY = GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirectionY_int64t);
            const auto RandomVectorZ = GetRandomValue<uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirectionZ_int64t);

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("R1 = (" << RandomVectorX << " " << RandomVectorY << " " << RandomVectorZ << ") (" << SimulationSpaceSectorBoundsObject.StartXPos << "," << SimulationSpaceSectorBoundsObject.EndXPos << ") (" << SimulationSpaceSectorBoundsObject.StartYPos << "," << SimulationSpaceSectorBoundsObject.EndYPos << ") (" << SimulationSpaceSectorBoundsObject.StartZPos << "," << SimulationSpaceSectorBoundsObject.EndZPos << ")"));)

            if (CheckIfSpaceIsEmptyAndIsInBoundsForParticleElementsReactions(ParticleKindObjectForProduct, Particles, RandomVectorX, RandomVectorY, RandomVectorZ, SimulationSpaceSectorBoundsObject) == true)
            {
                #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION_ONLY_FOR_FULL_ATOM_SIMULATION
                LoggersManagerObject.LogUnconditional(STREAM("R2 = (" << RandomVectorX << " " << RandomVectorY << " " << RandomVectorZ << ") (" << SimulationSpaceSectorBoundsObject.StartXPos << "," << SimulationSpaceSectorBoundsObject.EndXPos << ") (" << SimulationSpaceSectorBoundsObject.StartYPos << "," << SimulationSpaceSectorBoundsObject.EndYPos << ") (" << SimulationSpaceSectorBoundsObject.StartZPos << "," << SimulationSpaceSectorBoundsObject.EndZPos << ")"));

                const auto [SectorPosX, SectorPosY, SectorPosZ] = CellEngineUseful::GetSectorPos(RandomVectorX, RandomVectorY, RandomVectorZ);
                if (SectorPosX != CurrentSectorPos.PosX || SectorPosY != CurrentSectorPos.PosY || SectorPosZ != CurrentSectorPos.PosZ)
                    LoggersManagerObject.LogUnconditional(STREAM("ERROR R4" << " Error particle not in proper sector " << " SectorPosX = " << SectorPosX << " SectorPosY = " << SectorPosY << " SectorPosZ = " << SectorPosZ << " SectorPosXS = " << CurrentSectorPos.PosX << " SectorPosYS = " << CurrentSectorPos.PosY << " SectorPosZS = " << CurrentSectorPos.PosZ));
                #endif

                FoundFreePlace = true;

                FillParticleElementsInSpace(ParticleUniqueId, ParticleKindObjectForProduct, RandomVectorX, RandomVectorY, RandomVectorZ);

                #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION_ONLY_FOR_FULL_ATOM_SIMULATION
                auto [SectorPosX1, SectorPosY1, SectorPosZ1] = CellEngineUseful::CheckCenterForSector<Particle>(GetParticleFromUniqueId(ParticleUniqueId), Particles, "CK1");
                if (SectorPosX1 != CurrentSectorPos.PosX || SectorPosY1 != CurrentSectorPos.PosY || SectorPosZ1 != CurrentSectorPos.PosZ)
                    LoggersManagerObject.LogUnconditional(STREAM("ERROR R5" << " Error particle not in proper sector " << " SectorPosX = " << SectorPosX1 << " SectorPosY = " << SectorPosY1 << " SectorPosZ = " << SectorPosZ1 << " SectorPosXS = " << CurrentSectorPos.PosX << " SectorPosYS = " << CurrentSectorPos.PosY << " SectorPosZS = " << CurrentSectorPos.PosZ));

                const auto [SectorPosX11, SectorPosY11, SectorPosZ11] = CellEngineUseful::GetSectorPos(GetParticleFromUniqueId(ParticleUniqueId).Center.X, GetParticleFromUniqueId(ParticleUniqueId).Center.Y, GetParticleFromUniqueId(ParticleUniqueId).Center.Z);

                LoggersManagerObject.LogUnconditional(STREAM("R2 = (" << RandomVectorX << " " << RandomVectorY << " " << RandomVectorZ << ") (" << SimulationSpaceSectorBoundsObject.StartXPos << "," << SimulationSpaceSectorBoundsObject.EndXPos << ") (" << SimulationSpaceSectorBoundsObject.StartYPos << "," << SimulationSpaceSectorBoundsObject.EndYPos << ") (" << SimulationSpaceSectorBoundsObject.StartZPos << "," << SimulationSpaceSectorBoundsObject.EndZPos << ")" << " ListOfAtoms.size() = " << ParticleKindObjectForProduct.ListOfAtoms.size()));
                LoggersManagerObject.LogUnconditional(STREAM("R2A = " << ParticleUniqueId << " " << GetParticleFromUniqueId(ParticleUniqueId).Center.X << " " << GetParticleFromUniqueId(ParticleUniqueId).Center.Y << " " << GetParticleFromUniqueId(ParticleUniqueId).Center.Z << " " << RandomVectorX << " " << RandomVectorY << " " << RandomVectorZ << " " << SimulationSpaceSectorBoundsObject.StartXPos << " " << SimulationSpaceSectorBoundsObject.EndXPos << " " << SimulationSpaceSectorBoundsObject.StartYPos << " " << SimulationSpaceSectorBoundsObject.EndYPos << " " << SimulationSpaceSectorBoundsObject.StartZPos << " " << SimulationSpaceSectorBoundsObject.EndZPos << " ListOfAtoms.size() = " << ParticleKindObjectForProduct.ListOfAtoms.size()));
                LoggersManagerObject.LogUnconditional(STREAM("R2B = " << ParticleUniqueId << " " << SectorPosX << " " << SectorPosY << " " << SectorPosZ << " " << SectorPosX1 << " " << SectorPosY1 << " " << SectorPosZ1 << " " << SectorPosX11 << " " << SectorPosY11 << " " << SectorPosZ11));
                #endif

                break;
            }
        }
        if (FoundFreePlace == false)
            return CancelChemicalReaction(CreatedParticlesIndexes, Centers, ParticlesBackup, start_time, ParticleKindObjectForProduct, 'B');
        else
            AddedParticlesInReactions++;

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM(""));)
    }
    CATCH("placing product particle in space in random position or cancel reaction")

    return true;
}

bool CellEngineSimulationSpace::MakeChemicalReaction(ChemicalReaction& ReactionObject)
{
    const auto start_time = chrono::high_resolution_clock::now();

    try
    {
        auto [ParticlesIndexesChosenForReaction, FoundInProximity] = ChooseParticlesForReactionFromAllParticlesInProximity(ReactionObject);

        if (FoundInProximity == false)
            return false;

        // [TRANSPORT 2026-12] ADDED - a reaction which moves something across the membrane may be restricted to the membrane itself. The test
        // is placed HERE, after the particles have been chosen, and NOT inside GetAllPossibleReactionsFromParticlesInProximity, which stays
        // exactly as it was.
        if (IsReactionOfTransportAllowedAtPositionsOfChosenParticles(ReactionObject, ParticlesIndexesChosenForReaction) == false)
            return false;

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Reaction Step 1 - chosen particles for reaction from all particles in proximity" << endl));)

        ListOfCentersType Centers;
        vector<Particle> ParticlesBackup;
        for (const auto& ParticleUniqueIdChosenForReaction : ParticlesIndexesChosenForReaction | views::keys)
            EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction(ParticleUniqueIdChosenForReaction, Centers, ParticlesBackup);

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Reaction Step 2 - erasing particles chosen for reaction" << endl));)

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Centers size = " << to_string(Centers.size()) << endl));)

        vector<UniqueIdUInt64Type> CreatedParticlesIndexes;

        UnsignedInt CenterIndex = 0;
        for (const auto& ReactionProduct : ReactionObject.Products)
        {
            if (AddAndPlaceNewProductParticleOfChemicalReactionOrCancelReaction(ReactionProduct, ParticlesBackup, CreatedParticlesIndexes, CenterIndex, Centers, start_time) == false)
                return false;

            CenterIndex++;
        }

        NumberOfExecutedReactions++;

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Reaction Step 3 - Reaction finished" << endl));)

        if (SaveReactionsStatisticsBool == true)
            SaveReactionForStatistics(ReactionObject);
    }
    CATCH("making chemical reaction")

    const auto stop_time = chrono::high_resolution_clock::now();

    CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForMakingChemicalReactions += chrono::duration(stop_time - start_time);

    return true;
};

// [READING A MAP MUST NOT WRITE INTO IT 2026-12] CORRECTED - the number of particles of a kind found in the proximity is now READ with find
// and not with the square brackets.
//
// What was wrong. The square brackets of a map do not only read: when the key is not there they INSERT it, with the value zero. This function
// is called from GetAllPossibleReactionsFromParticlesInProximity INSIDE a loop which walks the keys of that very same map. So asking about a
// kind which was not in the proximity ADDED a key to the map which was being walked, and adding to a map while walking it makes the place the
// walk has reached meaningless - the program then reads whatever happens to lie there, which is why it stopped with a segmentation fault.
//
// It was not seen before only because the reactions whose ingredients name kinds that are usually NOT nearby - guanosine triphosphate, the RNA,
// the protein being built - were never associated with any kind of particle, so this function was never asked about such a kind at all. As soon
// as the reactions of transcription and of translation were really associated, it was asked about them in every step.
//
// The answer is exactly the same as before, because the square brackets gave zero for a key which was not there and find now gives zero too.
// The behaviour of GetAllPossibleReactionsFromParticlesInProximity is therefore unchanged; only the writing into the map is gone.
bool CellEngineSimulationSpace::IsChemicalReactionPossible(const ChemicalReaction& ReactionObject)
{
    return ranges::all_of(ReactionObject.Reactants, [this](const ParticleKindForChemicalReaction& ReactionReactant)
    {
        const auto NumberOfParticlesOfKindFoundInProximityIterator = LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity.find(ReactionReactant.ParticleKindId);

        const UnsignedInt NumberOfParticlesOfKindFoundInProximity = NumberOfParticlesOfKindFoundInProximityIterator != LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity.end() ? NumberOfParticlesOfKindFoundInProximityIterator->second : 0;

        return ReactionReactant.Counter <= NumberOfParticlesOfKindFoundInProximity;
    });
}

void CellEngineSimulationSpace::PrepareRandomReaction()
{
    try
    {
        uniform_int_distribution<UnsignedInt> UniformDistributionObjectMainRandomCondition_Uint64t(0, 1);
        if (GetRandomValue<uniform_int_distribution, UnsignedInt>(UniformDistributionObjectMainRandomCondition_Uint64t) == 0)
            return;
    }
    CATCH("preparing random reaction")
}

set<UnsignedInt> CellEngineSimulationSpace::GetAllPossibleReactionsFromParticlesInProximity()
{
    set<UnsignedInt> PossibleReactionsIdNums;

    try
    {
        for (const auto& ParticleKindFoundInProximityObject : LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity | views::keys)
            for (const auto& ReactionIdNum : ParticlesKindsManagerObject.GetParticleKind(ParticleKindFoundInProximityObject).AssociatedChemicalReactions)
                if (auto ReactionIter = ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.find(ReactionIdNum); ReactionIter != ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.end())
                    if (IsChemicalReactionPossible(ChemicalReactionsManagerObject.ChemicalReactions[ReactionIter->second]) == true)
                        PossibleReactionsIdNums.insert(ReactionIdNum);
    }
    CATCH("finding and executing random reaction v3")

    return PossibleReactionsIdNums;
}

void CellEngineSimulationSpace::FindAndExecuteRandomReactionProper(const UnsignedInt MaxNumberOfReactantsParam)
{
    try
    {
        if (set<UnsignedInt> PossibleReactionsIdNums = GetAllPossibleReactionsFromParticlesInProximity(); PossibleReactionsIdNums.empty() == false)
        {
            string ListOfPossibleReactions;
            for (const auto& PossibleReactionsIdNum : PossibleReactionsIdNums)
                ListOfPossibleReactions += to_string(PossibleReactionsIdNum) + ",";

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("ListOfPossibleReactions = " << ListOfPossibleReactions));)

            std::uniform_int_distribution<UnsignedInt> UniformDistributionObjectUint64t(0, PossibleReactionsIdNums.size() - 1);
            const auto ReactionIdNum = *std::next(std::begin(PossibleReactionsIdNums), static_cast<int>(GetRandomValue<uniform_int_distribution, UnsignedInt>(UniformDistributionObjectUint64t)));

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Random ReactionIdNum = " << ReactionIdNum));)

            FindAndExecuteChosenReaction(ReactionIdNum);
        }
        else
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("NONE REACTION FOUND for particles kinds in proximity "));)
        }
    }
    CATCH("finding and executing random reaction v3")
}

void CellEngineSimulationSpace::FindAndExecuteRandomReaction(const UnsignedInt MaxNumberOfReactants)
{
    try
    {
        FindAndExecuteRandomReactionProper(MaxNumberOfReactants);
    }
    CATCH("finding and executing random reaction")
}

bool CellEngineSimulationSpace::FindAndExecuteChosenReaction(const UnsignedInt ReactionId)
{
    try
    {
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("CHOSEN REACTION CHECKING" << endl));)

        if (const auto ReactionIter = ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.find(ReactionId); ReactionIter != ChemicalReactionsManagerObject.ChemicalReactionsPosFromId.end())
        {
            auto& ReactionObject = ChemicalReactionsManagerObject.ChemicalReactions[ReactionIter->second];

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("CHOSEN REACTION CHECKING IN LOOP" << endl));)

            if (const bool IsPossible = IsChemicalReactionPossible(ReactionObject); IsPossible == true)
            {
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("CHOSEN REACTION POSSIBLE" << endl));)

                if (MakeChemicalReaction(ReactionObject) == false)
                {
                    DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Chosen reaction not executed!"));)
                    return false;
                }
                else
                    return true;
            }
            else
            {
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Chosen reaction impossible!"));)
            }
        }
        else
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("Chosen reaction Id not found!"));)
        }
    }
    CATCH("finding and executing chosen reaction")

    return false;
}

void CellEngineSimulationSpace::SaveHistogramOfParticlesStatisticsToFile() const
{
    try
    {
        LoggersManagerObject.LogStatistics(STREAM("SORTED HISTOGRAM OF PARTICLES"));

        for (const auto& [ParticleKindId, Counter1, Counter2, Difference] : ParticlesKindsHistogramComparisons.back())
            if (ParticleKindId != 0)
                LoggersManagerObject.LogStatistics(STREAM("PARTICLE KIND = " << ParticleKindId << " NAME = " << ParticlesKindsManagerObject.GetParticleKind(ParticleKindId).IdStr << " DIFFERENCE = " << Difference << " " << Counter1 << " " << Counter2 << endl));
    }
    CATCH("saving histograms of particles statistics to file")
}

void CellEngineSimulationSpace::SaveNumberOfParticlesStatisticsToFile()
{
    try
    {
        LoggersManagerObject.LogStatistics(STREAM("THREAD = " << CurrentParallelTaskIndex << " X = " << CellEngineConfigDataObject.NumberOfParticlesSectorsInX << " Y = " << CellEngineConfigDataObject.NumberOfParticlesSectorsInY << " Z = " << CellEngineConfigDataObject.NumberOfParticlesSectorsInZ));

        GetNumberOfParticlesFromParticleKind(ParticlesKindsManagerObject.GetParticleKindFromStrId("M_glc__D_e")->ParticleKindId);

        int CounterOfParticles = 0;
        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
            if (ParticleObject.first != 0)
                if (auto IPK = ParticlesKindsManagerObject.ParticlesKinds.find(ParticleObject.second.ParticleKindId); IPK != ParticlesKindsManagerObject.ParticlesKinds.end() && IPK->second.IdStr == "M_glc__D_e")
                    CounterOfParticles++;

        LoggersManagerObject.LogStatistics(STREAM("Particle Name = " << "D-Glucose" << " Number of Particles = " << CounterOfParticles));
    }
    CATCH("saving number of particles statistics to file")
}

#ifdef SHORTER_CODE
void CellEngineSimulationSpace::SaveReactionsStatisticsToFile() const
{
    try
    {
        LoggersManagerObject.LogStatistics(STREAM("NUMBER OF REACTIONS = " << SavedReactionsMap[SimulationStepNumber - 1].size() << " " << MPIProcessDataObject.CurrentMPIProcessIndex));

        for (const auto& [ReactionDataFirst, ReactionDataSecond] : SavedReactionsMap[SimulationStepNumber - 1])
        {
            LoggersManagerObject.LogStatistics(STREAM("REACTION ID = " << ReactionDataFirst << " REACTION NAME = " << ChemicalReactionsManagerObject.GetReactionFromNumId(ReactionDataFirst).ChemicalReactionName << " REACTION ID_STR = #" << ChemicalReactionsManagerObject.GetReactionFromNumId(ReactionDataFirst).ChemicalReactionIdStr << "# REACTION COUNTER = " << ReactionDataSecond.Counter));
            LoggersManagerObject.LogStatistics(STREAM("REACTANTS_STR = " << ChemicalReactionsManagerObject.GetReactionFromNumId(ReactionDataFirst).ReactantsStr));
            LoggersManagerObject.LogStatistics(STREAM("PRODUCTS = " << ChemicalReactionsManager::GetStringOfSortedParticlesDataNames(ChemicalReactionsManagerObject.GetReactionFromNumId(ReactionDataFirst).Products) << endl));
        }
    }
    CATCH("saving reactions statistics to file")
}
#else
void CellEngineSimulationSpace::SaveReactionsStatisticsToFileExtended() const
{
    try
    {
        for (const auto& ReactionData : SavedReactionsMap[SimulationStepNumber - 1])
        {
            LoggersManagerObject.LogStatistics(STREAM("REACTION ID = " << ReactionData.second.ChemicalReactionId << " REACTION NAME = " << ChemicalReactionsManagerObject.GetReactionFromNumId(ReactionData.second.ChemicalReactionId).ChemicalReactionName << " REACTION ID_STR = #" << ChemicalReactionsManagerObject.GetReactionFromNumId(ReactionData.second.ChemicalReactionId).ChemicalReactionIdStr << "# REACTION COUNTER = " << ReactionData.second.Counter));
            LoggersManagerObject.LogStatistics(STREAM("REACTANTS_STR = " << ChemicalReactionsManagerObject.GetReactionFromNumId(ReactionData.second.ChemicalReactionId).ReactantsStr << endl));
        }
    }
    CATCH("saving reactions statistics to file extended")
}
#endif

void CellEngineSimulationSpace::SetMakeSimulationStepNumberZero()
{
    MakeSimulationStepNumberZeroForStatistics();
    IncSimulationStepNumberForStatistics();
    GenerateNewEmptyElementsForContainersForStatistics();
}

void CellEngineSimulationSpace::SetIncSimulationStepNumber()
{
    IncSimulationStepNumberForStatistics();
    GenerateNewEmptyElementsForContainersForStatistics();
}

void CellEngineSimulationSpace::SaveParticlesStatisticsOnce()
{
    SaveParticlesStatistics();
}

// [TRANSPORT 2026-12] NEW - true when this reaction is allowed to happen where its particles stand. Everything but a transport reaction is
// always allowed, and so is every reaction when the mode is AnywhereOnBoundary, so the cost in that case is one comparison of an enum.
// With OnlyAtMembraneOfCell a transport reaction needs at least one of its particles inside the shells of the membrane, which is where a
// channel complex sits - the reactions file names no transporter protein, so the position of the participants is what can be tested.
bool CellEngineSimulationSpace::IsReactionOfTransportAllowedAtPositionsOfChosenParticles(const ChemicalReaction& ReactionObject, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction)
{
    if (ReactionObject.IsTransportThroughMembrane == false || CellEngineConfigDataObject.TypeOfTransportThroughMembrane == CellEngineConfigData::TypesOfTransportThroughMembrane::AnywhereOnBoundary)
        return true;

    // the strictest mode: at least one of the chosen particles must BE a complex which crosses the bilayer, so the substrate really goes
    // through a channel. The 124 transport reactions of the model name no transporter, so this is tested on the particles themselves.
    if (CellEngineConfigDataObject.TypeOfTransportThroughMembrane == CellEngineConfigData::TypesOfTransportThroughMembrane::OnlyThroughComplexCrossingMembrane)
    {
        for (const auto& [ParticleUniqueId, NumberOfParticlesOfReactant] : ParticlesIndexesChosenForReaction)
            if (ComplexesLocationsOfGenomeLoaderObject.IsParticleKindCrossingMembrane(GetParticleFromUniqueId(ParticleUniqueId).ParticleKindId) == true)
                return true;

        return false;
    }

    UnsignedInt RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer;
    CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetRadiiOfShellsOfMembraneInVoxels(RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer);

    const double CentreOfSpaceInVoxels = 0.5 * static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
    const double SquareOfRadiusOfStart = static_cast<double>(RadiusOfStartOfBilayer) * static_cast<double>(RadiusOfStartOfBilayer);
    const double SquareOfRadiusOfEnd = static_cast<double>(RadiusOfEndOfPeripheralLayer) * static_cast<double>(RadiusOfEndOfPeripheralLayer);

    for (const auto& [ParticleUniqueId, NumberOfParticlesOfReactant] : ParticlesIndexesChosenForReaction)
    {
        {
            const Particle& ParticleObject = GetParticleFromUniqueId(ParticleUniqueId);

            const double DistanceX = static_cast<double>(ParticleObject.Center.X) - CentreOfSpaceInVoxels;
            const double DistanceY = static_cast<double>(ParticleObject.Center.Y) - CentreOfSpaceInVoxels;
            const double DistanceZ = static_cast<double>(ParticleObject.Center.Z) - CentreOfSpaceInVoxels;

            const double SquareOfDistance = DistanceX * DistanceX + DistanceY * DistanceY + DistanceZ * DistanceZ;

            if (SquareOfDistance >= SquareOfRadiusOfStart && SquareOfDistance <= SquareOfRadiusOfEnd)
                return true;
        }
    }

    return false;
}
