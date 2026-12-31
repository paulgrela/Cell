
#include "CellEngineUseful.h"
#include "CellEngineDataFile.h"
#include "CellEngineConstants.h"
#include "CellEngineParticle.h"
#include "CellEngineAminoAcids.h"
#include "CellEngineNucleicAcidsComplexOperations.h"

#define UNPAREN(...) __VA_ARGS__

#define SimulationSpaceDataForThreads CellEngineDataFileObjectPointer->CellEngineSimulationSpaceForThreadsObjectsPointer[CurrentParallelTaskPos.PosX][CurrentParallelTaskPos.PosY][CurrentParallelTaskPos.PosZ]

void CellEngineNucleicAcidsComplexOperations::Move2ParticlesNearOtherParticleIfSpaceIsEmptyOrNearSpace(vector<ParticleToBeMovedFromOneSectorToAnotherSector>& ListOfParticlesToChangeSectors, Particle &ParticleObject1, const Particle &NewPositionParticleObject1, const RealType AddX1, const RealType AddY1, const RealType AddZ1, Particle &ParticleObject2, const Particle &NewPositionParticleObject2, const RealType AddX2, const RealType AddY2, const RealType AddZ2)
{
    try
    {
        MoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ListOfParticlesToChangeSectors, ParticleObject1, NewPositionParticleObject1, AddX1, AddY1, AddZ1);
        MoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ListOfParticlesToChangeSectors, ParticleObject2, NewPositionParticleObject2, AddX2, AddY2, AddZ2);
    }
    CATCH("")
}

void CellEngineNucleicAcidsComplexOperations::SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(Particle &ParticleObject1, const Particle &NewPositionParticleObject1, const RealType AddX1, const RealType AddY1, const RealType AddZ1, Particle &ParticleObject2, const Particle &NewPositionParticleObject2, const RealType AddX2, const RealType AddY2, const RealType AddZ2)
{
    try
    {
        if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == false && CellEngineConfigDataObject.NonParallelProcessesExecution == false)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("MOVE 1"));)
            Move2ParticlesNearOtherParticleIfSpaceIsEmptyOrNearSpace(SimulationSpaceDataForThreads->ListOfParticlesToChangeSectors, ParticleObject1, NewPositionParticleObject1, AddX1, AddY1, AddZ1, ParticleObject2, NewPositionParticleObject2, AddX2, AddY2, AddZ2);
        }
        else
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("MOVE 2"));)
            Move2ParticlesNearOtherParticleIfSpaceIsEmptyOrNearSpace(ListOfParticlesToChangeSectors, ParticleObject1, NewPositionParticleObject1, AddX1, AddY1, AddZ1, ParticleObject2, NewPositionParticleObject2, AddX2, AddY2, AddZ2);
        }
    }
    CATCH("")
}

bool CheckIfThisIsPromoter(const UnsignedInt Box10Position)
{
    return ParticlesKindsManagerObject.Promoters.contains(Box10Position);
}

// [PROTEIN CREATED AT START OF TRANSLATION 2026-12] NEW - creates the particle of the protein which is being built in a FREE place next to the
// ribosome.
//
// A ribosome fills many voxels, so the voxel of its own centre is taken by the ribosome itself and the new particle cannot be put there. The
// places are therefore tried outwards from the centre, ring after ring, and the first free one is taken. The creating itself is done by the
// virtual method which the space answers, and that method gives back zero when the place is taken, lies outside the space, or lies outside the
// region which this worker thread is allowed to write - so no place has to be tested here twice.
UniqueIdUInt64Type CellEngineNucleicAcidsComplexOperations::CreateParticleOfProteinBeingBuiltNearParticleOfRibosome(const Particle& ParticleOfRibosome)
{
    try
    {
        // [THE PLACE WHERE THE PROTEIN IS BORN 2026-12] CORRECTED.
        //
        // WHAT WAS WRONG. The distances tried from the centre of the ribosome were written here as fixed numbers, the largest of them 14 voxels.
        // In the cell as it is really generated, at the finest scale, one ribosome fills about 33400 voxels, which makes the half of it close to
        // 20 voxels wide. So every single place which was tried - all seven distances in all six directions - lay INSIDE THE BODY OF THE RIBOSOME
        // ITSELF, where the voxel is already taken by the ribosome and nothing else can be put. The particle of the protein could therefore never
        // be created, the start of the translation always gave back a refusal, and not one protein was ever begun in the whole cell. In the small
        // separated test the ribosome is only a few voxels wide, so the distance of 6 voxels fell outside it and everything worked there, which is
        // why the fault showed itself only in the whole cell.
        //
        // WHAT IS DONE NOW. The half-width of THIS ribosome is worked out from the number of voxels it really fills, and the search begins one
        // voxel BEYOND ITS SURFACE and walks outwards. The places tried are therefore always outside the ribosome, whatever its size, at the
        // finest scale and at the coarsest alike.
        const UnsignedInt RadiusInVoxelsOfTheRibosome = CellEngineUseful::GetRadiusInVoxelsOfParticleFromNumberOfItsVoxels(ParticleOfRibosome.ListOfVoxels.size());

        for (UnsignedInt DistanceBeyondTheSurface = 1; DistanceBeyondTheSurface <= CellEngineConfigDataObject.NumberOfVoxelsBeyondTheSurfaceOfRibosomeToLookForPlaceForProtein; DistanceBeyondTheSurface++)
            if (const UniqueIdUInt64Type UniqueIdOfParticleOfProteinBeingBuilt = TryToCreateParticleOfProteinBeingBuiltAtChosenDistanceFromRibosome(ParticleOfRibosome, static_cast<SignedInt>(RadiusInVoxelsOfTheRibosome + DistanceBeyondTheSurface)); UniqueIdOfParticleOfProteinBeingBuilt != 0)
                return UniqueIdOfParticleOfProteinBeingBuilt;
    }
    CATCH("creating particle of protein being built near particle of ribosome")

    return 0;
}

// [THE PLACE WHERE THE PROTEIN IS BORN 2026-12] NEW - tries to create the particle of the protein being built at ONE chosen distance from the
// centre of the ribosome, in each of the directions in turn: first the six straight directions along the axes, then the eight corner directions,
// which are tried because in a crowded cell all six straight ones can easily be taken by neighbours. Gives back the unique number of the particle
// which was created, or zero when no free place was found at this distance.
UniqueIdUInt64Type CellEngineNucleicAcidsComplexOperations::TryToCreateParticleOfProteinBeingBuiltAtChosenDistanceFromRibosome(const Particle& ParticleOfRibosome, const SignedInt DistanceFromCenterOfRibosome)
{
    constexpr SignedInt DirectionsToTry[][3] =
    {
        { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 },
        { 1, 1, 1 }, { 1, 1, -1 }, { 1, -1, 1 }, { 1, -1, -1 }, { -1, 1, 1 }, { -1, 1, -1 }, { -1, -1, 1 }, { -1, -1, -1 }
    };

    for (const auto& DirectionToTry : DirectionsToTry)
    {
        // for a corner direction the step along each axis is made shorter, so that the place really lies at the chosen distance from the centre
        // and not at a distance longer by the square root of three
        const bool ThisIsACornerDirection = DirectionToTry[0] != 0 && DirectionToTry[1] != 0 && DirectionToTry[2] != 0;
        const SignedInt StepAlongEachAxis = ThisIsACornerDirection ? std::max<SignedInt>(1, static_cast<SignedInt>(std::lround(static_cast<double>(DistanceFromCenterOfRibosome) / std::numbers::sqrt3))) : DistanceFromCenterOfRibosome;

        const vector3_Real32 CenterOfParticleOfProteinBeingBuilt
        {
            ParticleOfRibosome.Center.X + static_cast<RealType>(DirectionToTry[0] * StepAlongEachAxis),
            ParticleOfRibosome.Center.Y + static_cast<RealType>(DirectionToTry[1] * StepAlongEachAxis),
            ParticleOfRibosome.Center.Z + static_cast<RealType>(DirectionToTry[2] * StepAlongEachAxis)
        };

        if (CenterOfParticleOfProteinBeingBuilt.X < 0 || CenterOfParticleOfProteinBeingBuilt.Y < 0 || CenterOfParticleOfProteinBeingBuilt.Z < 0)
            continue;

        if (const UniqueIdUInt64Type UniqueIdOfParticleOfProteinBeingBuilt = AddNewSingleParticleOfChosenKindAtChosenCenterInSimulationSpace(CellEngineConfigDataObject.ProteinInBuildingProcessIdentifier, CenterOfParticleOfProteinBeingBuilt); UniqueIdOfParticleOfProteinBeingBuilt != 0)
            return UniqueIdOfParticleOfProteinBeingBuilt;
    }

    return 0;
}

// [PROTEASE 2026-12] NEW - creates one free particle of the amino acid which these three letters stand for, in a free place beside the given
// particle. Gives back its unique number, or zero when the three letters name no amino acid, the kind is not registered, or no free place was
// found next to the particle.
UniqueIdUInt64Type CellEngineNucleicAcidsComplexOperations::CreateParticleOfAminoAcidForCodonNearParticle(const std::string& CodonOfAminoAcid, const Particle& ParticleToPutItBeside)
{
    try
    {
        if (CodonOfAminoAcid.length() != 3)
            return 0;

        const CellEngineAminoAcid* const AminoAcidForThisCodon = CellEngineAminoAcidsManagerObject.GetAminoAcidForCodon(CodonOfAminoAcid);

        if (AminoAcidForThisCodon == nullptr)
            return 0;

        const UniqueIdUInt32Type ParticleKindIdOfAminoAcid = AminoAcidForThisCodon->ParticleKindId;

        if (ParticleKindIdOfAminoAcid == 0 || ParticlesKindsManagerObject.ParticlesKinds.contains(ParticleKindIdOfAminoAcid) == false)
            return 0;

        constexpr SignedInt DistancesToTry[] = { 2, 3, 4, 5, 6, 1 };
        constexpr SignedInt DirectionsToTry[][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };

        for (const SignedInt DistanceToTry : DistancesToTry)
            for (const auto& DirectionToTry : DirectionsToTry)
            {
                const vector3_Real32 CenterOfParticleOfAminoAcid
                {
                    ParticleToPutItBeside.Center.X + static_cast<RealType>(DirectionToTry[0] * DistanceToTry),
                    ParticleToPutItBeside.Center.Y + static_cast<RealType>(DirectionToTry[1] * DistanceToTry),
                    ParticleToPutItBeside.Center.Z + static_cast<RealType>(DirectionToTry[2] * DistanceToTry)
                };

                if (CenterOfParticleOfAminoAcid.X < 0 || CenterOfParticleOfAminoAcid.Y < 0 || CenterOfParticleOfAminoAcid.Z < 0)
                    continue;

                if (const UniqueIdUInt64Type UniqueIdOfParticleOfAminoAcid = AddNewSingleParticleOfChosenKindAtChosenCenterInSimulationSpace(ParticleKindIdOfAminoAcid, CenterOfParticleOfAminoAcid); UniqueIdOfParticleOfAminoAcid != 0)
                    return UniqueIdOfParticleOfAminoAcid;
            }
    }
    CATCH("creating particle of amino acid for codon near particle")

    return 0;
}

// [PROTEASE 2026-12] NEW - THE PROTEASE TAKES HOLD OF A PROTEIN.
//
// This is the beginning of breaking a protein down, and it is built in the same shape as the beginning of a translation: the protease finds a
// protein standing near it and writes down ONE link to it. From that moment the protease remembers WHICH protein it is holding, by that
// protein's unique number, so the protein may drift anywhere afterwards and will still be found again.
//
// Nothing of the protein is eaten here. The eating is done by the reaction which continues, one amino acid for each time it fires.
bool CellEngineNucleicAcidsComplexOperations::ProteaseDigestionStartSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        if (ParticlesIndexesChosenForReaction.empty() == true)
            return false;

        auto& ParticleOfProtease = GetParticleFromUniqueId(ParticlesIndexesChosenForReaction[0].first);

        // a protease which is already holding something does not take hold of anything else
        if (ParticleOfProtease.GetNumberOfLinkedParticles() != 0)
            return false;

        // which protein near the protease still has letters left in it? A protein with nothing written in it has nothing to eat.
        Particle* ParticleOfProteinToDigest = nullptr;

        for (const auto& ParticleChosenForReaction : ParticlesIndexesChosenForReaction)
        {
            Particle* const ParticleFound = FindParticleFromUniqueId(ParticleChosenForReaction.first);

            if (ParticleFound == nullptr || ParticleFound->ParticleUniqueId == ParticleOfProtease.ParticleUniqueId)
                continue;

            if (ParticleFound->ParticleKindId == CellEngineConfigDataObject.ProteinInBuildingProcessIdentifier && ParticleFound->SequenceStr.length() >= 3 && ParticleFound->GetNumberOfLinkedParticles() == 0)
            {
                ParticleOfProteinToDigest = ParticleFound;

                break;
            }
        }

        if (ParticleOfProteinToDigest == nullptr)
            return false;

        ParticleOfProtease.AddNewLinkToParticle(ParticleOfProteinToDigest);

        SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(*ParticleOfProteinToDigest, ParticleOfProtease, 2, 2, 1, *ParticleOfProteinToDigest, ParticleOfProtease, 2, 2, 1);

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("DIGESTION STARTED - protease " << ParticleOfProtease.ParticleUniqueId << " took hold of the protein " << ParticleOfProteinToDigest->ParticleUniqueId << " which reads '" << ParticleOfProteinToDigest->SequenceStr << "'"));)

        return true;
    }
    CATCH("protease digestion start special reaction function")

    return false;
}

// [PROTEASE 2026-12] NEW - THE PROTEASE EATS ONE AMINO ACID OF THE PROTEIN IT IS HOLDING.
//
// Each time this fires, exactly one amino acid is taken off the FRONT of the protein:
//   1. the protein is found again by the unique number written in the link, never by an address, so it cannot be lost,
//   2. the first three letters are read - three letters are one amino acid,
//   3. one free particle of that amino acid is created beside the protease,
//   4. those three letters are taken away from the protein,
//   5. when no letters are left the protease lets go and the empty protein is taken out of the space.
bool CellEngineNucleicAcidsComplexOperations::ProteaseDigestionContinueSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        if (ParticlesIndexesChosenForReaction.empty() == true)
            return false;

        auto& ParticleOfProtease = GetParticleFromUniqueId(ParticlesIndexesChosenForReaction[0].first);

        if (ParticleOfProtease.GetNumberOfLinkedParticles() < 1)
            return false;

        Particle* const ParticleOfProteinBeingDigested = GetParticleLinkedToParticleByUniqueIdOfLink(ParticleOfProtease, 0);

        if (ParticleOfProteinBeingDigested == nullptr)
        {
            // the protein is not there any longer - somebody else removed it - so the protease lets go and is free again
            ParticleOfProtease.ClearAllLinksToParticles();

            return false;
        }

        if (ParticleOfProteinBeingDigested->SequenceStr.length() < 3)
        {
            ParticleOfProtease.ClearAllLinksToParticles();

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("DIGESTION FINISHED - nothing left of the protein " << ParticleOfProteinBeingDigested->ParticleUniqueId));)

            return false;
        }

        const std::string CodonOfAminoAcidToTakeOff = ParticleOfProteinBeingDigested->SequenceStr.substr(0, 3);

        const UniqueIdUInt64Type UniqueIdOfParticleOfAminoAcid = CreateParticleOfAminoAcidForCodonNearParticle(CodonOfAminoAcidToTakeOff, ParticleOfProtease);

        if (UniqueIdOfParticleOfAminoAcid == 0)
            return false;

        ParticleOfProteinBeingDigested->SequenceStr.erase(0, 3);

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("DIGESTION - amino acid of the codon " << CodonOfAminoAcidToTakeOff << " set free as particle " << UniqueIdOfParticleOfAminoAcid << ", the protein now reads '" << ParticleOfProteinBeingDigested->SequenceStr << "'"));)

        if (ParticleOfProteinBeingDigested->SequenceStr.length() < 3)
            ParticleOfProtease.ClearAllLinksToParticles();

        return true;
    }
    CATCH("protease digestion continue special reaction function")

    return false;
}

// [LINKS BY UNIQUE NUMBER 2026-12] NEW
Particle* CellEngineNucleicAcidsComplexOperations::GetParticleLinkedToParticleByUniqueIdOfLink(const Particle& ParticleObject, const UnsignedInt PositionOfLink)
{
    const UniqueIdUInt64Type UniqueIdOfLinkedParticle = ParticleObject.GetUniqueIdOfLinkedParticle(PositionOfLink);

    if (UniqueIdOfLinkedParticle == 0)
        return nullptr;

    return FindParticleForReactionWithLinks(UniqueIdOfLinkedParticle);
}

bool CellEngineNucleicAcidsComplexOperations::CutDNAInChosenPlace(const bool BothStrandsBool, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        if (NucleotidesIndexesChosenForReaction.size() == 1)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("CUT inside 1"));)

            const auto NucleotidePtr1 = get<0>(GetNucleotidesSequence(&Particle::Next, ReactionObject.Reactants[NucleotidesIndexesChosenForReaction[0].second].SequenceStr.length() + ReactionObject.AdditionalParameter1, GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[0].first), false, false, [](const Particle*){ return true; }));

            if (NucleotidePtr1 != nullptr && NucleotidePtr1->Prev != nullptr)
            {
                CutDNANext(NucleotidePtr1->Prev);

                if (BothStrandsBool == true)
                {
                    const auto NucleotidePtr2 = get<0>(GetNucleotidesSequence(&Particle::Next, ReactionObject.Reactants[NucleotidesIndexesChosenForReaction[0].second].SequenceStr.length() + ReactionObject.AdditionalParameter2, *GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[0].first).PairedNucleotidePtr, false, false, [](const Particle*){ return true; }));
                    if (NucleotidePtr2 != nullptr && NucleotidePtr2->Prev != nullptr)
                    {
                        CutDNANext(NucleotidePtr2->Prev);

                        SeparateDNAStrands(&Particle::Next, ReactionObject.AdditionalParameter1 < ReactionObject.AdditionalParameter2 ? NucleotidePtr1 : NucleotidePtr2, abs(static_cast<SignedInt>(ReactionObject.AdditionalParameter2) - static_cast<SignedInt>(ReactionObject.AdditionalParameter1)));
                    }
                }
            }

            return true;
        }
    }
    CATCH("cutting dna in chosen place in special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::CutDNASingleStrandInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return CutDNAInChosenPlace(false, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::CutDNABothStrandsInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return CutDNAInChosenPlace(true, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::LinkDNAInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        if (NucleotidesIndexesChosenForReaction.size() == 2)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("LINK 1 inside 1"));)

            Particle* NucleotideObjectForReactionPtr1 = &GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[0].first);
            Particle* NucleotideObjectForReactionPtr2 = get<0>(GetNucleotidesSequence(&Particle::Next, ReactionObject.Reactants[NucleotidesIndexesChosenForReaction[1].second].SequenceStr.length() - 1, GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[1].first), false, false, [](const Particle*){ return true; }));

            Particle* NucleotideObjectForReactionPtr1Inv = &GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[1].first);
            Particle* NucleotideObjectForReactionPtr2Inv = get<0>(GetNucleotidesSequence(&Particle::Next, ReactionObject.Reactants[NucleotidesIndexesChosenForReaction[0].second].SequenceStr.length() - 1, GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[0].first), false, false, [](const Particle*){ return true; }));

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 1 GENOME INDEX = " << NucleotideObjectForReactionPtr1->GenomeIndex));)
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 2 GENOME INDEX = " << NucleotideObjectForReactionPtr2->GenomeIndex));)
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 1INV GENOME INDEX = " << NucleotideObjectForReactionPtr1Inv->GenomeIndex));)
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 2INV GENOME INDEX = " << NucleotideObjectForReactionPtr2Inv->GenomeIndex));)

            if (NucleotideObjectForReactionPtr1->Prev == nullptr && NucleotideObjectForReactionPtr2->Next == nullptr)
                LinkDNA(NucleotideObjectForReactionPtr1, NucleotideObjectForReactionPtr2);
            else
            if (NucleotideObjectForReactionPtr2Inv->Prev == nullptr && NucleotideObjectForReactionPtr1Inv->Next == nullptr)
                LinkDNA(NucleotideObjectForReactionPtr2, NucleotideObjectForReactionPtr1);
            else
            if (NucleotideObjectForReactionPtr2Inv->Next == nullptr && NucleotideObjectForReactionPtr1Inv->Prev == nullptr)
                LinkDNA(NucleotideObjectForReactionPtr1Inv, NucleotideObjectForReactionPtr2Inv);

            return true;
        }
    }
    CATCH("linking dna in chosen place in special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::LinkDNAInAnyPlace(const bool BothStrandsBool, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        if (LocalThreadParticlesInProximityObject.NucleotidesWithFreePrevEndingsFoundInProximity.empty() == false && LocalThreadParticlesInProximityObject.NucleotidesWithFreeNextEndingsFoundInProximity.empty() == false)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("LINK 1 or 2 ANY inside 1"));)

            if (DistanceOfParticles(GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.NucleotidesWithFreePrevEndingsFoundInProximity[0]), GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.NucleotidesWithFreeNextEndingsFoundInProximity[0])) <= 2.0)
            {
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("LINK 1 or 2 ANY CLOSE ENOUGH"));)

                LinkDNA(&GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.NucleotidesWithFreePrevEndingsFoundInProximity[0]), &GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.NucleotidesWithFreeNextEndingsFoundInProximity[0]));

                if (BothStrandsBool == true)
                    LinkDNA(GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.NucleotidesWithFreePrevEndingsFoundInProximity[0]).PairedNucleotidePtr, GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.NucleotidesWithFreeNextEndingsFoundInProximity[0]).PairedNucleotidePtr);
            }
        }
        else
            return true;
    }
    CATCH("linking dna in chosen place in special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::LinkDNASingleStrandInAnyPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return LinkDNAInAnyPlace(false, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::LinkDNABothStrandsInAnyPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return LinkDNAInAnyPlace(true, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::CutDNACrisperInChosenPlace(const bool BothStrandsBool, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        if (NucleotidesIndexesChosenForReaction.size() == 1)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("CUT CRISPER inside 1"));)

            Particle* FirstStrand = get<0>(GetNucleotidesSequence(&Particle::Next, ReactionObject.AdditionalParameter1, GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[0].first), false, false, [](const Particle*){ return true; }))->Prev;

            if (FirstStrand != nullptr && FirstStrand->Prev != nullptr)
            {
                FirstStrand = FirstStrand->Prev;
                CutDNANext(FirstStrand);
                if (BothStrandsBool == true)
                    CutDNANext(FirstStrand->PairedNucleotidePtr);
            }
        }
        else
            return true;
    }
    CATCH("cutting dna crisper in chosen place in special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::CutDNASingleStrandCrisperInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return CutDNACrisperInChosenPlace(false, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::CutDNABothStrandsCrisperInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return CutDNACrisperInChosenPlace(true, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::LinkDNALigaseInAnyPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        if (LocalThreadParticlesInProximityObject.NucleotidesWithFreePrevEndingsFoundInProximity.empty() == false && LocalThreadParticlesInProximityObject.NucleotidesWithFreeNextEndingsFoundInProximity.empty() == false)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("LINK 2 ANY COMPATIBLE inside 1"));)

            if (DistanceOfParticles(GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[0]), GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity[0])) <= 2.0 && (DistanceOfParticles(GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[1]), GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity[1])) <= 2.0))
            {
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("LINK 2 ANY COMPATIBLE CLOSE ENOUGH - " << to_string(GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[0]).GenomeIndex) << " " << to_string(GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity[0]).GenomeIndex) << " " << to_string(GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[1]).GenomeIndex) << " " << to_string(GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity[1]).GenomeIndex) << " "));)

                LinkDNA(&GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[0]), &GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity[0]));
                LinkDNA(&GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[1]), &GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity[1]));

                if (GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[0]).GenomeIndex < GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[1]).GenomeIndex)
                    JoinDNAStrands(&Particle::Prev, GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[1]).Prev, GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity[1]).PairedNucleotidePtr->Prev);
                else
                    JoinDNAStrands(&Particle::Next, GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity[1]).Next, GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity[1]).PairedNucleotidePtr->Next);
            }
        }
        else
            return true;
    }
    CATCH("linking dna ligase in any place in special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::LinkDNALigaseInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("LINK 2 REACTION 60"));)

        #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
        LoggersManagerObject.Log(STREAM("NucleotidesIndexesChosenForReaction SIZE = " << NucleotidesIndexesChosenForReaction.size()));
        for (const auto& [NucleotidesIndexesChosenForReactionObjectFirst, NucleotidesIndexesChosenForReactionObjectSecond] : NucleotidesIndexesChosenForReaction)
            LoggersManagerObject.Log(STREAM("NucleotidesIndexesChosenForReaction = " << to_string(NucleotidesIndexesChosenForReactionObjectFirst) << " " << to_string(NucleotidesIndexesChosenForReactionObjectSecond) << " Particle Type = " << ParticlesKindsManagerObject.GetParticleKind(GetParticleFromUniqueId(NucleotidesIndexesChosenForReactionObjectFirst).ParticleKindId).IdStr));
        #endif

        auto NucleotidesIndexesChosenForReactionCopy(NucleotidesIndexesChosenForReaction);

        Particle* NucleotideObjectForReactionPtr1 = &GetParticleFromUniqueId(NucleotidesIndexesChosenForReactionCopy[0].first);
        Particle* NucleotideObjectForReactionPtr1Paired = GetParticleFromUniqueId(NucleotidesIndexesChosenForReactionCopy[0].first).PairedNucleotidePtr;
        Particle* NucleotideObjectForReactionPtr1Inv = &GetParticleFromUniqueId(NucleotidesIndexesChosenForReactionCopy[1].first);
        Particle* NucleotideObjectForReactionPtr1InvPaired = GetParticleFromUniqueId(NucleotidesIndexesChosenForReactionCopy[1].first).PairedNucleotidePtr;

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 1 GENOME INDEX = " << NucleotideObjectForReactionPtr1->GenomeIndex));)
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 1INV GENOME INDEX = " << NucleotideObjectForReactionPtr1Inv->GenomeIndex));)

        if ((NucleotideObjectForReactionPtr1Inv->Next == nullptr || NucleotideObjectForReactionPtr1Inv->Prev == nullptr) && (NucleotideObjectForReactionPtr1->Next != nullptr && NucleotideObjectForReactionPtr1->Prev != nullptr))
        {
            swap(NucleotidesIndexesChosenForReactionCopy[0], NucleotidesIndexesChosenForReactionCopy[1]);

            swap(NucleotideObjectForReactionPtr1, NucleotideObjectForReactionPtr1Inv);
            swap(NucleotideObjectForReactionPtr1Paired, NucleotideObjectForReactionPtr1InvPaired);

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 1 AFTER SWAP GENOME INDEX = " << NucleotideObjectForReactionPtr1->GenomeIndex));)
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 1INV AFTER SWAP GENOME INDEX = " << NucleotideObjectForReactionPtr1Inv->GenomeIndex));)
        }

        Particle* NucleotideObjectForReactionPtr2 = get<0>(GetNucleotidesSequence(&Particle::Next, ReactionObject.Reactants[NucleotidesIndexesChosenForReactionCopy[1].second].SequenceStr.length() - 1, GetParticleFromUniqueId(NucleotidesIndexesChosenForReactionCopy[1].first), false, false, [](const Particle*){ return true; }));
        const Particle* NucleotideObjectForReactionPtr2Paired = get<0>(GetNucleotidesSequence(&Particle::Next, ReactionObject.Reactants[NucleotidesIndexesChosenForReactionCopy[1].second].SequenceStr.length() - 1, *GetParticleFromUniqueId(NucleotidesIndexesChosenForReactionCopy[1].first).PairedNucleotidePtr, false, false, [](const Particle*){ return true; }));

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 1 GENOME INDEX = " << NucleotideObjectForReactionPtr1->GenomeIndex));)
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("NUCLEOTIDE 2 GENOME INDEX = " << NucleotideObjectForReactionPtr2->GenomeIndex));)

        if (NucleotideObjectForReactionPtr1Paired == nullptr && NucleotideObjectForReactionPtr2Paired != nullptr)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("CHECKING COMPLEMENTARY C2X1"));)

            auto [ParticlePtr1, ParticlePtrPrev1, Counter1, SequenceStr1, SequenceVector1] = GetNucleotidesSequence(&Particle::Next, 32, *NucleotideObjectForReactionPtr1, true, false, [](const Particle* P){ return P->PairedNucleotidePtr == nullptr; });
            auto [ParticlePtr2, ParticlePtrPrev2, Counter2, SequenceStr2, SequenceVector2] = GetNucleotidesSequence(&Particle::Next, 32, *(NucleotideObjectForReactionPtr2Paired->Next), true, false, [](const Particle* P){ return P->PairedNucleotidePtr == nullptr; });

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("CHECKING COMPLEMENTARY Sequence1 = [" << SequenceStr1 << "] Sequence2 = [" << SequenceStr2 << "]"));)

            if (SequenceStr1 == GetPairedSequenceStr(SequenceStr2))
            {
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("LINKING PAIRED " << ParticlePtr1->GenomeIndex << " " << ParticlePtr1->PairedNucleotidePtr->GenomeIndex << " " << ParticlePtrPrev2->GenomeIndex));)

                LinkDNA(NucleotideObjectForReactionPtr1, NucleotideObjectForReactionPtr2);
                LinkDNA(ParticlePtr1->PairedNucleotidePtr, ParticlePtrPrev2);
                JoinDNAStrands(&Particle::Next, NucleotideObjectForReactionPtr1, NucleotideObjectForReactionPtr2Paired->Next);
            }
        }
        else
        if (NucleotideObjectForReactionPtr1Paired != nullptr && NucleotideObjectForReactionPtr2Paired == nullptr)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("CHECKING COMPLEMENTARY C2X2"));)

            auto [ParticlePtr1, ParticlePtrPrev1, Counter1, SequenceStr1, SequenceVector1] = GetNucleotidesSequence(&Particle::Prev, 32, *NucleotideObjectForReactionPtr1Paired->Prev, true, false, [](const Particle* P){ return P->PairedNucleotidePtr == nullptr; });
            auto [ParticlePtr2, ParticlePtrPrev2, Counter2, SequenceStr2, SequenceVector2] = GetNucleotidesSequence(&Particle::Prev, 32, *(NucleotideObjectForReactionPtr2), true, false, [](const Particle* P){ return P->PairedNucleotidePtr == nullptr; });

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("CHECKING COMPLEMENTARY Sequence1 = [" << SequenceStr1 << "] Sequence2 = [" << SequenceStr2 << "]"));)

            if (SequenceStr1 == GetPairedSequenceStr(SequenceStr2))
            {
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("LINKING PAIRED " << ParticlePtrPrev1->GenomeIndex << " " << ParticlePtr2->GenomeIndex));)

                LinkDNA(NucleotideObjectForReactionPtr1, NucleotideObjectForReactionPtr2);
                LinkDNA(ParticlePtrPrev1, ParticlePtr2->PairedNucleotidePtr);
                JoinDNAStrands(&Particle::Prev, NucleotideObjectForReactionPtr1Paired->Prev, NucleotideObjectForReactionPtr2);
            }
        }
        else
            return true;
    }
    CATCH("linking dna in chosen place in special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionStart(const bool FullPromoter, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("POLYMERASE RNA TRANSCRIPTION START REACTION"));)

        auto LocalParticlesIndexesChosenForReaction(ParticlesIndexesChosenForReaction);

        #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
        for (const auto& [ParticleChosenForReactionObjectFirst, ParticleChosenForReactionObjectSecond] : LocalParticlesIndexesChosenForReaction)
            LoggersManagerObject.LogUnconditional(STREAM("ParticleUniqueIdA = " << to_string(ParticleChosenForReactionObjectFirst) << " " << to_string(ParticleChosenForReactionObjectSecond) << " Particle Type = " << ParticlesKindsManagerObject.GetParticleKind(GetParticleFromUniqueId(ParticleChosenForReactionObjectFirst).ParticleKindId).IdStr));
        #endif

        ranges::sort(LocalParticlesIndexesChosenForReaction, [](const auto& PK1, const auto& PK2) { return PK1.second < PK2.second; });

        // [AN EMPTY RNA TO BEGIN A TRANSCRIPTION WITH 2026-12] CHANGED - which list the first particle of the new RNA is taken from now depends
        // on how an RNA is kept. When a whole RNA is held in ONE particle, the old list holds FINISHED messenger RNAs and not free nucleotides,
        // so a polymerase found nothing there to begin with and no transcription could ever start. The new list holds exactly what is wanted:
        // particles of RNA with no letters written in them and nothing linked to them.
        const std::vector<UniqueIdUInt64Type>& ParticlesOfRNAToBeginTheNewRNAWith = CellEngineConfigDataObject.RNAInOneParticle == true ? LocalThreadParticlesInProximityObject.RNANucleotidesEmptyAndFreeFoundInProximity : LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity;

        // [THE PARTICLES ARE LOOKED FOR HONESTLY 2026-12] CHANGED, and this is what stopped the whole cell at the first transcription it reached.
        //
        // What went wrong, step by step. GetParticleFromUniqueId does not say "not found": when the particle is not in the container of this
        // worker thread it gives back ONE SHARED SPARE PARTICLE instead. That spare is the same object for every miss, and whatever was written
        // into it by an earlier miss is still in it - including its Next, which earlier code may have set. The guard below asks whether Next is
        // empty, so with a spare whose Next was left over from before the guard let the work go on, and the chain was then walked from a pointer
        // which no longer pointed at anything. That is the reading of address zero which stopped the program.
        //
        // In one single block this never happened, because every particle of the reaction was in the container of that block. In the whole cell
        // the particles of one reaction lie in DIFFERENT blocks, and a miss is the normal case, not a rare one.
        //
        // What is done now. Every one of the three particles is looked for with the method which gives back nothing when there is nothing - and
        // which, during the serial phase, also looks in the other blocks, so a particle which really exists somewhere else IS found and the
        // transcription can start. When any of the three cannot be found the reaction simply does not happen.
        if (LocalParticlesIndexesChosenForReaction.empty() == true)
            return false;

        Particle* const ParticleOfPolymeraseFound = FindParticleForReactionWithLinks(LocalParticlesIndexesChosenForReaction[0].first);

        if (ParticleOfPolymeraseFound == nullptr)
            return false;

        if (auto& ParticleObject = *ParticleOfPolymeraseFound; ParticlesOfRNAToBeginTheNewRNAWith.empty() == false && ParticleObject.LinkedParticlesPointersList.empty() == true)
        {
            #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
            for (const auto& [ParticleChosenForReactionObjectFirst, ParticleChosenForReactionObjectSecond] : LocalParticlesIndexesChosenForReaction)
                LoggersManagerObject.Log(STREAM("ParticleUniqueIdB = " << to_string(ParticleChosenForReactionObjectFirst) << " " << to_string(ParticleChosenForReactionObjectSecond) << " Particle Type = " << ParticlesKindsManagerObject.GetParticleKind(GetParticleFromUniqueId(ParticleChosenForReactionObjectFirst).ParticleKindId).IdStr));
            #endif

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("ParticleUniqueId = " << to_string(LocalParticlesIndexesChosenForReaction[0].first) << " Nucleotide = " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(ParticleObject.ChainId) << " Nucleotide Index = " << ParticleObject.GenomeIndex));)

            // [ORDER OF THE CHECKS 2026-12] CORRECTED. The nucleotide of DNA to dock to is found FIRST, and only when it has been found is
            // anything changed. Before this correction the link to the new RNA was added straight away, the link to the DNA was added only
            // when the position was found in the table of promoters, and the move below then read LinkedParticlesPointersList[1] WITHOUT
            // CHECKING THAT IT EXISTS. With a full promoter, which is the normal case, the position is usually NOT in the table, so the
            // list held one single element, the reading of the second one went past its end, and the polymerase was moved next to whatever
            // that stray reading happened to point at. That is how a thread came to write outside its exclusive region: 73 such writes in a
            // run with ONE single worker thread, so it was never a race between threads at all. The reaction also reported success while
            // leaving the polymerase with one link instead of two, which is why no polymerase was ever really transcribing.
            // [GUARDS 2026-12] ADDED - two readings here were not checked, and both of them stopped the program as soon as a transcription was
            // really reached for the first time in the whole cell.
            //
            // THE FIRST. NucleotidesIndexesChosenForReaction[0] was read without asking whether that list holds anything at all.
            //
            // THE SECOND, which is the one that stopped the program. The nucleotide AFTER the chosen one was read as *(...).Next, without
            // asking whether there IS a next one. The chromosome of the generated cell does not hold every nucleotide: those for which no free
            // voxel could be found are not created at all, so the chain has gaps and the last nucleotide before a gap has NOTHING after it.
            // Reading through that nothing is what stopped the program.
            if (NucleotidesIndexesChosenForReaction.empty() == true || ReactionObject.Reactants.size() < 2)
                return false;

            Particle* const NucleotideOfDNAChosenForReactionFound = FindParticleForReactionWithLinks(NucleotidesIndexesChosenForReaction[0].first);

            if (NucleotideOfDNAChosenForReactionFound == nullptr)
                return false;

            Particle& NucleotideOfDNAChosenForReaction = *NucleotideOfDNAChosenForReactionFound;

            if (NucleotideOfDNAChosenForReaction.Next == nullptr)
                return false;

            Particle* NucleotideOfDNAToDockTo = nullptr;

            if (FullPromoter == false)
                NucleotideOfDNAToDockTo = GoSomeNucleotides(&Particle::Next, ReactionObject.Reactants[1].SequenceStr.length(), *NucleotideOfDNAChosenForReaction.Next);
            else
            if (const auto PromoterIter = ParticlesKindsManagerObject.Promoters.find(NucleotideOfDNAChosenForReaction.GenomeIndex); PromoterIter != ParticlesKindsManagerObject.Promoters.end())
                NucleotideOfDNAToDockTo = GoToGenomeIndex(&Particle::Next, PromoterIter->second.StartCodonPosition, 16384, *NucleotideOfDNAChosenForReaction.Next);

            if (NucleotideOfDNAToDockTo == nullptr)
                return false;

            Particle* const ParticleOfRNAToBeginTheNewRNAWith = FindParticleForReactionWithLinks(ParticlesOfRNAToBeginTheNewRNAWith[0]);

            if (ParticleOfRNAToBeginTheNewRNAWith == nullptr)
                return false;

            ParticleObject.AddNewLinkToParticle(ParticleOfRNAToBeginTheNewRNAWith);
            ParticleObject.AddNewLinkToParticle(NucleotideOfDNAToDockTo);

            SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ParticleObject, *ParticleObject.LinkedParticlesPointersList[1], 2, 2, 1, *ParticleObject.LinkedParticlesPointersList[0], ParticleObject, 2, 1, 2);

            return true;
        }
    }
    CATCH("executing polymerase start dna transcription special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionStartSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return PolymeraseRNATranscriptionStart(false, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionFullStartSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return PolymeraseRNATranscriptionStart(true, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

// [LINKS BY UNIQUE NUMBER 2026-12] CHANGED - the nucleotide of DNA which the polymerase is reading is GIVEN to this function by the function
// which calls it, where it has already been found by its unique number. Before, this function read it out of the list of addresses itself.
void CellEngineNucleicAcidsComplexOperations::CheckEndingByHairpin(Particle& ParticleObject, Particle* const NucleotideOfDNABeingRead)
{
    try
    {
        if (NucleotideOfDNABeingRead == nullptr)
            return;

        const string SequenceToCheckEnd = get<3>(GetNucleotidesSequence(&Particle::Next, pow(2, 5), *NucleotideOfDNABeingRead, true, false, [](const Particle*){ return true; }));
        for (UnsignedInt Length = 5; Length <= SequenceToCheckEnd.length(); Length++)
            if (ParticlesKindsManagerObject.Terminators.contains(SequenceToCheckEnd.substr(0, Length)))
            {
                ParticleObject.ClearAllLinksToParticles();
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("DETACHED (BY HAIRPIN) FROM DNA AND RNA AFTER PROCESS OF TRANSCRIPTION"));)
                break;
            }
    }
    CATCH("checking ending by hairpin")
}

void CellEngineNucleicAcidsComplexOperations::CheckEndingByCodonStop(Particle& ParticleObject, const string& SequenceOfLettersToCheckFinishSequence)
{
    try
    {
        // [THE ENDING OF TRANSLATION AS IN THIS ORGANISM 2026-12] the three letters which mean "stop" are taken from the configuration and are
        // no longer written into the code, because this organism has only two of them and not the usual three: UGA names tryptophan here
        if (SequenceOfLettersToCheckFinishSequence.length() > 0 && SequenceOfLettersToCheckFinishSequence.length() % 3 == 0)
            if (CellEngineUseful::IsIn(SequenceOfLettersToCheckFinishSequence.substr(SequenceOfLettersToCheckFinishSequence.length() - 3, 3), CellEngineConfigDataObject.StopCodonsOfTranslation))
            {
                ParticleObject.ClearAllLinksToParticles();
                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("DETACHED (BY CODON STOP) FROM DNA AND RNA AFTER PROCESS OF TRANSCRIPTION"));)
            }
    }
    CATCH("checking ending by codon stop")
}

bool CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionContinue(const bool EndingByHairpin, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("POLYMERASE RNA TRANSCRIPTION CONTINUE REACTION"));)

        if (ParticlesIndexesChosenForReaction.empty() == false)
        {
            const auto LocalParticlesIndexesChosenForReaction(ParticlesIndexesChosenForReaction);

            #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
            LoggersManagerObject.Log(STREAM("ParticlesIndexesChosenForReaction SIZE = " << ParticlesIndexesChosenForReaction.size()));
            for (const auto& [ParticleChosenForReactionObjectFirst, ParticleChosenForReactionObjectSecond] : LocalParticlesIndexesChosenForReaction)
                LoggersManagerObject.Log(STREAM("ParticleUniqueIdA = " << to_string(ParticleChosenForReactionObjectFirst) << " " << to_string(ParticleChosenForReactionObjectSecond) << " Particle Type = " << ParticlesKindsManagerObject.GetParticleKind(GetParticleFromUniqueId(ParticleChosenForReactionObjectFirst).ParticleKindId).IdStr));
            #endif

            // [GUARD 2026-12] ADDED - nothing is read out of the list of the particles chosen for the reaction before it is known that the list
        // holds anything at all.
        if (ParticlesIndexesChosenForReaction.empty() == true)
            return false;

        auto& ParticleObject = GetParticleFromUniqueId(ParticlesIndexesChosenForReaction[0].first);

        // [GUARD 2026-12] ADDED - a polymerase can only CONTINUE a transcription which it has already STARTED. The start reaction gives it
        // its two links, the first to the new RNA and the second to the nucleotide of DNA which is being read. Without them every access
        // below reaches past the end of an empty list.
        COUNT_FOR_DIAGNOSIS(NumberOfTimesTranscriptionContinueWasEntered++;)
        COUNT_FOR_DIAGNOSIS(if (ItIsTheSerialPhaseOfVoxelSpaceBlocksNow == true) NumberOfTimesTranscriptionContinueRanInTheSerialPhase++; else NumberOfTimesTranscriptionContinueRanOutsideTheSerialPhase++;)
        if (ParticleObject.GetNumberOfLinkedParticles() < 2)
        {
            COUNT_FOR_DIAGNOSIS(NumberOfTimesTranscriptionContinueFoundNoLinks++;)
            return false;
        }

        // [LINKS BY UNIQUE NUMBER 2026-12] CHANGED - both links are taken by the UNIQUE NUMBERS written down in them and not by the addresses
        // kept beside them, for the reason written at the translation which continues. They are looked for ONCE here and only these two
        // pointers are used below. ParticleOfRNABeingBuilt is the RNA which is growing and NucleotideOfDNABeingRead is the nucleotide of the
        // DNA under the polymerase now.
        //
        // Before: ParticleObject.LinkedParticlesPointersList[0] and [1] were read, and written, directly in every place below.
        Particle* ParticleOfRNABeingBuilt = GetParticleLinkedToParticleByUniqueIdOfLink(ParticleObject, 0);
        Particle* NucleotideOfDNABeingRead = GetParticleLinkedToParticleByUniqueIdOfLink(ParticleObject, 1);

        if (ParticleOfRNABeingBuilt == nullptr || NucleotideOfDNABeingRead == nullptr || NucleotideOfDNABeingRead->Next == nullptr)
        {
            COUNT_FOR_DIAGNOSIS(NumberOfTimesTranscriptionContinueCouldNotFindLinkedParticles++;)
            COUNT_FOR_DIAGNOSIS(NumberOfParticlesInTheContainerOfTheThreadWhenALinkWasLost = GetParticles().size();)
            return false;
        }

            #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
            for (const auto &NucleotideFree : LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity)
                LoggersManagerObject.Log(STREAM("FOUND FREE NUCLEOTIDES = " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(GetParticleFromUniqueId(NucleotideFree).ChainId)));
            #endif

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("Letter to find = " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(NucleotideOfDNABeingRead->ChainId) << " NEXT " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(NucleotideOfDNABeingRead->Next->ChainId) << " Particle Object Index = " << ParticleObject.ParticleUniqueId << " " << ParticlesIndexesChosenForReaction[0].first));)

            const auto ChosenNucleotideIterator = ranges::find_if(std::as_const(LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity), [this, ParticleOfRNABeingBuilt, NucleotideOfDNABeingRead](const UniqueIdUInt64Type &NucleotideParticleUniqueId){ return &GetParticleFromUniqueId(NucleotideParticleUniqueId) != ParticleOfRNABeingBuilt && CellEngineUseful::IsRNANucleotidePairedForRNAEqual(GetParticleFromUniqueId(NucleotideParticleUniqueId).ParticleKindId, NucleotideOfDNABeingRead->ChainId) == true; });

            if (ChosenNucleotideIterator == LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity.end())
            {
                COUNT_FOR_DIAGNOSIS(NumberOfTimesTranscriptionContinueFoundNoFittingNucleotide++;)
                COUNT_FOR_DIAGNOSIS(NumberOfFreeBuildingBlocksInProximityWhenNoneFitted = LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity.size();)
                COUNT_FOR_DIAGNOSIS(LetterOfDNAWhichWasBeingLookedFor = NucleotideOfDNABeingRead->ChainId;)
            }

            if (ChosenNucleotideIterator != LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity.end())
            {
                COUNT_FOR_DIAGNOSIS(NumberOfTimesTranscriptionContinueAddedALetter++;)
                string SequenceOfLettersToCheckFinishSequence;

                Particle *ChosenNucleotide = &GetParticleFromUniqueId(*ChosenNucleotideIterator);

                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("Letter to compare = " << CellEngineUseful::GetLetterFromNucleotideForDNAorRNA(ChosenNucleotide->ParticleKindId) << " " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(NucleotideOfDNABeingRead->ChainId) << " NEXT " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(NucleotideOfDNABeingRead->Next->ChainId)));)

                if (CellEngineConfigDataObject.RNAInOneParticle == false)
                {
                    LinkDNA(ChosenNucleotide, ParticleOfRNABeingBuilt);

                    ParticleOfRNABeingBuilt = ChosenNucleotide;
                    NucleotideOfDNABeingRead = NucleotideOfDNABeingRead->Next;

                    ParticleObject.SetLinkToParticle(0, ParticleOfRNABeingBuilt);
                    ParticleObject.SetLinkToParticle(1, NucleotideOfDNABeingRead);

                    SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ParticleObject, *NucleotideOfDNABeingRead, 2, 2, 1, *ChosenNucleotide, ParticleObject, 2, 2, 1);

                    SequenceOfLettersToCheckFinishSequence = get<3>(GetNucleotidesSequence(&Particle::Prev, MaxLengthOfGene, *NucleotideOfDNABeingRead, true, false, [](const Particle* P){ return true; }));
                }
                else
                {
                    ParticleOfRNABeingBuilt->SequenceStr += CellEngineUseful::GetLetterFromNucleotideForDNAorRNA(ChosenNucleotide->ParticleKindId);

                    DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("SequenceStr = " << ParticleOfRNABeingBuilt->SequenceStr));)

                    NucleotideOfDNABeingRead = NucleotideOfDNABeingRead->Next;

                    ParticleObject.SetLinkToParticle(1, NucleotideOfDNABeingRead);

                    SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ParticleObject, *NucleotideOfDNABeingRead, 2, 2, 1, *ParticleOfRNABeingBuilt, *NucleotideOfDNABeingRead, 2, 2, 1);

                    ListOfCentersType Centers;
                    vector<Particle> ParticlesBackup;
                    EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction(*ChosenNucleotideIterator, Centers, ParticlesBackup);

                    SequenceOfLettersToCheckFinishSequence = ParticleOfRNABeingBuilt->SequenceStr;
                }

                if (EndingByHairpin == false)
                    CheckEndingByCodonStop(ParticleObject, SequenceOfLettersToCheckFinishSequence);
                else
                    CheckEndingByHairpin(ParticleObject, NucleotideOfDNABeingRead);

                return true;
            }
            else
                LoggersManagerObject.Log(STREAM("Nucleotide not found - " << LocalThreadParticlesInProximityObject.NucleotidesFreeFoundInProximity.size()));
        }

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("END OF POLYMERASE RNA TRANSCRIPTION CONTINUE REACTION"));)
    }
    CATCH("executing polymerase continue dna transcription special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionContinueEndedByHairpinSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return PolymeraseRNATranscriptionContinue(true, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::PolymeraseRNATranscriptionContinueEndedByCodonStopSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    return PolymeraseRNATranscriptionContinue(false, ParticlesIndexesChosenForReaction, NucleotidesIndexesChosenForReaction, ReactionObject);
}

bool CellEngineNucleicAcidsComplexOperations::RibosomeTranslationStartSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("RIBOSOME TRANSLATION START REACTION"));)

        NumberOfTriesOfTheStartOfTranslation++;

        auto LocalParticlesIndexesChosenForReaction(ParticlesIndexesChosenForReaction);

        #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
        for (const auto& ParticleChosenForReactionObject : LocalParticlesIndexesChosenForReaction)
            LoggersManagerObject.Log(STREAM("ParticleUniqueId before sort = " << to_string(ParticleChosenForReactionObject.first) << " " << to_string(ParticleChosenForReactionObject.second) << " Particle Type = " << ParticlesKindsManagerObject.GetParticleKind(GetParticleFromUniqueId(ParticleChosenForReactionObject.first).ParticleKindId).IdStr));
        #endif

        ranges::sort(LocalParticlesIndexesChosenForReaction, [](const auto& PK1, const auto& PK2) { return PK1.second < PK2.second; });

        if (auto& ParticleObject = GetParticleFromUniqueId(LocalParticlesIndexesChosenForReaction[0].first); ParticleObject.LinkedParticlesPointersList.empty() == true)
        {
            #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
            for (const auto& ParticleChosenForReactionObject : LocalParticlesIndexesChosenForReaction)
                LoggersManagerObject.Log(STREAM("ParticleUniqueId after sort = " << to_string(ParticleChosenForReactionObject.first) << " " << to_string(ParticleChosenForReactionObject.second) << " Particle Type = " << ParticlesKindsManagerObject.GetParticleKind(GetParticleFromUniqueId(ParticleChosenForReactionObject.first).ParticleKindId).IdStr));
            #endif

            // [PROTEIN CREATED AT START OF TRANSLATION 2026-12] CHANGED - the whole start of a translation is written again here.
            //
            // THE FIRST THING WHICH WAS WRONG. The second link of the ribosome is the RNA WHICH IS BEING READ: the function which continues
            // the translation takes the letters of the codons out of its SequenceStr and counts its place in PositionInSequence. Before this
            // change the second link was set to a FREE NUCLEOTIDE of RNA taken out of the proximity, which is a single nucleotide and carries
            // no sequence at all, so even if the start had ever been reached the continuation could never have read one single codon from it.
            // The RNA which is being read is the one the reaction itself has found by its sequence of the start of translation, and it is
            // given to this function in NucleotidesIndexesChosenForReaction, in exactly the same way as the DNA of a promoter is given to the
            // start of a transcription.
            //
            // THE SECOND THING WHICH WAS WRONG. The protein which is being built was taken from the cytoplasm as a ready particle, which had
            // to be put there beforehand in a chosen number. On the decision of the author it is now CREATED here, when the first amino acid,
            // brought by a charged transfer RNA, is at hand. The creating is done by the new virtual method of the base class, which the voxel
            // space answers by writing one voxel and the space of full atoms does not answer at all.
            // WHERE THE MESSENGER RNA COMES FROM. It depends on how an RNA is held in the space.
            //
            // When RNAInOneParticle is true, which is how the simulation runs, a whole RNA is ONE particle and its letters are kept in its
            // SequenceStr. The gathering of the particles in the proximity already picks out exactly the RNA which is ready to be translated:
            // it puts into RNANucleotidesFreeFoundInProximity every RNA whose SequenceStr BEGINS with the sequence of the start of
            // translation. So that list is the right place to take the messenger RNA from, and nothing more has to be searched for.
            //
            // When RNAInOneParticle is false, an RNA is a chain of separate nucleotides, and then the RNA is the chain which the test of the
            // ingredients has already found by walking it letter by letter, which arrives in NucleotidesIndexesChosenForReaction.
            //
            // This is also why the test of the ingredients cannot be left to find the RNA by its sequence in the first case: that test walks
            // the chain with Next and reads one letter per particle, so for an RNA held in ONE particle it reads one single letter and can
            // never match a sequence of eight.
            UniqueIdUInt64Type UniqueIdOfRNAToBeRead = 0;

            if (CellEngineConfigDataObject.RNAInOneParticle == true)
            {
                if (LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity.empty() == true)
                {
                    NumberOfStartsRefusedBecauseNoReadableRNAWasInProximity++;
                    return false;
                }

                UniqueIdOfRNAToBeRead = LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity[0];
            }
            else
            {
                if (NucleotidesIndexesChosenForReaction.empty() == true)
                {
                    NumberOfStartsRefusedBecauseNoReadableRNAWasInProximity++;
                    return false;
                }

                UniqueIdOfRNAToBeRead = NucleotidesIndexesChosenForReaction[0].first;
            }

            Particle& ParticleOfRNAToBeRead = GetParticleFromUniqueId(UniqueIdOfRNAToBeRead);

            // the first amino acid has to be at hand, carried by a charged transfer RNA, or there is nothing to begin the protein with
            if (LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity.empty() == true)
            {
                NumberOfStartsRefusedBecauseNoChargedTransferRNAWasInProximity++;
                return false;
            }

            const UniqueIdUInt64Type UniqueIdOfParticleOfProteinBeingBuilt = CreateParticleOfProteinBeingBuiltNearParticleOfRibosome(ParticleObject);

            if (UniqueIdOfParticleOfProteinBeingBuilt == 0)
            {
                NumberOfStartsRefusedBecauseTheProteinCouldNotBeCreated++;
                return false;
            }

            Particle& ParticleOfProteinBeingBuilt = GetParticleFromUniqueId(UniqueIdOfParticleOfProteinBeingBuilt);

            ParticleObject.AddNewLinkToParticle(&ParticleOfProteinBeingBuilt);
            ParticleObject.AddNewLinkToParticle(&ParticleOfRNAToBeRead);

            SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ParticleOfProteinBeingBuilt, ParticleObject, 2, 2, 1, ParticleOfRNAToBeRead, ParticleObject, 2, 2, 1);

            // [TRANSLATION BEGINS AS IT DOES IN NATURE 2026-12] ADDED - THE PROTEIN IS GIVEN ITS FIRST AMINO ACID HERE.
            //
            // In a living cell the first amino acid of every protein is not fetched like all the others. It is carried in by one special
            // transfer RNA, the initiator, and it is put in place by the very act of beginning. So the first codon of the protein is written
            // down here and the reading is moved three letters on, and from then on the ordinary continuation does all the rest. Without this
            // the protein would stay empty, because the first codon of a real messenger is the start codon and no ordinary transfer RNA is
            // charged for it.
            if (CellEngineConfigDataObject.RecognizeStartOfTranslationByShineDalgarnoAndStartCodon == true)
            {
                UnsignedInt PositionWhereTranslationBegins = 0;

                if (CellEngineUseful::FindWhereTranslationMayBeginInRNA(ParticleOfRNAToBeRead.SequenceStr, CellEngineConfigDataObject.SequenceOfShineDalgarno, CellEngineConfigDataObject.SmallestNumberOfLettersOfShineDalgarnoWhichMustFit, CellEngineConfigDataObject.SmallestDistanceFromShineDalgarnoToStartCodon, CellEngineConfigDataObject.GreatestDistanceFromShineDalgarnoToStartCodon, CellEngineConfigDataObject.GreatestNumberOfLettersToSearchForStartOfTranslation, PositionWhereTranslationBegins) == true)
                {
                    ParticleOfProteinBeingBuilt.SequenceStr = ParticleOfRNAToBeRead.SequenceStr.substr(PositionWhereTranslationBegins, 3);
                    ParticleOfRNAToBeRead.PositionInSequence = 3;

                    DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("TRANSLATION STARTED AT LETTER " << PositionWhereTranslationBegins << " WITH THE FIRST CODON " << ParticleOfProteinBeingBuilt.SequenceStr));)
                }
            }

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("TRANSLATION STARTED - protein being built created with unique id = " << UniqueIdOfParticleOfProteinBeingBuilt << " and linked to rna of unique id = " << ParticleOfRNAToBeRead.ParticleUniqueId));)

            NumberOfStartsOfTranslationWhichSucceeded++;

            return true;
        }
        else
            NumberOfStartsRefusedBecauseTheRibosomeAlreadyHasLinks++;
    }
    CATCH("executing ribosome start dna translation special reaction function")

    return false;
}

bool CellEngineNucleicAcidsComplexOperations::RibosomeTranslationContinueSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject)
{
    try
    {
        string SequenceOfLettersToCheckFinishSequence;

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("RIBOSOME TRANSLATION CONTINUE REACTION"));)

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("SIZE OF tRNA charged found = " << LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity.size()));)

        #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
        for (const auto &tRNAChargedFree : LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity)
            LoggersManagerObject.Log(STREAM("FOUND FREE CHARGED TRNA = " << ParticlesKindsManagerObject.GetParticleKind(GetParticleFromUniqueId(tRNAChargedFree).ParticleKindId).IdStr));
        #endif

        // [GUARD 2026-12] ADDED - nothing is read out of the list of the particles chosen for the reaction before it is known that the list
        // holds anything at all.
        if (ParticlesIndexesChosenForReaction.empty() == true)
            return false;

        auto& ParticleObject = GetParticleFromUniqueId(ParticlesIndexesChosenForReaction[0].first);

        // [GUARD 2026-12] ADDED - a ribosome can only CONTINUE a translation which it has already STARTED. The start reaction is what gives
        // it its two links: the first to the protein which is being built and the second to the RNA which is being read. Without that the
        // two accesses below reach past the end of an empty list and the program stops with a segmentation fault, which is what happened as
        // soon as these reactions were really executed for the first time. A pointer in the list can also be null, which is checked too.
        if (ParticleObject.GetNumberOfLinkedParticles() < 2)
            return false;

        // [LINKS BY UNIQUE NUMBER 2026-12] CHANGED - the two links are taken by the UNIQUE NUMBERS of the linked particles and not by their
        // addresses in memory. An address stops being true as soon as the particle it points at is moved between the blocks of the threads or
        // is removed by a reaction, and such an address cannot be told apart from a good one, so reading through it stops the program - which
        // is exactly what happened as soon as this reaction began to be matched. A unique number never goes stale: the particle is either
        // found by it or it is not. Both are looked for ONCE here and then only the two pointers below are used, so this costs two searches
        // for the whole function and not one for every place where a link is read.
        //
        // Before: the links were read as ParticleObject.LinkedParticlesPointersList[0] and [1] in every place below, and before that through
        // a check which itself read through the stale address and so stopped the program inside the check.
        Particle* const ParticleOfProteinBeingBuilt = GetParticleLinkedToParticleByUniqueIdOfLink(ParticleObject, 0);
        Particle* const ParticleOfRNABeingRead = GetParticleLinkedToParticleByUniqueIdOfLink(ParticleObject, 1);

        if (ParticleOfProteinBeingBuilt == nullptr || ParticleOfRNABeingRead == nullptr)
            return false;

        if (CellEngineConfigDataObject.RNAInOneParticle == false)
        {
        }
        else
        {
            const std::string& SequenceOfRNABeingRead = ParticleOfRNABeingRead->SequenceStr;
            // [TRANSLATION BEGINS AS IT DOES IN NATURE 2026-12] CHANGED - WHERE THE READING OF THE CODONS STARTS FROM.
            //
            // Before, the reading began eight letters along, because the invented marker was eight letters long and was thought of as a header
            // standing in front of the codons. A real messenger has no such header: the first codon of the protein stands either at the very
            // first letter, or a few letters behind the stretch which the ribosome holds on to. So the place is looked for in the letters of
            // this very RNA, exactly as it was looked for when the RNA was allowed onto the list of those a ribosome may read, and the codons
            // are counted from there. The letters of a messenger do not change while it is being read, so the answer is the same every time and
            // nothing has to be remembered between one step and the next.
            std::size_t PositionWhereTranslationBeginsInThisRNA = RNAStartSequence.length();

            if (CellEngineConfigDataObject.RecognizeStartOfTranslationByShineDalgarnoAndStartCodon == true)
            {
                UnsignedInt PositionWhereTranslationBegins = 0;

                if (CellEngineUseful::FindWhereTranslationMayBeginInRNA(ParticleOfRNABeingRead->SequenceStr, CellEngineConfigDataObject.SequenceOfShineDalgarno, CellEngineConfigDataObject.SmallestNumberOfLettersOfShineDalgarnoWhichMustFit, CellEngineConfigDataObject.SmallestDistanceFromShineDalgarnoToStartCodon, CellEngineConfigDataObject.GreatestDistanceFromShineDalgarnoToStartCodon, CellEngineConfigDataObject.GreatestNumberOfLettersToSearchForStartOfTranslation, PositionWhereTranslationBegins) == false)
                    return false;

                PositionWhereTranslationBeginsInThisRNA = PositionWhereTranslationBegins;
            }

            const std::size_t PositionOfCodonInSequence = PositionWhereTranslationBeginsInThisRNA + ParticleOfRNABeingRead->PositionInSequence;

            // the RNA can be shorter than the position which has been reached, and then there is no next codon to read and the translation
            // simply has nothing more to add
            if (PositionOfCodonInSequence + 3 > SequenceOfRNABeingRead.length())
                return false;

            auto Codon = SequenceOfRNABeingRead.substr(PositionOfCodonInSequence, 3);

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("Codon = " << Codon << " " << ParticleOfRNABeingRead->PositionInSequence));)

            // [THE ENDING OF TRANSLATION AS IN THIS ORGANISM 2026-12] ADDED - THE PROTEIN IS FINISHED AND LET GO HERE.
            //
            // What was wrong before. The ending was looked for only AFTER a charged transfer RNA had been found for the three letters just read,
            // and the three letters were then written into the protein as though they named an amino acid. But nothing in a cell is ever charged
            // for a stop codon - that is what makes it a stop - so the search for a transfer RNA always failed, the letters which say "stop" were
            // never written anywhere, and the test for the ending was never reached. A translation could therefore never finish, and the ribosome
            // never let go of the protein.
            //
            // What happens now, in the order a cell does it. The three letters are looked at FIRST. If they are a stop, then no amino acid is
            // added - a stop codon names no amino acid - the ribosome lets go of both the protein and the messenger, and the protein is finished
            // and free. Only if they are not a stop is a charged transfer RNA looked for and an amino acid added.
            if (CellEngineUseful::IsIn(Codon, CellEngineConfigDataObject.StopCodonsOfTranslation) == true)
            {
                ParticleObject.ClearAllLinksToParticles();

                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("TRANSLATION FINISHED AT THE STOP CODON " << Codon << " - THE PROTEIN OF " << (ParticleOfProteinBeingBuilt->SequenceStr.length() / 3) << " AMINO ACIDS READING " << ParticleOfProteinBeingBuilt->SequenceStr << " IS LET GO BY THE RIBOSOME"));)

                NumberOfTranslationsWhichReachedTheirStopCodon++;

                return true;
            }

            const auto ChosentRNAChargedIterator = ranges::find_if(LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity, [this, Codon](const UniqueIdUInt64Type &tRNAParticleUniqueId){ return CellEngineAminoAcidsManagerObject.IstRNAChargedWithAminoAcidForCodon(GetParticleFromUniqueId(tRNAParticleUniqueId).ParticleKindId, Codon); });

            if (ChosentRNAChargedIterator != LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity.end())
            {
                ParticleOfProteinBeingBuilt->SequenceStr += Codon;
                ParticleOfRNABeingRead->PositionInSequence += 3;

                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("SequenceStr = " << ParticleOfProteinBeingBuilt->SequenceStr));)

                SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ParticleObject, *ParticleOfRNABeingRead, 2, 2, 1, ParticleObject, *ParticleOfRNABeingRead, 2, 2, 1);
                ListOfCentersType Centers;
                vector<Particle> ParticlesBackup;
                EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction(*ChosentRNAChargedIterator, Centers, ParticlesBackup);

                SequenceOfLettersToCheckFinishSequence = ParticleOfProteinBeingBuilt->SequenceStr;
            }
            #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
            else
                LoggersManagerObject.Log(STREAM("trna not found - " << LocalThreadParticlesInProximityObject.NucleotidesFreeFoundInProximity.size()));
            #endif
        }

        if (SequenceOfLettersToCheckFinishSequence.length() > 0 && SequenceOfLettersToCheckFinishSequence.size() % 3 == 0)
            if (CellEngineUseful::IsIn(SequenceOfLettersToCheckFinishSequence.substr(SequenceOfLettersToCheckFinishSequence.length() - 3, 3), CellEngineConfigDataObject.StopCodonsOfTranslation))
            {
                ParticleObject.ClearAllLinksToParticles();

                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("DETACHED FROM RNA AND PROTEIN AFTER PROCESS OF TRANSLATION"));)
            }
    }
    CATCH("executing ribosome continue dna translation special reaction function")

    return false;
}

