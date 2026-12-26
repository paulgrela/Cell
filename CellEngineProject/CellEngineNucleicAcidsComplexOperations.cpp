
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

        if (auto& ParticleObject = GetParticleFromUniqueId(LocalParticlesIndexesChosenForReaction[0].first); LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity.empty() == false && ParticleObject.LinkedParticlesPointersList.empty() == true)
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
            Particle* NucleotideOfDNAToDockTo = nullptr;

            if (FullPromoter == false)
                NucleotideOfDNAToDockTo = GoSomeNucleotides(&Particle::Next, ReactionObject.Reactants[1].SequenceStr.length(), *GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[0].first).Next);
            else
            if (const auto PromoterIter = ParticlesKindsManagerObject.Promoters.find(GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[0].first).GenomeIndex); PromoterIter != ParticlesKindsManagerObject.Promoters.end())
                NucleotideOfDNAToDockTo = GoToGenomeIndex(&Particle::Next, PromoterIter->second.StartCodonPosition, 16384, *GetParticleFromUniqueId(NucleotidesIndexesChosenForReaction[0].first).Next);

            if (NucleotideOfDNAToDockTo == nullptr)
                return false;

            ParticleObject.AddNewLinkToParticle(&GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity[0]));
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

void CellEngineNucleicAcidsComplexOperations::CheckEndingByHairpin(Particle& ParticleObject)
{
    try
    {
        // [GUARD 2026-12] ADDED - the polymerase reads forward from the nucleotide of DNA it is attached to, which is its second link. A
        // polymerase which has not started a transcription has no such link, and reading past the end of an empty list stops the program.
        if (ParticleObject.LinkedParticlesPointersList.size() < 2 || ParticleObject.LinkedParticlesPointersList[1] == nullptr)
            return;

        const string SequenceToCheckEnd = get<3>(GetNucleotidesSequence(&Particle::Next, pow(2, 5), *ParticleObject.LinkedParticlesPointersList[1], true, false, [](const Particle*){ return true; }));
        for (UnsignedInt Length = 5; Length <= SequenceToCheckEnd.length(); Length++)
            if (ParticlesKindsManagerObject.Terminators.contains(SequenceToCheckEnd.substr(0, Length)))
            {
                ParticleObject.LinkedParticlesPointersList.clear();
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
        if (SequenceOfLettersToCheckFinishSequence.length() > 0 && SequenceOfLettersToCheckFinishSequence.length() % 3 == 0)
            if (CellEngineUseful::IsIn(SequenceOfLettersToCheckFinishSequence.substr(SequenceOfLettersToCheckFinishSequence.length() - 3, 3), { "UAG", "UAA", "UGA" }))
            {
                ParticleObject.LinkedParticlesPointersList.clear();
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

            auto& ParticleObject = GetParticleFromUniqueId(ParticlesIndexesChosenForReaction[0].first);

        // [GUARD 2026-12] ADDED - a polymerase can only CONTINUE a transcription which it has already STARTED. The start reaction gives it
        // its two links, the first to the new RNA and the second to the nucleotide of DNA which is being read. Without them every access
        // below reaches past the end of an empty list.
        if (ParticleObject.LinkedParticlesPointersList.size() < 2 || ParticleObject.LinkedParticlesPointersList[0] == nullptr || ParticleObject.LinkedParticlesPointersList[1] == nullptr || ParticleObject.LinkedParticlesPointersList[1]->Next == nullptr)
            return false;

            #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
            for (const auto &NucleotideFree : LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity)
                LoggersManagerObject.Log(STREAM("FOUND FREE NUCLEOTIDES = " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(GetParticleFromUniqueId(NucleotideFree).ChainId)));
            #endif

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("Letter to find = " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(ParticleObject.LinkedParticlesPointersList[1]->ChainId) << " NEXT " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(ParticleObject.LinkedParticlesPointersList[1]->Next->ChainId) << " Particle Object Index = " << ParticleObject.ParticleUniqueId << " " << ParticlesIndexesChosenForReaction[0].first));)

            const auto ChosenNucleotideIterator = ranges::find_if(std::as_const(LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity), [this, ParticleObject](const UniqueIdUInt64Type &NucleotideParticleUniqueId){ return &GetParticleFromUniqueId(NucleotideParticleUniqueId) != ParticleObject.LinkedParticlesPointersList[0] && CellEngineUseful::IsRNANucleotidePairedForRNAEqual(GetParticleFromUniqueId(NucleotideParticleUniqueId).ParticleKindId, ParticleObject.LinkedParticlesPointersList[1]->ChainId) == true; });

            if (ChosenNucleotideIterator != LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity.end())
            {
                string SequenceOfLettersToCheckFinishSequence;

                Particle *ChosenNucleotide = &GetParticleFromUniqueId(*ChosenNucleotideIterator);

                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("Letter to compare = " << CellEngineUseful::GetLetterFromNucleotideForDNAorRNA(ChosenNucleotide->ParticleKindId) << " " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(ParticleObject.LinkedParticlesPointersList[1]->ChainId) << " NEXT " << CellEngineUseful::GetLetterFromChainIdForDNAorRNA(ParticleObject.LinkedParticlesPointersList[1]->Next->ChainId)));)

                if (CellEngineConfigDataObject.RNAInOneParticle == false)
                {
                    LinkDNA(ChosenNucleotide, ParticleObject.LinkedParticlesPointersList[0]);
                    ParticleObject.LinkedParticlesPointersList[0] = ChosenNucleotide;
                    ParticleObject.LinkedParticlesPointersList[1] = ParticleObject.LinkedParticlesPointersList[1]->Next;

                    SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ParticleObject, *ParticleObject.LinkedParticlesPointersList[1], 2, 2, 1, *ChosenNucleotide, ParticleObject, 2, 2, 1);

                    SequenceOfLettersToCheckFinishSequence = get<3>(GetNucleotidesSequence(&Particle::Prev, MaxLengthOfGene, *(ParticleObject.LinkedParticlesPointersList[1]), true, false, [](const Particle* P){ return true; }));
                }
                else
                {
                    ParticleObject.LinkedParticlesPointersList[0]->SequenceStr += CellEngineUseful::GetLetterFromNucleotideForDNAorRNA(ChosenNucleotide->ParticleKindId);

                    DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("SequenceStr = " << ParticleObject.LinkedParticlesPointersList[0]->SequenceStr));)

                    ParticleObject.LinkedParticlesPointersList[1] = ParticleObject.LinkedParticlesPointersList[1]->Next;

                    SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ParticleObject, *ParticleObject.LinkedParticlesPointersList[1], 2, 2, 1, *ParticleObject.LinkedParticlesPointersList[0], *ParticleObject.LinkedParticlesPointersList[1], 2, 2, 1);

                    ListOfCentersType Centers;
                    vector<Particle> ParticlesBackup;
                    EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction(*ChosenNucleotideIterator, Centers, ParticlesBackup);

                    SequenceOfLettersToCheckFinishSequence = ParticleObject.LinkedParticlesPointersList[0]->SequenceStr;
                }

                if (EndingByHairpin == false)
                    CheckEndingByCodonStop(ParticleObject, SequenceOfLettersToCheckFinishSequence);
                else
                    CheckEndingByHairpin(ParticleObject);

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

            // [GUARD 2026-12] ADDED - the list of free nucleotides of RNA was read WITHOUT being checked, exactly as in the start of
            // transcription, so a ribosome next to no free nucleotide read past the end of an empty list.
            if (LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity.empty() == true || LocalParticlesIndexesChosenForReaction.size() < 2)
                return false;

            // NOT YET DONE, and deliberately left as it was: on the decision of the author the particle of the protein being built should be
            // CREATED here out of the first amino acid, brought by a charged transfer RNA, instead of being looked for in the cytoplasm. That
            // cannot be written inside this function as the code now stands, because this class descends from
            // CellEngineChemicalReactionsInBasicSimulationSpace and has no way to write a voxel: writing a voxel belongs to the space itself,
            // and it is done differently in the voxel space and in the space of full atoms. It needs ONE virtual method on the base class,
            // which each space answers in its own way, and then the three lines here become straightforward.
            ParticleObject.AddNewLinkToParticle(&GetParticleFromUniqueId(LocalParticlesIndexesChosenForReaction[1].first));
            ParticleObject.AddNewLinkToParticle(&GetParticleFromUniqueId(LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity[0]));

            SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(*ParticleObject.LinkedParticlesPointersList[0], ParticleObject, 2, 2, 1, *ParticleObject.LinkedParticlesPointersList[1], ParticleObject, 2, 2, 1);
        }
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

        auto& ParticleObject = GetParticleFromUniqueId(ParticlesIndexesChosenForReaction[0].first);

        // [GUARD 2026-12] ADDED - a ribosome can only CONTINUE a translation which it has already STARTED. The start reaction is what gives
        // it its two links: the first to the protein which is being built and the second to the RNA which is being read. Without that the
        // two accesses below reach past the end of an empty list and the program stops with a segmentation fault, which is what happened as
        // soon as these reactions were really executed for the first time. A pointer in the list can also be null, which is checked too.
        if (ParticleObject.LinkedParticlesPointersList.size() < 2 || ParticleObject.LinkedParticlesPointersList[0] == nullptr || ParticleObject.LinkedParticlesPointersList[1] == nullptr)
            return false;

        // [STALE LINK 2026-12] ADDED - a link is a RAW POINTER to another particle, and a particle can be moved or removed while the pointer
        // still holds its old address. Such a pointer is not null and cannot be told apart from a good one by looking at it, so reading
        // through it stops the program, which is exactly what happened as soon as this reaction began to be matched. Every particle knows
        // its own unique number, so the pointer is checked against the particle which that number really belongs to now: if they are not the
        // same particle the link is stale and the reaction does not go on.
        const auto PointerStillLeadsToTheSameParticle = [this](const Particle* const PointerToParticleOfLink)
        {
            try
            {
                return &GetParticleFromUniqueId(PointerToParticleOfLink->ParticleUniqueId) == PointerToParticleOfLink;
            }
            catch (...)
            {
                return false;
            }
        };

        if (PointerStillLeadsToTheSameParticle(ParticleObject.LinkedParticlesPointersList[0]) == false || PointerStillLeadsToTheSameParticle(ParticleObject.LinkedParticlesPointersList[1]) == false)
            return false;

        if (CellEngineConfigDataObject.RNAInOneParticle == false)
        {
        }
        else
        {
            const std::string& SequenceOfRNABeingRead = ParticleObject.LinkedParticlesPointersList[1]->SequenceStr;
            const std::size_t PositionOfCodonInSequence = RNAStartSequence.length() + ParticleObject.LinkedParticlesPointersList[1]->PositionInSequence;

            // the RNA can be shorter than the position which has been reached, and then there is no next codon to read and the translation
            // simply has nothing more to add
            if (PositionOfCodonInSequence + 3 > SequenceOfRNABeingRead.length())
                return false;

            auto Codon = ParticleObject.LinkedParticlesPointersList[1]->SequenceStr.substr(RNAStartSequence.length() + ParticleObject.LinkedParticlesPointersList[1]->PositionInSequence, 3);

            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("Codon = " << Codon << " " << ParticleObject.LinkedParticlesPointersList[1]->PositionInSequence));)

            const auto ChosentRNAChargedIterator = ranges::find_if(LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity, [this, Codon](const UniqueIdUInt64Type &tRNAParticleUniqueId){ return CellEngineAminoAcidsManagerObject.IstRNAChargedWithAminoAcidForCodon(GetParticleFromUniqueId(tRNAParticleUniqueId).ParticleKindId, Codon); });

            if (ChosentRNAChargedIterator != LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity.end())
            {
                ParticleObject.LinkedParticlesPointersList[0]->SequenceStr += Codon;
                ParticleObject.LinkedParticlesPointersList[1]->PositionInSequence += 3;

                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("SequenceStr = " << ParticleObject.LinkedParticlesPointersList[0]->SequenceStr));)

                SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(ParticleObject, *ParticleObject.LinkedParticlesPointersList[1], 2, 2, 1, ParticleObject, *ParticleObject.LinkedParticlesPointersList[1], 2, 2, 1);
                ListOfCentersType Centers;
                vector<Particle> ParticlesBackup;
                EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction(*ChosentRNAChargedIterator, Centers, ParticlesBackup);

                SequenceOfLettersToCheckFinishSequence = ParticleObject.LinkedParticlesPointersList[0]->SequenceStr;
            }
            #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
            else
                LoggersManagerObject.Log(STREAM("trna not found - " << LocalThreadParticlesInProximityObject.NucleotidesFreeFoundInProximity.size()));
            #endif
        }

        if (SequenceOfLettersToCheckFinishSequence.length() > 0 && SequenceOfLettersToCheckFinishSequence.size() % 3 == 0)
            if (CellEngineUseful::IsIn(SequenceOfLettersToCheckFinishSequence.substr(SequenceOfLettersToCheckFinishSequence.length() - 3, 3), { "UAG", "UAA", "UGA" }))
            {
                ParticleObject.LinkedParticlesPointersList.clear();

                DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("DETACHED FROM RNA AND PROTEIN AFTER PROCESS OF TRANSLATION"));)
            }
    }
    CATCH("executing ribosome continue dna translation special reaction function")

    return false;
}

