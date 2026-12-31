
#include <unordered_set>

#include "CellEngineMacros.h"
#include "CellEngineDataFile.h"
#include "CellEngineConstants.h"
#include "CellEngineParticle.h"
#include "CellEngineAminoAcids.h"

#include "CellEngineSimulationExecutionMeasureTimeStatisticsData.h"

#include "CellEngineParticlesKindsManager.h"
#include "CellEngineChemicalReactionsInSimulationSpace.h"

using namespace std;

void CellEngineChemicalReactionsInSimulationSpace::RemoveParticle(const UniqueIdUInt64Type ParticleUniqueId, const bool ClearVoxels, const bool CountAllParticlesBool, const bool PrintLogs)
{
    try
    {
        #if defined(SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION) || defined(SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION)
        const bool NotFoundParticle2 = Particles[CurrentSectorPos.PosX][CurrentSectorPos.PosY][CurrentSectorPos.PosZ].Particles.contains(ParticleUniqueId);
        #endif

        Particle& ParticleObject = GetParticleFromUniqueId(ParticleUniqueId);

        #if defined(SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION) || defined(SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION)
        const bool NotFoundParticle1 = Particles[CurrentSectorPos.PosX][CurrentSectorPos.PosY][CurrentSectorPos.PosZ].Particles.contains(ParticleUniqueId);
        UnsignedInt NumberOfAllParticlesBeforeRemoval;
        if (CountAllParticlesBool == true)
            NumberOfAllParticlesBeforeRemoval = CellEngineDataFileObjectPointer->GetNumberOfAllParticles();
        else
            NumberOfAllParticlesBeforeRemoval = CellEngineDataFileObjectPointer->GetNumberOfAllParticlesInSector(CurrentSectorPos);
        if (PrintLogs == true)
        {
            LoggersManagerObject.LogOnlyToFilesUnconditional(STREAM("NUMBER OF ALL PARTICLES BEFORE REMOVAL = " << NumberOfAllParticlesBeforeRemoval << " Particle to be removed has index = " << ParticleObject.ParticleUniqueId << " " << ParticleUniqueId << " NOT FOUND PARTICLE = " << NotFoundParticle1 << " " << NotFoundParticle2));
            LoggersManagerObject.LogOnlyToConsoleUnconditional(STREAM("NUMBER OF ALL PARTICLES BEFORE REMOVAL = " << NumberOfAllParticlesBeforeRemoval << " Particle to be removed has index = " << ParticleObject.ParticleUniqueId << " " << ParticleUniqueId << " NOT FOUND PARTICLE = " << NotFoundParticle1 << " " << NotFoundParticle2));
        }
        #endif

        CutDNAPrev(&ParticleObject);
        CutDNANext(&ParticleObject);
        SeparateTwoPairedDNANucleotides(&ParticleObject);
        DeleteLinkedParticlesPointersList(ParticleObject);
        ClearSpaceForParticle(ParticleObject, ClearVoxels);

        const UnsignedInt NumberOfRemovedParticelAfterErase = GetParticles().erase(ParticleUniqueId);

        #if defined(SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION) || defined(SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION)
        UnsignedInt NumberOfAllParticlesAfterRemoval;
        if (CountAllParticlesBool == true)
            NumberOfAllParticlesAfterRemoval = CellEngineDataFileObjectPointer->GetNumberOfAllParticles();
        else
            NumberOfAllParticlesAfterRemoval = CellEngineDataFileObjectPointer->GetNumberOfAllParticlesInSector(CurrentSectorPos);
        const UnsignedInt DifferenceOfAllParticlesBeforeAndAfterRemoval = NumberOfAllParticlesBeforeRemoval - NumberOfAllParticlesAfterRemoval;
        if (PrintLogs == true)
        {
            LoggersManagerObject.LogOnlyToFilesUnconditional(STREAM("NUMBER OF ALL PARTICLES AFTER REMOVAL = " << NumberOfAllParticlesBeforeRemoval << " " << NumberOfAllParticlesAfterRemoval << " DIFFERENCE = " << DifferenceOfAllParticlesBeforeAndAfterRemoval << " " << NumberOfRemovedParticelAfterErase << " Particle to be removed has index = " << ParticleObject.ParticleUniqueId << " " << ParticleUniqueId));
            LoggersManagerObject.LogOnlyToConsoleUnconditional(STREAM("NUMBER OF ALL PARTICLES AFTER REMOVAL = " << NumberOfAllParticlesBeforeRemoval << " " << NumberOfAllParticlesAfterRemoval << " DIFFERENCE = " << DifferenceOfAllParticlesBeforeAndAfterRemoval << " " << NumberOfRemovedParticelAfterErase <<  " Particle to be removed has index = " << ParticleObject.ParticleUniqueId << " " << ParticleUniqueId));
        }
        #endif
    }
    CATCH("removing particle")
}

void CellEngineChemicalReactionsInSimulationSpace::MakingZeroSizeForContainersForFoundParticlesInProximity()
{
    try
    {
        LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity.clear();
        LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity.clear();

        LocalThreadParticlesInProximityObject.NucleotidesWithFreeNextEndingsFoundInProximity.clear();
        LocalThreadParticlesInProximityObject.NucleotidesWithFreePrevEndingsFoundInProximity.clear();
        LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity.clear();
        LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity.clear();

        LocalThreadParticlesInProximityObject.NucleotidesFreeFoundInProximity.clear();
        LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity.clear();
    LocalThreadParticlesInProximityObject.RNANucleotidesEmptyAndFreeFoundInProximity.clear();
        LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.clear();

        LocalThreadParticlesInProximityObject.DNANucleotidesFullFreeFoundInProximity.clear();
        LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity.clear();

        LocalThreadParticlesInProximityObject.tRNAUnchargedFoundInProximity.clear();
        LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity.clear();
    }
    CATCH("making zero size for containers for found particles in proximity")
}

// [VOXEL THREADS 2026-12] NEW (refactoring): nucleotides of DNA or RNA with a free ending (no next or no previous nucleotide) found in proximity
void CellEngineChemicalReactionsInSimulationSpace::SaveFoundNucleotidesWithFreeEndingsInProximity(const UnsignedInt ParticleUniqueId, const Particle& ParticleObject)
{
    if (CellEngineUseful::IsDNAorRNA(ParticleObject.ParticleKindId) && ParticleObject.Next == nullptr && ParticleObject.Prev != nullptr)
        LocalThreadParticlesInProximityObject.NucleotidesWithFreeNextEndingsFoundInProximity.emplace_back(ParticleUniqueId);
    if (CellEngineUseful::IsDNAorRNA(ParticleObject.ParticleKindId) && ParticleObject.Prev == nullptr && ParticleObject.Next != nullptr)
        LocalThreadParticlesInProximityObject.NucleotidesWithFreePrevEndingsFoundInProximity.emplace_back(ParticleUniqueId);

    if (CellEngineUseful::IsDNA(ParticleObject.ParticleKindId) && ParticleObject.Next == nullptr && ParticleObject.Prev != nullptr)
        LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity.emplace_back(ParticleUniqueId);
    if (CellEngineUseful::IsDNA(ParticleObject.ParticleKindId) && ParticleObject.Prev == nullptr && ParticleObject.Next != nullptr)
        LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity.emplace_back(ParticleUniqueId);
}

// [VOXEL THREADS 2026-12] NEW (refactoring): free nucleotides and nucleotides of RNA found in proximity - with RNA in one particle an RNA particle is recognized
// by its starting sequence, without it every nucleotide without next and previous is free
void CellEngineChemicalReactionsInSimulationSpace::SaveFoundFreeNucleotidesAndRNANucleotidesInProximity(const UnsignedInt ParticleUniqueId, const Particle& ParticleObject)
{
    if (CellEngineConfigDataObject.RNAInOneParticle == false)
    {
        if (CellEngineUseful::IsDNAorRNA(ParticleObject.ParticleKindId) && ParticleObject.Next == nullptr && ParticleObject.Prev == nullptr)
        {
            LocalThreadParticlesInProximityObject.NucleotidesFreeFoundInProximity.emplace_back(ParticleUniqueId);
            LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity.emplace_back(ParticleUniqueId);
        }
        if (CellEngineUseful::IsRNA(ParticleObject.ParticleKindId))
            LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.emplace_back(ParticleUniqueId);
    }
    else
    {
        // [TRANSLATION BEGINS AS IT DOES IN NATURE 2026-12] CHANGED - WHICH RNA A RIBOSOME IS ALLOWED TO READ.
        //
        // Before, an RNA went on this list only if its letters began with an invented marker of eight letters, ACGUACGU. Not one RNA of this
        // cell ever begins with it: the ones the generation places carry the letters of their own gene, and the ones transcription writes carry
        // the complement of the DNA. The list was therefore always empty and translation could never begin, whatever else stood near the
        // ribosome. Now an RNA goes on the list if a ribosome could really begin to read it - either because the RNA begins with the first codon
        // of a protein, or because it carries the stretch which the ribosome holds on to with a first codon a few letters behind it.
        if (CellEngineUseful::IsRNA(ParticleObject.ParticleKindId) == true)
        {
            if (CellEngineConfigDataObject.RecognizeStartOfTranslationByShineDalgarnoAndStartCodon == false)
            {
                if (ParticleObject.SequenceStr.substr(0, RNAStartSequence.length()) == RNAStartSequence)
                    LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity.emplace_back(ParticleUniqueId);
            }
            else
            {
                UnsignedInt PositionWhereTranslationBegins = 0;

                if (CellEngineUseful::FindWhereTranslationMayBeginInRNA(ParticleObject.SequenceStr, CellEngineConfigDataObject.SequenceOfShineDalgarno, CellEngineConfigDataObject.SmallestNumberOfLettersOfShineDalgarnoWhichMustFit, CellEngineConfigDataObject.SmallestDistanceFromShineDalgarnoToStartCodon, CellEngineConfigDataObject.GreatestDistanceFromShineDalgarnoToStartCodon, CellEngineConfigDataObject.GreatestNumberOfLettersToSearchForStartOfTranslation, PositionWhereTranslationBegins) == true)
                    LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity.emplace_back(ParticleUniqueId);
            }
        }
        // [AN EMPTY RNA TO BEGIN A TRANSCRIPTION WITH 2026-12] ADDED - an RNA with no letters in it and nothing linked to it is a particle which
        // a polymerase may take as the beginning of a new RNA. See the note at the list in the structure.
        if (CellEngineUseful::IsRNA(ParticleObject.ParticleKindId) && ParticleObject.SequenceStr.empty() == true && ParticleObject.GetNumberOfLinkedParticles() == 0)
            LocalThreadParticlesInProximityObject.RNANucleotidesEmptyAndFreeFoundInProximity.emplace_back(ParticleUniqueId);
        if (CellEngineUseful::IsDNA(ParticleObject.ParticleKindId) && ParticleObject.Next == nullptr && ParticleObject.Prev == nullptr)
            LocalThreadParticlesInProximityObject.NucleotidesFreeFoundInProximity.emplace_back(ParticleUniqueId);
        if (CellEngineUseful::IsRNA(ParticleObject.ParticleKindId))
            LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.emplace_back(ParticleUniqueId);
    }

    if (CellEngineUseful::IsFreeDNANucleotide(ParticleObject.ParticleKindId) == true)
        LocalThreadParticlesInProximityObject.DNANucleotidesFullFreeFoundInProximity.emplace_back(ParticleUniqueId);
    if (CellEngineUseful::IsFreeRNANucleotide(ParticleObject.ParticleKindId) == true)
        LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity.emplace_back(ParticleUniqueId);
}

// [VOXEL THREADS 2026-12] NEW (refactoring): transfer RNA found in proximity - charged with an amino acid or uncharged
void CellEngineChemicalReactionsInSimulationSpace::SaveFoundTransferRNAInProximity(const UnsignedInt ParticleUniqueId, const Particle& ParticleObject)
{
    if (CellEngineAminoAcidsManagerObject.IstRNAUncharged(ParticleObject.ParticleKindId) == true)
        LocalThreadParticlesInProximityObject.tRNAUnchargedFoundInProximity.emplace_back(ParticleUniqueId);
    if (CellEngineAminoAcidsManagerObject.IstRNACharged(ParticleObject.ParticleKindId) == true)
        LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity.emplace_back(ParticleUniqueId);
}

void CellEngineChemicalReactionsInSimulationSpace::UpdateFoundNucleotidesForFoundParticlesInProximity(const UnsignedInt ParticleUniqueId)
{
    try
    {
        const Particle& ParticleObject = GetParticleFromUniqueId(ParticleUniqueId);

        SaveFoundNucleotidesWithFreeEndingsInProximity(ParticleUniqueId, ParticleObject);
        SaveFoundFreeNucleotidesAndRNANucleotidesInProximity(ParticleUniqueId, ParticleObject);
        SaveFoundTransferRNAInProximity(ParticleUniqueId, ParticleObject);

        // [VOXEL THREADS 2026-12] FIX (ERROR 1 OF 5 - particle kind counted twice): this function is called only from SaveParticleFoundInProximity,
        // which counts the particle itself - with UpdateNucleotides == true every particle was counted twice, so IsChemicalReactionPossible accepted
        // e.g. A + A -> ... when only one A was found (the reaction was drawn, then it could not choose 2 particles - a wasted draw, lower rates of possible reactions).
        // Before: LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity[ParticleObject.ParticleKindId]++;
    }
    CATCH("updating found nucleotides for found particles in proximity")
}

void CellEngineChemicalReactionsInSimulationSpace::SaveParticleFoundInProximity(const UniqueIdUInt64Type ParticleUniqueId, MainSetType<UnsignedInt>& FoundParticleUniqueIdes, const bool UpdateNucleotides)
{
    try
    {
        if (FoundParticleUniqueIdes.contains(ParticleUniqueId) == false)
        {
            const auto start_time = chrono::high_resolution_clock::now();

            LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity.emplace_back(ParticleUniqueId);

            const Particle& ParticleFromUniqueId = GetParticleFromUniqueId(ParticleUniqueId);

            if (UpdateNucleotides == true)
                UpdateFoundNucleotidesForFoundParticlesInProximity(ParticleUniqueId);

            LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity[ParticleFromUniqueId.ParticleKindId]++;

            FoundParticleUniqueIdes.insert(ParticleUniqueId);

            const auto stop_time = chrono::high_resolution_clock::now();

            CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForSavingFoundParticles += chrono::duration(stop_time - start_time);
        }
    }
    CATCH("saving particle found in proximity")
}

bool CellEngineChemicalReactionsInSimulationSpace::FindParticlesInProximityOfSimulationSpaceForSelectedSpace(const bool UpdateNucleotides, const UnsignedInt StartXPosParam, const UnsignedInt StartYPosParam, const UnsignedInt StartZPosParam, const UnsignedInt SizeXParam, const UnsignedInt SizeYParam, const UnsignedInt SizeZParam)
{
    try
    {
        MainSetType<UnsignedInt> FoundParticleUniqueIdes;

        MakingZeroSizeForContainersForFoundParticlesInProximity();

        // [VOXEL THREADS 2026-12] FIX (ERROR 2 OF 5 - SizeY instead of SizeZ): the size of the searched space in Z was SizeYParam
        // (no difference for cubic sectors; wrong neighbours for particles with different sizes in Y and Z and for non-cubic sectors).
        // Before: FindParticlesInProximityInSimulationSpaceForSelectedLocalSpace(FoundParticleUniqueIdes, UpdateNucleotides, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeYParam);
        FindParticlesInProximityInSimulationSpaceForSelectedLocalSpace(FoundParticleUniqueIdes, UpdateNucleotides, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam);

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM(endl << "Number of Particles Kinds Found In Proximity = " << LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity.size()));)

        if (LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity.empty() == false)
        {
            if constexpr (AdditionalSortParticlesInProximityByCapacity == true)
                ranges::sort(LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity, [this](const UnsignedInt PK1, const UnsignedInt PK2) { return GetParticleFromUniqueId(PK1).ListOfVoxels.size() > GetParticleFromUniqueId(PK2).ListOfVoxels.size(); });

            DEBUG_LOG_CHEMICAL_REACTION(PrintInformationAboutFoundParticlesInProximity(CurrentParallelTaskPos);)
        }
        else
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM(endl << "No particle found in proximity"));)
            return false;
        }

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("Looking for particles in proximity done"));)
    }
    CATCH("finding particles in proximity of simulation space for selected space")

    return true;
}

void CellEngineChemicalReactionsInSimulationSpace::PrintInformationAboutFoundParticlesInProximity(const ParallelTaskPosType& CurrentThreadPos)
{
    try
    {
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM(endl << "ParticlesSortedByCapacityFoundInParticlesProximity List"));)
        for (const auto& LocalParticleUniqueIdObjectToWrite : LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity)
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("ParticleUniqueId = " << to_string(LocalParticleUniqueIdObjectToWrite) << " ParticleKindId = " << to_string(GetParticleFromUniqueId(LocalParticleUniqueIdObjectToWrite).ParticleKindId) << " NUCLEOTIDE = " << ((CellEngineUseful::IsDNAorRNA(GetParticleFromUniqueId(LocalParticleUniqueIdObjectToWrite).ParticleKindId) == true) ? CellEngineUseful::GetLetterFromChainIdForDNAorRNA(GetParticleFromUniqueId(LocalParticleUniqueIdObjectToWrite).ChainId) : '0') << " GENOME INDEX = " << GetParticleFromUniqueId(LocalParticleUniqueIdObjectToWrite).GenomeIndex));)
        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM(endl << "ParticlesKindsFoundInProximity List"));)
        for (const auto& [LocalParticleKindObjectToWriteFirst, LocalParticleKindObjectToWriteSecond] : LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity)
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM("ParticleKind ParticleKindId = " << to_string(LocalParticleKindObjectToWriteFirst) << " in quantity = " << to_string(LocalParticleKindObjectToWriteSecond)));)
        }
    }
    CATCH("printing information found particles in proximity")
}

