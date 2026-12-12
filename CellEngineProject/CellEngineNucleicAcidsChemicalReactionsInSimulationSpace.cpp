
#include "CellEngineNucleicAcidsChemicalReactionsInSimulationSpace.h"

constexpr UnsignedInt LengthOfTemplateForRNA = 32;

tuple<vector<ChainIdUInt16Type>, string> CellEngineNucleicAcidsChemicalReactionsInSimulationSpace::GetNucleotidesSequenceInBothDirections(const std::vector<UniqueIdUInt64Type>& NucleotidesFoundInProximity, const UnsignedInt SizeOfLoop)
{
    string TemplateSequenceStr;

    vector<ChainIdUInt16Type> TemplateSequence;

    try
    {
        UnsignedInt NucleotidesFoundInProximityCounter = 0;

        while (TemplateSequenceStr.empty() == true && NucleotidesFoundInProximityCounter < SizeOfLoop)
        {
            auto [ParticlePtrNext, ParticlePtrPrevNext, NucleotidesCounterNext, NucleotidesSequenceToCompareStringNext, NucleotidesSequenceToCompareVectorNext] = GetNucleotidesSequence(&Particle::Next, LengthOfTemplateForRNA, GetParticleFromUniqueId(NucleotidesFoundInProximity[NucleotidesFoundInProximityCounter]), true, true, [](const Particle *){ return true; });
            auto [ParticlePtrBack, ParticlePtrBackNext, NucleotidesCounterBack, NucleotidesSequenceToCompareStringBack, NucleotidesSequenceToCompareVectorBack] = GetNucleotidesSequence(&Particle::Prev, LengthOfTemplateForRNA, GetParticleFromUniqueId(NucleotidesFoundInProximity[NucleotidesFoundInProximityCounter]), true, true, [](const Particle *){ return true; });

            ranges::reverse(NucleotidesSequenceToCompareVectorBack);
            TemplateSequence = NucleotidesSequenceToCompareVectorBack;
            TemplateSequence.insert(end(TemplateSequence), begin(NucleotidesSequenceToCompareVectorNext), end(NucleotidesSequenceToCompareVectorNext));
            for (auto &Nucleotide: TemplateSequence)
                Nucleotide = CellEngineUseful::GetPairedChainIdForDNAorRNA(Nucleotide);

            ranges::reverse(NucleotidesSequenceToCompareStringBack);
            TemplateSequenceStr = NucleotidesSequenceToCompareStringBack + NucleotidesSequenceToCompareStringNext;
            for (auto &TemplateSequenceNucleotideChar: TemplateSequenceStr)
                TemplateSequenceNucleotideChar = CellEngineUseful::GetLetterFromChainIdForDNAorRNA(CellEngineUseful::GetPairedChainIdForDNAorRNA(CellEngineUseful::GetChainIdFromLetterForDNAorRNA(TemplateSequenceNucleotideChar)));

            NucleotidesFoundInProximityCounter++;
        }
    }
    CATCH("getting nucleotides sequence in both directions")

    return { TemplateSequence, TemplateSequenceStr };
}

tuple<vector<ChainIdUInt16Type>, string> CellEngineNucleicAcidsChemicalReactionsInSimulationSpace::GetNucleotidesSequenceFromRNAInOneParticle(const std::vector<UniqueIdUInt64Type>& NucleotidesFoundInProximity, const UnsignedInt SizeOfLoop)
{
    string TemplateSequenceStr;

    vector<ChainIdUInt16Type> TemplateSequence;

    try
    {
        TemplateSequenceStr = GetParticleFromUniqueId(*LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.begin()).SequenceStr;

        for (auto &TemplateSequenceNucleotideChar: TemplateSequenceStr)
            TemplateSequenceNucleotideChar = CellEngineUseful::GetLetterFromChainIdForDNAorRNA(CellEngineUseful::GetPairedChainIdForDNAorRNA(CellEngineUseful::GetChainIdFromLetterForDNAorRNA(TemplateSequenceNucleotideChar)));

        for (const auto &TemplateSequenceNucleotideChar: TemplateSequenceStr)
            TemplateSequence.emplace_back(CellEngineUseful::GetChainIdFromLetterForDNAorRNA(TemplateSequenceNucleotideChar));
    }
    CATCH("getting nucleotides sequence in both directions")

    return { TemplateSequence, TemplateSequenceStr };
}

bool CellEngineNucleicAcidsChemicalReactionsInSimulationSpace::CompareFitnessOfDNASequenceByNucleotidesLoop(const ComparisonType TypeOfComparison, const ParticleKindForChemicalReaction& ParticleKindForReactionObject, Particle& ParticleObjectTestedForReaction)
{
    bool FoundSequenceNotFit = false;
    bool SpecialCompareFunctionResult = true;

    DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("CHECK DNA STRING"));)

    try
    {
        string TemplateSequenceStr = ParticleKindForReactionObject.SequenceStr;

        if (TemplateSequenceStr == "ANY")
        {
            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("DNA SEQUENCE FOUND = ANY => ParticleKindForReactionObject.ParticleKindId = " << to_string(ParticleKindForReactionObject.ParticleKindId)));)
            return true;
        }

        vector<ChainIdUInt16Type> TemplateSequence = ParticleKindForReactionObject.Sequence;

        const string OriginalTemplateRNASequenceStr;

        if (TemplateSequenceStr == "RNA")
            if (LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.empty() == false)
            {
                if (CellEngineConfigDataObject.RNAInOneParticle == false)
                    tie(TemplateSequence, TemplateSequenceStr) = GetNucleotidesSequenceInBothDirections(LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity, LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.size());
                else
                    tie(TemplateSequence, TemplateSequenceStr) = GetNucleotidesSequenceFromRNAInOneParticle(LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity, LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.size());

                if (TemplateSequenceStr.empty() == true)
                    return false;
            }

        auto [ParticlePtr, ParticlePtrPrev, NucleotidesCounter, NucleotidesSequenceToCompareString, NucleotidesSequenceToCompareVector] = GetNucleotidesSequence(&Particle::Next, TemplateSequenceStr.length(), ParticleObjectTestedForReaction, true, true, [](const Particle*){ return true; });

        DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.LogUnconditional(STREAM("DNA SEQUENCE COMPARE = #" << NucleotidesSequenceToCompareString << "#" << TemplateSequenceStr << "#" << OriginalTemplateRNASequenceStr << "#" << to_string(ParticleKindForReactionObject.ParticleKindId)));)

        if (TypeOfComparison == ComparisonType::ByVectorLoop)
            CellEngineUseful::CompareSequences(TemplateSequence, NucleotidesSequenceToCompareVector, FoundSequenceNotFit, false);
        else
        if (TypeOfComparison == ComparisonType::ByString)
            FoundSequenceNotFit = !(NucleotidesSequenceToCompareString == TemplateSequenceStr);

        #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
        if (FoundSequenceNotFit == false)
            LoggersManagerObject.LogUnconditional(STREAM(terminal_colors_utils::green << "DNA SEQUENCE FOUND FIT" << terminal_colors_utils::white));
        #endif

        if (FoundSequenceNotFit == false)
            if (ParticleKindForReactionObject.SpecialCompareFunction != nullptr)
                SpecialCompareFunctionResult = ParticleKindForReactionObject.SpecialCompareFunction(ParticleObjectTestedForReaction.GenomeIndex);
    }
    CATCH("comparing fitness of dna sequence by nucleotides loop")

    return !FoundSequenceNotFit && SpecialCompareFunctionResult;
}