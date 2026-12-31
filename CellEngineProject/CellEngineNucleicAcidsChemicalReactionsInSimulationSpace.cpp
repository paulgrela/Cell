
#include <algorithm>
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

// [AD 4 2026-12] TESTS THE SECOND SIGNATURE, WHICH MUST STAND BEFORE THE FIRST ONE ON THE SAME STRAND.
//
// How it is done, step by step. The particle given here is the first letter of the box which has already been found. The chain of nucleotides
// is walked BACKWARDS from it, by Prev, for as many letters as separate the beginning of the earlier box from the beginning of this one, plus
// the length of the earlier box itself. Walking backwards gives the letters in the opposite order to the one they have in the genome, so the
// stretch which belongs to the earlier box is taken from the end of what was read and turned round again. The distance between the two boxes of
// a real promoter is not the same to the letter in every promoter, so the whole test is repeated for the distance itself and for a few letters
// nearer and further, and one single fit is enough.
bool CellEngineNucleicAcidsChemicalReactionsInSimulationSpace::CompareFitnessOfSecondSequenceStandingBeforeTheFirst(const ParticleKindForChemicalReaction& ParticleKindForReactionObject, Particle& ParticleObjectTestedForReaction)
{
    const UnsignedInt LengthOfSecondSequence = ParticleKindForReactionObject.SecondSequenceStr.length();

    if (LengthOfSecondSequence == 0)
        return true;

    const UnsignedInt GreatestDistanceToRead = ParticleKindForReactionObject.NumberOfLettersFromStartOfSecondSequenceToStartOfFirst + ParticleKindForReactionObject.NumberOfLettersTheDistanceMayDifferBy;

    if (GreatestDistanceToRead == 0)
        return true;

    // Read backwards once, as far as the furthest distance which is allowed, and then try every allowed distance inside what was read.
    // The walk gives back the letter of the particle it starts from as the FIRST letter, so to reach a letter which lies this many letters
    // before it, one letter more than that distance has to be read.
    const auto [ParticlePtr, ParticlePtrPrev, NucleotidesCounter, LettersReadBackwards, LettersReadBackwardsAsVector] = GetNucleotidesSequence(&Particle::Prev, GreatestDistanceToRead + 1, ParticleObjectTestedForReaction, true, true, [](const Particle*){ return true; });

    if (LettersReadBackwards.length() < ParticleKindForReactionObject.NumberOfLettersFromStartOfSecondSequenceToStartOfFirst + 1)
        return false;

    const UnsignedInt SmallestDistanceToTry = ParticleKindForReactionObject.NumberOfLettersFromStartOfSecondSequenceToStartOfFirst > ParticleKindForReactionObject.NumberOfLettersTheDistanceMayDifferBy ? ParticleKindForReactionObject.NumberOfLettersFromStartOfSecondSequenceToStartOfFirst - ParticleKindForReactionObject.NumberOfLettersTheDistanceMayDifferBy : LengthOfSecondSequence;

    for (UnsignedInt DistanceToTry = SmallestDistanceToTry; DistanceToTry <= GreatestDistanceToRead; DistanceToTry++)
    {
        if (DistanceToTry + 1 < LengthOfSecondSequence || DistanceToTry + 1 > LettersReadBackwards.length())
            continue;

        // the letter which lies DistanceToTry letters before the first box sits at that very place in what was read backwards, and the box runs
        // from there towards the first box, so it has to be turned round to be read in the order of the genome
        std::string LettersOfTheEarlierBox = LettersReadBackwards.substr(DistanceToTry - LengthOfSecondSequence + 1, LengthOfSecondSequence);

        std::ranges::reverse(LettersOfTheEarlierBox);

        bool FoundSecondSequenceNotFit = false;

        CellEngineUseful::CompareSequences(ParticleKindForReactionObject.SecondSequence, CellEngineUseful::ConvertStringSequenceToChainIdSequence(LettersOfTheEarlierBox), FoundSecondSequenceNotFit, false);

        if (FoundSecondSequenceNotFit == false)
            return true;
    }

    return false;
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

        // [AD 4 2026-12] the second signature is tested only once the first one fits, because walking the chain backwards costs time and most
        // places in the genome are thrown out by the first box already
        if (FoundSequenceNotFit == false && ParticleKindForReactionObject.SecondSequenceStr.empty() == false)
            if (CompareFitnessOfSecondSequenceStandingBeforeTheFirst(ParticleKindForReactionObject, ParticleObjectTestedForReaction) == false)
                FoundSequenceNotFit = true;

        if (FoundSequenceNotFit == false)
            if (ParticleKindForReactionObject.SpecialCompareFunction != nullptr)
                SpecialCompareFunctionResult = ParticleKindForReactionObject.SpecialCompareFunction(ParticleObjectTestedForReaction.GenomeIndex);
    }
    CATCH("comparing fitness of dna sequence by nucleotides loop")

    return !FoundSequenceNotFit && SpecialCompareFunctionResult;
}