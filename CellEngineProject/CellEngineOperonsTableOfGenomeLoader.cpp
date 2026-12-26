
#include <fstream>
#include <sstream>
#include <algorithm>
#include <unordered_set>

#include "CellEngineParticlesKindsManager.h"
#include "CellEngineOperonsTableOfGenomeLoader.h"

using namespace std;

// [OPERONS TABLE 2026-12] NEW FILE - see the header for what the table holds, where it comes from and what the tiers mean.

vector<string> CellEngineOperonsTableOfGenomeLoader::SplitLineIntoFields(const string& LineOfFile, const char Separator)
{
    vector<string> FieldsOfLine;
    FieldsOfLine.reserve(17);

    string FieldOfLine;
    istringstream StreamOfLine(LineOfFile);

    while (getline(StreamOfLine, FieldOfLine, Separator))
        FieldsOfLine.emplace_back(FieldOfLine);

    return FieldsOfLine;
}

TierOfOperonOfGenome CellEngineOperonsTableOfGenomeLoader::GetTierFromString(const string& TierStr)
{
    if (TierStr == "experimental")
        return TierOfOperonOfGenome::Experimental;
    if (TierStr == "mapped_intact")
        return TierOfOperonOfGenome::MappedIntact;
    if (TierStr == "mapped_truncated")
        return TierOfOperonOfGenome::MappedTruncated;

    return TierOfOperonOfGenome::Predicted;
}

KindOfEndOfOperonOfGenome CellEngineOperonsTableOfGenomeLoader::GetKindOfEndFromString(const string& KindOfEndStr)
{
    return KindOfEndStr == "terminator" ? KindOfEndOfOperonOfGenome::IntrinsicTerminator : KindOfEndOfOperonOfGenome::ProcessedByRibonuclease;
}

bool CellEngineOperonsTableOfGenomeLoader::ReadOneOperonFromFields(const vector<string>& FieldsOfLine, OperonOfGenomeFromTable& OperonObject)
{
    constexpr UnsignedInt NumberOfFieldsOfOneOperon = 17;

    if (FieldsOfLine.size() < NumberOfFieldsOfOneOperon)
        return false;

    try
    {
        OperonObject.OperonIdStr = FieldsOfLine[0];
        OperonObject.OnComplementStrand = (FieldsOfLine[1] == "-");
        OperonObject.PositionOfStart = stoull(FieldsOfLine[2]);
        OperonObject.PositionOfEnd = stoull(FieldsOfLine[3]);
        OperonObject.PositionOfTranscriptionStartSite = stoull(FieldsOfLine[4]);
        OperonObject.PositionOfTranscriptionTerminationSite = stoull(FieldsOfLine[5]);
        OperonObject.Tier = GetTierFromString(FieldsOfLine[6]);
        OperonObject.KindOfEnd = GetKindOfEndFromString(FieldsOfLine[7]);
        OperonObject.PositionOfBox10 = stoull(FieldsOfLine[8]);
        OperonObject.TierOfBox10Str = FieldsOfLine[9];
        OperonObject.Box10Str = FieldsOfLine[10];
        OperonObject.ConfidenceOfTerminatorInPercent = stoull(FieldsOfLine[11]);
        OperonObject.LengthOfStemOfTerminator = stoull(FieldsOfLine[12]);
        OperonObject.LengthOfLoopOfTerminator = stoull(FieldsOfLine[13]);
        OperonObject.LengthOfPolyUTractOfTerminator = stoull(FieldsOfLine[14]);

        OperonObject.LocusTagsOfGenes = SplitLineIntoFields(FieldsOfLine[16], ',');
    }
    catch (const exception&)
    {
        return false;
    }

    return true;
}

void CellEngineOperonsTableOfGenomeLoader::CountStatisticsOfOneOperon(const OperonOfGenomeFromTable& OperonObject)
{
    Statistics.NumberOfOperonsRead++;

    switch (OperonObject.Tier)
    {
        case TierOfOperonOfGenome::Experimental : Statistics.NumberOfOperonsExperimental++; break;
        case TierOfOperonOfGenome::MappedIntact : Statistics.NumberOfOperonsMappedIntact++; break;
        case TierOfOperonOfGenome::MappedTruncated : Statistics.NumberOfOperonsMappedTruncated++; break;

        default : break;
    }

    if (OperonObject.HasMeasuredBox10() == true)
        Statistics.NumberOfOperonsWithMeasuredBox10++;

    if (OperonObject.HasIntrinsicTerminator() == true)
        Statistics.NumberOfOperonsEndingAtIntrinsicTerminator++;
    else
        Statistics.NumberOfOperonsEndingAtProcessedEnd++;

    Statistics.NumberOfGenesCoveredByTable += OperonObject.LocusTagsOfGenes.size();
}

bool CellEngineOperonsTableOfGenomeLoader::ReadOperonsFromTableFile(const string& NameOfFileWithOperons)
{
    Operons.clear();
    Statistics = StatisticsOfOperonsTableOfGenome{};

    ifstream FileWithOperons(NameOfFileWithOperons);
    if (FileWithOperons.is_open() == false)
        return false;

    string LineOfFile;

    while (getline(FileWithOperons, LineOfFile))
    {
        while (LineOfFile.empty() == false && (LineOfFile.back() == '\r' || LineOfFile.back() == '\n'))
            LineOfFile.pop_back();

        // the comments which carry the provenance of the table, the blank lines and the line of the names of the columns
        if (LineOfFile.empty() == true || LineOfFile[0] == '#' || LineOfFile.compare(0, 9, "operon_id") == 0)
            continue;

        OperonOfGenomeFromTable OperonObject;

        if (ReadOneOperonFromFields(SplitLineIntoFields(LineOfFile, '\t'), OperonObject) == false)
        {
            Statistics.NumberOfLinesRejected++;

            continue;
        }

        CountStatisticsOfOneOperon(OperonObject);

        Operons.emplace_back(std::move(OperonObject));
    }

    return Operons.empty() == false;
}

// only the rows which carry a MEASURED element are written into the manager. A row of the tier mapped_intact has a real position for the
// end of its transcript but no promoter which was ever read, so it contributes a terminator and no promoter - and the predictor fills the
// promoter afterwards for exactly those operons.
// [VERIFIED AGAINST THE GENOME 2026-12] The former version of this function inserted a promoter at the position the table states and a
// terminator keyed by the IDENTIFIER of the operon. Both were wrong.
//
// The terminator was unusable: CellEngineNucleicAcidsComplexOperations looks a terminator up BY THE SEQUENCE OF ITS STEM, read forward
// from the polymerase, and an identifier of an operon can never equal a sequence of nucleotides, so not one of them could ever be found.
//
// The promoter was unreliable: measured against the genome, the hexamer of the table stands at the stated position for only 14 of the 41
// operons which carry a measured -10. The rest stand a few base pairs away, in two groups, at about +1 and at about -5, which is the
// inaccuracy left by mapping the coordinates of JCVI-Syn1.0 onto JCVI-syn3A. The hexamer is also held in the table in the orientation of
// the opposite strand, so it has to be compared against the reverse complement of the genome as well.
//
// So nothing is taken on trust any more. Each promoter and each terminator is SEARCHED FOR in the genome near the position the table
// states and is inserted ONLY when it is really found, at the position where it really stands. What cannot be found is counted and left
// out, because a promoter at a wrong position is worse than no promoter at all.
//
// The window has to stay narrow. A hexamer occurs by chance about every three hundred base pairs in a genome which is three quarters A
// and T, so a wide window would always find something and would prove nothing. Within eight base pairs the finding is sound; beyond that
// it would be fishing. A perfect stem of seven base pairs is far rarer, about one position in fifteen thousand, so a window of sixty base
// pairs is still safe for a terminator, and it is needed, because the site of termination in the table lies about twenty seven base pairs
// before the stem, or about seven after it.

std::string CellEngineOperonsTableOfGenomeLoader::GetReverseComplementOfSequence(const std::string& SequenceOfNucleotides)
{
    std::string SequenceReversedAndComplemented;
    SequenceReversedAndComplemented.reserve(SequenceOfNucleotides.size());

    for (auto LetterOfSequence = SequenceOfNucleotides.rbegin(); LetterOfSequence != SequenceOfNucleotides.rend(); ++LetterOfSequence)
        switch (*LetterOfSequence)
        {
            case 'A' : SequenceReversedAndComplemented += 'T'; break;
            case 'T' : SequenceReversedAndComplemented += 'A'; break;
            case 'C' : SequenceReversedAndComplemented += 'G'; break;
            case 'G' : SequenceReversedAndComplemented += 'C'; break;
            default  : SequenceReversedAndComplemented += *LetterOfSequence; break;
        }

    return SequenceReversedAndComplemented;
}

// the positions to try, nearest to the stated one first, so the nearest match wins and a chance match further away never hides it
bool CellEngineOperonsTableOfGenomeLoader::FindSequenceOfBox10NearPositionInGenome(const std::string& GenomeSequence, const std::string& SequenceOfBox10, const UnsignedInt PositionStated, const UnsignedInt MaximalDistanceToSearch, UnsignedInt& PositionFound)
{
    const std::string SequenceOfBox10ReversedAndComplemented = GetReverseComplementOfSequence(SequenceOfBox10);

    for (UnsignedInt Distance = 0; Distance <= MaximalDistanceToSearch; Distance++)
        for (const SignedInt SignOfDistance : { 1, -1 })
        {
            const SignedInt PositionToTry = static_cast<SignedInt>(PositionStated) + SignOfDistance * static_cast<SignedInt>(Distance);

            if (PositionToTry < 0 || static_cast<std::size_t>(PositionToTry) + SequenceOfBox10.size() > GenomeSequence.size())
                continue;

            const std::string SequenceOfGenome = GenomeSequence.substr(static_cast<std::size_t>(PositionToTry), SequenceOfBox10.size());

            if (SequenceOfGenome == SequenceOfBox10 || SequenceOfGenome == SequenceOfBox10ReversedAndComplemented)
            {
                PositionFound = static_cast<UnsignedInt>(PositionToTry);

                return true;
            }

            if (Distance == 0)
                break;
        }

    return false;
}

// a stem followed by a loop and then by the reverse complement of the stem is a hairpin, which is what makes an intrinsic terminator
bool CellEngineOperonsTableOfGenomeLoader::FindHairpinOfTerminatorNearPositionInGenome(const std::string& GenomeSequence, const UnsignedInt PositionStated, const UnsignedInt LengthOfStem, const UnsignedInt LengthOfLoop, const UnsignedInt MaximalDistanceToSearch, UnsignedInt& PositionOfStemFound, std::string& LeftStemFound, std::string& RightStemFound)
{
    for (UnsignedInt Distance = 0; Distance <= MaximalDistanceToSearch; Distance++)
        for (const SignedInt SignOfDistance : { 1, -1 })
        {
            const SignedInt PositionToTry = static_cast<SignedInt>(PositionStated) + SignOfDistance * static_cast<SignedInt>(Distance);

            if (PositionToTry < 0 || static_cast<std::size_t>(PositionToTry) + 2 * LengthOfStem + LengthOfLoop > GenomeSequence.size())
                continue;

            const std::string LeftStem = GenomeSequence.substr(static_cast<std::size_t>(PositionToTry), LengthOfStem);
            const std::string RightStem = GenomeSequence.substr(static_cast<std::size_t>(PositionToTry) + LengthOfStem + LengthOfLoop, LengthOfStem);

            if (GetReverseComplementOfSequence(LeftStem) == RightStem)
            {
                PositionOfStemFound = static_cast<UnsignedInt>(PositionToTry);
                LeftStemFound = LeftStem;
                RightStemFound = RightStem;

                return true;
            }

            if (Distance == 0)
                break;
        }

    return false;
}

void CellEngineOperonsTableOfGenomeLoader::FillPromotersAndTerminatorsOfParticlesKindsManager(const std::string& GenomeSequence) const
{
    constexpr UnsignedInt MaximalDistanceToSearchForBox10 = 8;
    constexpr UnsignedInt MaximalDistanceToSearchForHairpin = 60;
    constexpr UnsignedInt MinimalLengthOfStemOfTerminator = 4;

    if (GenomeSequence.empty() == true)
    {
        LoggersManagerObject.Log(STREAM("TABLE OF OPERONS: the genome has not been read, so no promoter and no terminator can be verified and none is inserted"));

        return;
    }

    UnsignedInt NumberOfPromotersVerified = 0, NumberOfPromotersNotFound = 0, NumberOfPromotersAtTheStatedPosition = 0;
    UnsignedInt NumberOfTerminatorsVerified = 0, NumberOfTerminatorsNotFound = 0;

    for (const auto& OperonObject : Operons)
    {
        if (OperonObject.HasMeasuredBox10() == true && OperonObject.Box10Str.empty() == false)
        {
            UnsignedInt PositionOfBox10Found = 0;

            if (FindSequenceOfBox10NearPositionInGenome(GenomeSequence, OperonObject.Box10Str, OperonObject.PositionOfBox10, MaximalDistanceToSearchForBox10, PositionOfBox10Found) == true)
            {
                if (PositionOfBox10Found == OperonObject.PositionOfBox10)
                    NumberOfPromotersAtTheStatedPosition++;

                ParticlesKindsManagerObject.Promoters.emplace(PositionOfBox10Found, Promoter{ 0, PositionOfBox10Found, 0, OperonObject.PositionOfStart });

                NumberOfPromotersVerified++;
            }
            else
                NumberOfPromotersNotFound++;
        }

        if (OperonObject.HasIntrinsicTerminator() == true && OperonObject.LengthOfStemOfTerminator >= MinimalLengthOfStemOfTerminator)
        {
            UnsignedInt PositionOfStemFound = 0;
            std::string LeftStemFound, RightStemFound;
            const UnsignedInt LengthOfLoop = std::max<UnsignedInt>(3, OperonObject.LengthOfLoopOfTerminator);

            if (FindHairpinOfTerminatorNearPositionInGenome(GenomeSequence, OperonObject.PositionOfTranscriptionTerminationSite, OperonObject.LengthOfStemOfTerminator, LengthOfLoop, MaximalDistanceToSearchForHairpin, PositionOfStemFound, LeftStemFound, RightStemFound) == true)
            {
                // KEYED BY THE SEQUENCE OF THE LEFT STEM, which is what the reader of the simulation looks up, and never by the identifier
                ParticlesKindsManagerObject.Terminators.emplace(LeftStemFound, Terminator{ LeftStemFound, RightStemFound, OperonObject.PositionOfEnd, PositionOfStemFound, static_cast<SignedInt>(OperonObject.LengthOfPolyUTractOfTerminator) });

                NumberOfTerminatorsVerified++;
            }
            else
                NumberOfTerminatorsNotFound++;
        }
    }

    LoggersManagerObject.Log(STREAM("TABLE OF OPERONS VERIFIED AGAINST THE GENOME: promoters inserted = " << NumberOfPromotersVerified << " (of which " << NumberOfPromotersAtTheStatedPosition << " stand exactly at the position of the table), promoters not found near the stated position = " << NumberOfPromotersNotFound << "; terminators inserted with the sequence of their stem as the key = " << NumberOfTerminatorsVerified << ", terminators whose hairpin could not be found = " << NumberOfTerminatorsNotFound));
}

vector<string> CellEngineOperonsTableOfGenomeLoader::GetLocusTagsOfGenesNotCoveredByTable(const vector<string>& LocusTagsOfAllGenes) const
{
    unordered_set<string> LocusTagsCoveredByTable;

    for (const auto& OperonObject : Operons)
        for (const auto& LocusTagOfGene : OperonObject.LocusTagsOfGenes)
            LocusTagsCoveredByTable.insert(LocusTagOfGene);

    vector<string> LocusTagsNotCovered;

    for (const auto& LocusTagOfGene : LocusTagsOfAllGenes)
        if (LocusTagsCoveredByTable.contains(LocusTagOfGene) == false)
            LocusTagsNotCovered.emplace_back(LocusTagOfGene);

    return LocusTagsNotCovered;
}
