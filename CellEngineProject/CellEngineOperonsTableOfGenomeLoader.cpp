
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

// [LONGER SIGNATURE OF A PROMOTER 2026-12] NEW - cuts out of the genome the stretch of letters which is to serve as the SIGNATURE of a promoter.
//
// The signature begins a chosen number of letters BEFORE the six letter box and runs for the chosen length, so that it holds the box itself
// together with the letters around it. Where in the signature the box ended up is given back as well, because when the same signature is later
// found somewhere else in the genome the position of the box there has to be worked out from it.
std::string CellEngineOperonsTableOfGenomeLoader::GetSignatureOfPromoterFromGenome(const std::string& GenomeSequence, const UnsignedInt PositionOfBox10, UnsignedInt& PositionOfBox10InsideSignature)
{
    const UnsignedInt LengthOfSignature = CellEngineConfigDataObject.LengthOfSignatureOfPromoterInLetters;
    const UnsignedInt NumberOfLettersBefore = std::min(CellEngineConfigDataObject.NumberOfLettersOfSignatureBeforeBox10, PositionOfBox10);

    const UnsignedInt PositionOfStartOfSignature = PositionOfBox10 - NumberOfLettersBefore;

    if (PositionOfStartOfSignature + LengthOfSignature > GenomeSequence.length())
    {
        PositionOfBox10InsideSignature = 0;

        return {};
    }

    PositionOfBox10InsideSignature = NumberOfLettersBefore;

    return GenomeSequence.substr(PositionOfStartOfSignature, LengthOfSignature);
}

// [LONGER SIGNATURE OF A PROMOTER 2026-12] NEW - finds EVERY place in the genome where this signature of a promoter stands, on the strand as
// written and on the other strand as its reverse complement, and gives back the position of the six letter box in each of those places.
//
// This is the step which turns recognition by POSITION into recognition by LETTERS. A promoter is no longer known only at the one position the
// table of operons wrote down: it is known wherever its letters stand. Because the signature is twenty letters long, a chance match is
// practically impossible - there are more than a million million different stretches of twenty letters and only about a million positions in
// this genome - so this adds no false promoters.
std::vector<UnsignedInt> CellEngineOperonsTableOfGenomeLoader::FindEveryPlaceOfSignatureOfPromoterInGenome(const std::string& GenomeSequence, const std::string& SignatureOfPromoter, const UnsignedInt PositionOfBox10InsideSignature)
{
    constexpr UnsignedInt LengthOfBox10OfPromoter = 6;

    std::vector<UnsignedInt> PositionsOfBox10Found;

    if (SignatureOfPromoter.empty() == true || SignatureOfPromoter.length() > GenomeSequence.length())
        return PositionsOfBox10Found;

    for (std::size_t PositionFound = GenomeSequence.find(SignatureOfPromoter); PositionFound != std::string::npos; PositionFound = GenomeSequence.find(SignatureOfPromoter, PositionFound + 1))
        PositionsOfBox10Found.emplace_back(static_cast<UnsignedInt>(PositionFound) + PositionOfBox10InsideSignature);

    // the other strand: the same letters read backwards and complemented. The box then sits at the mirrored place inside the signature.
    const std::string SignatureOnTheOtherStrand = GetReverseComplementOfSequence(SignatureOfPromoter);

    if (SignatureOnTheOtherStrand != SignatureOfPromoter)
    {
        const UnsignedInt PositionOfBox10InsideSignatureOnTheOtherStrand = SignatureOfPromoter.length() >= PositionOfBox10InsideSignature + LengthOfBox10OfPromoter ? static_cast<UnsignedInt>(SignatureOfPromoter.length()) - PositionOfBox10InsideSignature - LengthOfBox10OfPromoter : 0;

        for (std::size_t PositionFound = GenomeSequence.find(SignatureOnTheOtherStrand); PositionFound != std::string::npos; PositionFound = GenomeSequence.find(SignatureOnTheOtherStrand, PositionFound + 1))
            PositionsOfBox10Found.emplace_back(static_cast<UnsignedInt>(PositionFound) + PositionOfBox10InsideSignatureOnTheOtherStrand);
    }

    return PositionsOfBox10Found;
}

void CellEngineOperonsTableOfGenomeLoader::FillPromotersAndTerminatorsOfParticlesKindsManager(const std::string& GenomeSequence) const
{
    constexpr UnsignedInt MaximalDistanceToSearchForBox10 = 8;
    constexpr UnsignedInt LengthOfBox10OfPromoterInLetters = 6;
    constexpr UnsignedInt MaximalDistanceToSearchForHairpin = 60;
    constexpr UnsignedInt MinimalLengthOfStemOfTerminator = 4;

    if (GenomeSequence.empty() == true)
    {
        LoggersManagerObject.Log(STREAM("TABLE OF OPERONS: the genome has not been read, so no promoter and no terminator can be verified and none is inserted"));

        return;
    }

    UnsignedInt NumberOfPromotersVerified = 0, NumberOfPromotersNotFound = 0, NumberOfPromotersAtTheStatedPosition = 0;
    UnsignedInt NumberOfSignaturesCutOutOfTheGenome = 0, NumberOfPromotersAddedByTheirSignature = 0, NumberOfGenesWhoseTranscriptionCanNowStart = 0, NumberOfPromotersFoundFromTheirStartSite = 0;
    UnsignedInt NumberOfTerminatorsVerified = 0, NumberOfTerminatorsNotFound = 0;
    UnsignedInt NumberOfPromotersPlacedWhereTranscriptionBegins = 0, NumberOfPromotersWhosePlaceOfBeginningWasNeverMeasured = 0, NumberOfPromotersMovedToGiveTheTranscriptALeader = 0;

    for (const auto& OperonObject : Operons)
    {
        // [PROMOTERS WITHOUT A WRITTEN POSITION 2026-12] ADDED - which place in the genome is this promoter searched around, and how far?
        //
        // When the table writes down WHERE the box stands, the search is made around that place and only a few letters either side are allowed.
        // When the table writes down the six letters of the box but NOT where it stands - which is so for twenty two operons - the search is
        // made around the place where the transcription of that operon begins, which the table does write down, because a box of this kind
        // always stands a short way before it. Those operons were simply skipped before, and their promoters were lost.
        const bool PositionOfBox10IsWrittenInTheTable = OperonObject.HasMeasuredBox10();
        const bool PositionCanBeGuessedFromTheStartSite = PositionOfBox10IsWrittenInTheTable == false && CellEngineConfigDataObject.FindPromotersWhosePositionIsNotWrittenByTheirStartSite == true && OperonObject.PositionOfTranscriptionStartSite != 0;

        // the table writes a single dash where it has no box at all, so such a record carries no letters to look for
        const bool TableWritesTheLettersOfTheBox = OperonObject.Box10Str.length() >= LengthOfBox10OfPromoterInLetters;

        if ((PositionOfBox10IsWrittenInTheTable == true || PositionCanBeGuessedFromTheStartSite == true) && TableWritesTheLettersOfTheBox == true)
        {
            UnsignedInt PositionOfBox10Found = 0;

            const UnsignedInt PositionToSearchAround = PositionOfBox10IsWrittenInTheTable == true ? OperonObject.PositionOfBox10 : OperonObject.PositionOfTranscriptionStartSite;
            const UnsignedInt DistanceToSearch = PositionOfBox10IsWrittenInTheTable == true ? MaximalDistanceToSearchForBox10 : CellEngineConfigDataObject.MaximalDistanceFromStartSiteToSearchForBox10;

            if (FindSequenceOfBox10NearPositionInGenome(GenomeSequence, OperonObject.Box10Str, PositionToSearchAround, DistanceToSearch, PositionOfBox10Found) == true)
            {
                if (PositionOfBox10IsWrittenInTheTable == false)
                    NumberOfPromotersFoundFromTheirStartSite++;

                if (PositionOfBox10IsWrittenInTheTable == true && PositionOfBox10Found == OperonObject.PositionOfBox10)
                    NumberOfPromotersAtTheStatedPosition++;

                ParticlesKindsManagerObject.Promoters.emplace(PositionOfBox10Found, Promoter{ 0, PositionOfBox10Found, 0, OperonObject.PositionOfStart });

                NumberOfPromotersVerified++;
                NumberOfGenesWhoseTranscriptionCanNowStart += OperonObject.LocusTagsOfGenes.size();

                // [LONGER SIGNATURE OF A PROMOTER 2026-12] ADDED - the promoter is now also known BY ITS LETTERS and not only by its position.
                //
                // A stretch of twenty letters is cut out of the genome around the verified box, and every place in the genome where that same
                // stretch stands - on either strand - is entered into the table as well. Twenty letters cannot occur twice by chance in a genome
                // of this size, so nothing false is added; but a promoter which really does occur more than once is now found everywhere it
                // occurs, which recognition by position alone could never do.
                if (CellEngineConfigDataObject.FindPromotersByTheirLongerSignatureInTheGenome == true)
                {
                    UnsignedInt PositionOfBox10InsideSignature = 0;

                    const std::string SignatureOfPromoter = GetSignatureOfPromoterFromGenome(GenomeSequence, PositionOfBox10Found, PositionOfBox10InsideSignature);

                    if (SignatureOfPromoter.empty() == false)
                    {
                        NumberOfSignaturesCutOutOfTheGenome++;

                        for (const UnsignedInt PositionOfBox10OfThisPlace : FindEveryPlaceOfSignatureOfPromoterInGenome(GenomeSequence, SignatureOfPromoter, PositionOfBox10InsideSignature))
                            if (ParticlesKindsManagerObject.Promoters.contains(PositionOfBox10OfThisPlace) == false)
                            {
                                ParticlesKindsManagerObject.Promoters.emplace(PositionOfBox10OfThisPlace, Promoter{ 0, PositionOfBox10OfThisPlace, 0, OperonObject.PositionOfStart });

                                NumberOfPromotersAddedByTheirSignature++;
                            }
                    }
                }
            }
            else
                NumberOfPromotersNotFound++;
        }
        else if (CellEngineConfigDataObject.UseTranscriptionStartSiteAsPositionOfPromoter == true && OperonObject.PositionOfTranscriptionStartSite != 0)
        {
            // [THE PROMOTER STANDS WHERE TRANSCRIPTION BEGINS 2026-12] ADDED - the operons which have no letters of a box, and which until now
            // were thrown away, are given a promoter at the place where the table says their transcription begins. The whole reason is written
            // beside the settings in CellEngineConfigData.h.
            //
            // One thing has to be looked at first. In the records whose place of beginning was never measured, that place is simply the operon's
            // own first letter, written in when the table was built. Such an operon is recognised here by exactly that: its place of beginning is
            // its own edge. Taken as it stands, its transcript would begin on the first codon of its gene and carry no leader at all. The setting
            // decides what happens with those: either they are taken as they stand, or the promoter is moved a short way in front of the gene so
            // that the transcript carries the leader the gene really has.
            const UnsignedInt FirstLetterOfTheOperonItself = OperonObject.OnComplementStrand == false ? (OperonObject.PositionOfStart > 0 ? OperonObject.PositionOfStart - 1 : 0) : OperonObject.PositionOfEnd + 1;
            const bool ThePlaceOfBeginningIsOnlyTheEdgeOfTheOperon = OperonObject.PositionOfTranscriptionStartSite == FirstLetterOfTheOperonItself;

            UnsignedInt PositionOfThePromoter = OperonObject.PositionOfTranscriptionStartSite;

            if (ThePlaceOfBeginningIsOnlyTheEdgeOfTheOperon == true && CellEngineConfigDataObject.WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasured == 1)
            {
                const UnsignedInt LengthOfTheLeader = CellEngineConfigDataObject.NumberOfLettersOfLeaderToGiveSuchAnOperon;

                if (OperonObject.OnComplementStrand == false)
                    PositionOfThePromoter = PositionOfThePromoter > LengthOfTheLeader ? PositionOfThePromoter - LengthOfTheLeader : 0;
                else
                    PositionOfThePromoter = PositionOfThePromoter + LengthOfTheLeader;

                NumberOfPromotersMovedToGiveTheTranscriptALeader++;
            }

            if (ThePlaceOfBeginningIsOnlyTheEdgeOfTheOperon == true)
                NumberOfPromotersWhosePlaceOfBeginningWasNeverMeasured++;

            ParticlesKindsManagerObject.Promoters.emplace(PositionOfThePromoter, Promoter{ 0, PositionOfThePromoter, 0, OperonObject.PositionOfStart });

            NumberOfPromotersPlacedWhereTranscriptionBegins++;
            NumberOfGenesWhoseTranscriptionCanNowStart += OperonObject.LocusTagsOfGenes.size();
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

    LoggersManagerObject.Log(STREAM("PROMOTERS PLACED WHERE THE TABLE SAYS TRANSCRIPTION BEGINS = " << NumberOfPromotersPlacedWhereTranscriptionBegins << ", of those whose place of beginning was never measured and is only the edge of the operon = " << NumberOfPromotersWhosePlaceOfBeginningWasNeverMeasured << ", of those moved in front of the gene so that the transcript carries a leader = " << NumberOfPromotersMovedToGiveTheTranscriptALeader << " (way of placing = " << CellEngineConfigDataObject.WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasured << ")"));

    LoggersManagerObject.Log(STREAM("PROMOTERS KNOWN BY THEIR LETTERS AND NOT ONLY BY THEIR POSITION: signatures of " << CellEngineConfigDataObject.LengthOfSignatureOfPromoterInLetters << " letters cut out of the genome = " << NumberOfSignaturesCutOutOfTheGenome << ", further places where one of those signatures stands = " << NumberOfPromotersAddedByTheirSignature << ", promoters in the table altogether = " << ParticlesKindsManagerObject.Promoters.size() << ", of those found from the place where transcription begins because the table wrote no position = " << NumberOfPromotersFoundFromTheirStartSite << ", GENES WHOSE TRANSCRIPTION CAN NOW START = " << NumberOfGenesWhoseTranscriptionCanNowStart));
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
