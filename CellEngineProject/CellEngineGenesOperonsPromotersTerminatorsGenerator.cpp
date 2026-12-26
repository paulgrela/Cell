
#include <fstream>
#include <sstream>
#include <algorithm>

#include "CellEngineParticlesKindsManager.h"
#include "CellEngineGenesOperonsPromotersTerminatorsGenerator.h"

using namespace std;

// [PROMOTERS 2026-12] NEW FILE - see the header for the measurements which say why a motif search cannot work on this genome.

namespace
{
    inline char GetComplementOfLetter(const char Letter)
    {
        switch (Letter)
        {
            case 'A' : return 'T';
            case 'T' : return 'A';
            case 'G' : return 'C';
            case 'C' : return 'G';
            default : return 'N';
        }
    }

    // the text between a name and the closing bracket of a field of the header of a sequence in a FASTA file of coding sequences
    inline string GetFieldOfHeaderOfFasta(const string& Header, const string& NameOfField)
    {
        const auto PositionOfField = Header.find("[" + NameOfField + "=");
        if (PositionOfField == string::npos)
            return {};

        const auto PositionOfStart = PositionOfField + NameOfField.size() + 2;
        const auto PositionOfEnd = Header.find(']', PositionOfStart);

        return PositionOfEnd == string::npos ? string() : Header.substr(PositionOfStart, PositionOfEnd - PositionOfStart);
    }
}

char CellEngineGenesOperonsPromotersTerminatorsGenerator::GetLetterOfGenome(const UnsignedInt Position, const bool OnComplementStrand) const
{
    if (SequenceOfGenome.empty() == true)
        return 'N';

    // the chromosome is circular, so a position before the beginning or past the end comes round to the other side
    const UnsignedInt PositionInGenome = Position % SequenceOfGenome.size();

    return OnComplementStrand == false ? SequenceOfGenome[PositionInGenome] : GetComplementOfLetter(SequenceOfGenome[PositionInGenome]);
}

string CellEngineGenesOperonsPromotersTerminatorsGenerator::GetSequenceOfGenome(const UnsignedInt PositionOfStart, const UnsignedInt Length, const bool OnComplementStrand) const
{
    string SequenceOfResult;
    SequenceOfResult.reserve(Length);

    for (UnsignedInt IndexOfLetter = 0; IndexOfLetter < Length; IndexOfLetter++)
        SequenceOfResult += GetLetterOfGenome(OnComplementStrand == false ? PositionOfStart + IndexOfLetter : PositionOfStart + SequenceOfGenome.size() - IndexOfLetter, OnComplementStrand);

    return SequenceOfResult;
}

// the -10 element of these bacteria is TANAAT, where the third letter is any one - the -35 region has no fixed hexamer and is not looked for
bool CellEngineGenesOperonsPromotersTerminatorsGenerator::IsBox10AtPosition(const UnsignedInt Position, const bool OnComplementStrand) const
{
    return GetLetterOfGenome(Position, OnComplementStrand) == 'T' && GetLetterOfGenome(Position + (OnComplementStrand ? SequenceOfGenome.size() - 1 : 1), OnComplementStrand) == 'A' && GetLetterOfGenome(Position + (OnComplementStrand ? SequenceOfGenome.size() - 3 : 3), OnComplementStrand) == 'A' && GetLetterOfGenome(Position + (OnComplementStrand ? SequenceOfGenome.size() - 4 : 4), OnComplementStrand) == 'A' && GetLetterOfGenome(Position + (OnComplementStrand ? SequenceOfGenome.size() - 5 : 5), OnComplementStrand) == 'T';
}

bool CellEngineGenesOperonsPromotersTerminatorsGenerator::ReadGenesFromAnnotationFile(const string& NameOfFileWithGenes)
{
    Genes.clear();
    Statistics = StatisticsOfPromotersAndTerminators{};

    ifstream FileWithGenes(NameOfFileWithGenes);
    if (FileWithGenes.is_open() == false)
        return false;

    string LineOfFile;
    while (getline(FileWithGenes, LineOfFile))
    {
        if (LineOfFile.empty() == true || LineOfFile[0] != '>')
            continue;

        const string Location = GetFieldOfHeaderOfFasta(LineOfFile, "location");
        if (Location.empty() == true)
            continue;

        // location=1..1353 or location=complement(542616..542945) - a location with join( is a gene in pieces and is left out
        if (Location.find("join") != string::npos)
            continue;

        const bool OnComplementStrand = (Location.find("complement") != string::npos);

        const auto PositionOfFirstDigit = Location.find_first_of("0123456789");
        const auto PositionOfDots = Location.find("..", PositionOfFirstDigit);
        if (PositionOfFirstDigit == string::npos || PositionOfDots == string::npos)
            continue;

        GeneOfGenome GeneObject;
        GeneObject.PositionOfStart = stoull(Location.substr(PositionOfFirstDigit, PositionOfDots - PositionOfFirstDigit));
        GeneObject.PositionOfEnd = stoull(Location.substr(PositionOfDots + 2));
        GeneObject.OnComplementStrand = OnComplementStrand;
        GeneObject.LocusTag = GetFieldOfHeaderOfFasta(LineOfFile, "locus_tag");
        GeneObject.Name = GetFieldOfHeaderOfFasta(LineOfFile, "gene");

        Genes.push_back(GeneObject);

        if (OnComplementStrand == true)
            Statistics.NumberOfGenesOnComplementStrand++;
    }

    sort(Genes.begin(), Genes.end(), [](const GeneOfGenome& Gene1, const GeneOfGenome& Gene2){ return Gene1.PositionOfStart < Gene2.PositionOfStart; });

    Statistics.NumberOfGenesRead = Genes.size();

    return Genes.empty() == false;
}

// two genes belong to the same operon when they lie on the same strand and the gap between them is small. Genes of one operon often
// OVERLAP by a few nucleotides, where the stop codon of one gene and the start codon of the next share letters, so an overlap of up to
// MaximalOverlapOfGenesInOneOperon nucleotides does not break the operon - only a longer overlap does, which means the annotation of the
// two genes disagrees and they cannot be read as one message.
bool CellEngineGenesOperonsPromotersTerminatorsGenerator::AreGenesInTheSameOperon(const GeneOfGenome& GenePrevious, const GeneOfGenome& GeneNext, const UnsignedInt Gap)
{
    if (GeneNext.OnComplementStrand != GenePrevious.OnComplementStrand)
        return false;

    if (GeneNext.PositionOfStart + MaximalOverlapOfGenesInOneOperon < GenePrevious.PositionOfEnd)
        return false;

    if (GeneNext.PositionOfStart <= GenePrevious.PositionOfEnd)
        return true;

    return GeneNext.PositionOfStart - GenePrevious.PositionOfEnd - 1 <= Gap;
}

// the distance between two positions of the circular chromosome, counted in the direction in which the strand is read
UnsignedInt CellEngineGenesOperonsPromotersTerminatorsGenerator::GetDistanceAlongGenome(const UnsignedInt PositionOfStart, const UnsignedInt PositionOfEnd, const bool OnComplementStrand) const
{
    if (SequenceOfGenome.empty() == true)
        return 0;

    const UnsignedInt LengthOfGenome = SequenceOfGenome.size();

    return OnComplementStrand == false ? (PositionOfEnd + LengthOfGenome - PositionOfStart) % LengthOfGenome : (PositionOfStart + LengthOfGenome - PositionOfEnd) % LengthOfGenome;
}

UnsignedInt CellEngineGenesOperonsPromotersTerminatorsGenerator::GetNumberOfOperonsForIntergenicGap(const UnsignedInt Gap) const
{
    if (Genes.empty() == true)
        return 0;

    UnsignedInt NumberOfOperons = 1;

    for (UnsignedInt IndexOfGene = 1; IndexOfGene < Genes.size(); IndexOfGene++)
        if (AreGenesInTheSameOperon(Genes[IndexOfGene - 1], Genes[IndexOfGene], Gap) == false)
            NumberOfOperons++;

    return NumberOfOperons;
}

void CellEngineGenesOperonsPromotersTerminatorsGenerator::BuildOperonsFromGenes()
{
    Operons.clear();

    if (Genes.empty() == true)
        return;

    OperonOfGenome OperonObject;
    OperonObject.OnComplementStrand = Genes[0].OnComplementStrand;
    OperonObject.IndexesOfGenes.push_back(0);

    for (UnsignedInt IndexOfGene = 1; IndexOfGene < Genes.size(); IndexOfGene++)
    {
        if (AreGenesInTheSameOperon(Genes[IndexOfGene - 1], Genes[IndexOfGene], MaximalIntergenicGapInOneOperon) == true)
            OperonObject.IndexesOfGenes.push_back(IndexOfGene);
        else
        {
            Operons.push_back(OperonObject);

            OperonObject = OperonOfGenome{};
            OperonObject.OnComplementStrand = Genes[IndexOfGene].OnComplementStrand;
            OperonObject.IndexesOfGenes.push_back(IndexOfGene);
        }
    }

    Operons.push_back(OperonObject);

    Statistics.NumberOfOperons = Operons.size();
}

// the -10 element is looked for in the region upstream of the first start codon of the operon. It is NOT a filter: when no TANAAT stands
// there, which happens for about a third of the operons, the element is placed at the distance which the operons that do have one show.
void CellEngineGenesOperonsPromotersTerminatorsGenerator::FindBox10OfOperon(OperonOfGenome& OperonObject) const
{
    constexpr UnsignedInt DistanceFromBox10ToStartCodonWhenNoneIsFound = 32;

    const UnsignedInt PositionOfStartCodon = OperonObject.PositionOfFirstStartCodon;

    OperonObject.Box10WasFound = false;

    for (UnsignedInt DistanceUpstream = 6; DistanceUpstream <= LengthOfRegionUpstreamOfStartCodon; DistanceUpstream++)
    {
        const UnsignedInt PositionOfBox10 = (OperonObject.OnComplementStrand == false ? PositionOfStartCodon + SequenceOfGenome.size() - DistanceUpstream : PositionOfStartCodon + DistanceUpstream);

        if (IsBox10AtPosition(PositionOfBox10, OperonObject.OnComplementStrand) == true)
        {
            OperonObject.PositionOfBox10 = PositionOfBox10 % SequenceOfGenome.size();
            OperonObject.Box10WasFound = true;

            break;
        }
    }

    if (OperonObject.Box10WasFound == false)
        OperonObject.PositionOfBox10 = (OperonObject.OnComplementStrand == false ? PositionOfStartCodon + SequenceOfGenome.size() - DistanceFromBox10ToStartCodonWhenNoneIsFound : PositionOfStartCodon + DistanceFromBox10ToStartCodonWhenNoneIsFound) % SequenceOfGenome.size();

    // the transcription start site sits about 7 nucleotides downstream of the -10 element
    OperonObject.PositionOfTranscriptionStartSite = (OperonObject.OnComplementStrand == false ? OperonObject.PositionOfBox10 + 7 : OperonObject.PositionOfBox10 + SequenceOfGenome.size() - 7) % SequenceOfGenome.size();
}

// an intrinsic terminator by its STRUCTURE: a stem of 4 to 12 bp whose two halves pair with each other, a loop of 3 to 9 nt, and a tract
// of at least 4 uracils right behind it. The stem is scored by how much G and C it holds, because the published stems carry 43% against
// the 24% of the genome around them. The termination site sits one nucleotide past the poly-U tract.
void CellEngineGenesOperonsPromotersTerminatorsGenerator::FindTerminatorOfOperon(OperonOfGenome& OperonObject) const
{
    OperonObject.TerminatorWasFound = false;

    const UnsignedInt PositionOfEndOfOperon = OperonObject.PositionOfTranscriptionTerminationSite;

    double BestScoreOfTerminator = 0.0;

    for (UnsignedInt OffsetDownstream = 0; OffsetDownstream + 8 < LengthOfRegionDownstreamOfGene; OffsetDownstream++)
        for (UnsignedInt LengthOfStem = MaximalLengthOfStemOfTerminator; LengthOfStem >= MinimalLengthOfStemOfTerminator; LengthOfStem--)
            for (UnsignedInt LengthOfLoop = MinimalLengthOfLoopOfTerminator; LengthOfLoop <= MaximalLengthOfLoopOfTerminator; LengthOfLoop++)
            {
                const UnsignedInt PositionOfStemOfLeft = (OperonObject.OnComplementStrand == false ? PositionOfEndOfOperon + OffsetDownstream : PositionOfEndOfOperon + SequenceOfGenome.size() - OffsetDownstream);

                // the two halves of the stem have to pair, letter against letter, from the outside in
                UnsignedInt NumberOfPairsOfStem = 0;
                UnsignedInt NumberOfPairsOfGuanineAndCytosine = 0;
                string StemOfLeft;

                for (UnsignedInt IndexInStem = 0; IndexInStem < LengthOfStem; IndexInStem++)
                {
                    const UnsignedInt PositionOfLetterOfLeft = (OperonObject.OnComplementStrand == false ? PositionOfStemOfLeft + IndexInStem : PositionOfStemOfLeft + SequenceOfGenome.size() - IndexInStem);
                    const UnsignedInt PositionOfLetterOfRight = (OperonObject.OnComplementStrand == false ? PositionOfStemOfLeft + 2 * LengthOfStem + LengthOfLoop - 1 - IndexInStem : PositionOfStemOfLeft + SequenceOfGenome.size() - (2 * LengthOfStem + LengthOfLoop - 1 - IndexInStem));

                    const char LetterOfLeft = GetLetterOfGenome(PositionOfLetterOfLeft, OperonObject.OnComplementStrand);
                    const char LetterOfRight = GetLetterOfGenome(PositionOfLetterOfRight, OperonObject.OnComplementStrand);

                    if (GetComplementOfLetter(LetterOfLeft) != LetterOfRight)
                        break;

                    StemOfLeft += LetterOfLeft;
                    NumberOfPairsOfStem++;

                    if (LetterOfLeft == 'G' || LetterOfLeft == 'C')
                        NumberOfPairsOfGuanineAndCytosine++;
                }

                if (NumberOfPairsOfStem < MinimalLengthOfStemOfTerminator)
                    continue;

                // the tract of uracils, which in DNA is a tract of thymines, right behind the stem and loop
                const UnsignedInt PositionAfterStemAndLoop = (OperonObject.OnComplementStrand == false ? PositionOfStemOfLeft + 2 * NumberOfPairsOfStem + LengthOfLoop : PositionOfStemOfLeft + SequenceOfGenome.size() - (2 * NumberOfPairsOfStem + LengthOfLoop));

                UnsignedInt LengthOfPolyUTract = 0;
                while (LengthOfPolyUTract < 10 && GetLetterOfGenome((OperonObject.OnComplementStrand == false ? PositionAfterStemAndLoop + LengthOfPolyUTract : PositionAfterStemAndLoop + SequenceOfGenome.size() - LengthOfPolyUTract), OperonObject.OnComplementStrand) == 'T')
                    LengthOfPolyUTract++;

                if (LengthOfPolyUTract < MinimalLengthOfPolyUTractOfTerminator)
                    continue;

                const double ScoreOfTerminator = static_cast<double>(NumberOfPairsOfStem) + 2.0 * static_cast<double>(NumberOfPairsOfGuanineAndCytosine) + static_cast<double>(LengthOfPolyUTract) - 0.05 * static_cast<double>(OffsetDownstream);

                if (ScoreOfTerminator > BestScoreOfTerminator)
                {
                    BestScoreOfTerminator = ScoreOfTerminator;

                    OperonObject.TerminatorWasFound = true;
                    OperonObject.StemOfTerminator = StemOfLeft;
                    OperonObject.LengthOfLoopOfTerminator = LengthOfLoop;
                    OperonObject.LengthOfPolyUTractOfTerminator = LengthOfPolyUTract;
                    OperonObject.PositionOfTranscriptionTerminationSite = (OperonObject.OnComplementStrand == false ? PositionAfterStemAndLoop + LengthOfPolyUTract + 1 : PositionAfterStemAndLoop + SequenceOfGenome.size() - LengthOfPolyUTract - 1) % SequenceOfGenome.size();
                }
            }
}

void CellEngineGenesOperonsPromotersTerminatorsGenerator::FindPromotersAndTerminatorsOfOperons()
{
    if (SequenceOfGenome.empty() == true)
        return;

    double SumOfDistancesFromBox10ToStartCodon = 0.0;
    double SumOfLengthsOfStems = 0.0;

    Statistics.NumberOfOperonsWithBox10Found = 0;
    Statistics.NumberOfOperonsWithTerminatorFound = 0;

    for (auto& OperonObject : Operons)
    {
        if (OperonObject.IndexesOfGenes.empty() == true)
            continue;

        // on the complement strand the operon is read the other way round, so its first gene is the one with the highest position
        const GeneOfGenome& FirstGeneOfOperon = Genes[OperonObject.OnComplementStrand == false ? OperonObject.IndexesOfGenes.front() : OperonObject.IndexesOfGenes.back()];
        const GeneOfGenome& LastGeneOfOperon = Genes[OperonObject.OnComplementStrand == false ? OperonObject.IndexesOfGenes.back() : OperonObject.IndexesOfGenes.front()];

        OperonObject.PositionOfFirstStartCodon = (OperonObject.OnComplementStrand == false ? FirstGeneOfOperon.PositionOfStart - 1 : FirstGeneOfOperon.PositionOfEnd - 1);
        OperonObject.PositionOfTranscriptionTerminationSite = (OperonObject.OnComplementStrand == false ? LastGeneOfOperon.PositionOfEnd : LastGeneOfOperon.PositionOfStart - 1);

        FindBox10OfOperon(OperonObject);
        FindTerminatorOfOperon(OperonObject);

        if (OperonObject.Box10WasFound == true)
        {
            Statistics.NumberOfOperonsWithBox10Found++;
            SumOfDistancesFromBox10ToStartCodon += static_cast<double>(GetDistanceAlongGenome(OperonObject.PositionOfBox10, OperonObject.PositionOfFirstStartCodon, OperonObject.OnComplementStrand));
        }

        if (OperonObject.TerminatorWasFound == true)
        {
            Statistics.NumberOfOperonsWithTerminatorFound++;
            SumOfLengthsOfStems += static_cast<double>(OperonObject.StemOfTerminator.size());
        }
    }

    Statistics.MeanDistanceFromBox10ToStartCodon = (Statistics.NumberOfOperonsWithBox10Found == 0 ? 0.0 : SumOfDistancesFromBox10ToStartCodon / static_cast<double>(Statistics.NumberOfOperonsWithBox10Found));
    Statistics.MeanLengthOfStemOfTerminator = (Statistics.NumberOfOperonsWithTerminatorFound == 0 ? 0.0 : SumOfLengthsOfStems / static_cast<double>(Statistics.NumberOfOperonsWithTerminatorFound));
}

void CellEngineGenesOperonsPromotersTerminatorsGenerator::FillPromotersAndTerminatorsOfParticlesKindsManager() const
{
    ParticlesKindsManagerObject.Promoters.clear();
    ParticlesKindsManagerObject.Terminators.clear();

    for (const auto& OperonObject : Operons)
    {
        if (OperonObject.IndexesOfGenes.empty() == true)
            continue;

        const GeneOfGenome& FirstGeneOfOperon = Genes[OperonObject.OnComplementStrand == false ? OperonObject.IndexesOfGenes.front() : OperonObject.IndexesOfGenes.back()];

        GeneIdUInt64Type GeneId = 0;
        if (FirstGeneOfOperon.LocusTag.empty() == false)
        {
            const auto PositionOfFirstDigit = FirstGeneOfOperon.LocusTag.find_first_of("0123456789");
            if (PositionOfFirstDigit != std::string::npos)
                GeneId = stoull(FirstGeneOfOperon.LocusTag.substr(PositionOfFirstDigit));
        }

        Promoter PromoterObject;
        PromoterObject.GeneId = GeneId;
        PromoterObject.Box10Position = OperonObject.PositionOfBox10;
        // there is no fixed -35 hexamer in these bacteria, so the field keeps only where that region starts, 17 nt before the -10 element
        PromoterObject.Box35Position = (OperonObject.OnComplementStrand == false ? OperonObject.PositionOfBox10 + SequenceOfGenome.size() - 17 : OperonObject.PositionOfBox10 + 17) % SequenceOfGenome.size();
        PromoterObject.StartCodonPosition = OperonObject.PositionOfFirstStartCodon;

        ParticlesKindsManagerObject.Promoters.insert(make_pair(PromoterObject.Box10Position, PromoterObject));

        if (OperonObject.TerminatorWasFound == true)
        {
            Terminator TerminatorObject;
            TerminatorObject.LeftStem = OperonObject.StemOfTerminator;
            TerminatorObject.RightStem = string(OperonObject.StemOfTerminator.rbegin(), OperonObject.StemOfTerminator.rend());
            for (auto& LetterOfStem : TerminatorObject.RightStem)
                LetterOfStem = GetComplementOfLetter(LetterOfStem);
            TerminatorObject.GeneEnd = OperonObject.PositionOfTranscriptionTerminationSite;
            TerminatorObject.PosInGenomeHairpin = OperonObject.PositionOfTranscriptionTerminationSite;
            TerminatorObject.LengthOfRunning = static_cast<SignedInt>(OperonObject.LengthOfPolyUTractOfTerminator);

            // [KEY OF THE TERMINATOR 2026-12] the key must be THE SEQUENCE OF THE STEM ALONE. CellEngineNucleicAcidsComplexOperations
            // looks a terminator up by the sequence it reads forward from the polymerase, so a key with the position written after it
            // could never be matched by anything and every terminator inserted here used to be dead weight in the map.
            ParticlesKindsManagerObject.Terminators.insert(make_pair(OperonObject.StemOfTerminator, TerminatorObject));
        }
    }
}

bool CellEngineGenesOperonsPromotersTerminatorsGenerator::SaveOperonsToFile(const string& NameOfFile) const
{
    ofstream FileOfOperons(NameOfFile);
    if (FileOfOperons.is_open() == false)
        return false;

    FileOfOperons << "# operons of the genome, built from the annotation of the genes - one line per operon\n";
    FileOfOperons << "# operon strand genes tss box10 startcodon tts box10found terminatorfound stem loop polyu locustags\n";

    for (UnsignedInt IndexOfOperon = 0; IndexOfOperon < Operons.size(); IndexOfOperon++)
    {
        const auto& OperonObject = Operons[IndexOfOperon];

        FileOfOperons << IndexOfOperon << " " << (OperonObject.OnComplementStrand == true ? "-" : "+") << " " << OperonObject.IndexesOfGenes.size() << " " << OperonObject.PositionOfTranscriptionStartSite << " " << OperonObject.PositionOfBox10 << " " << OperonObject.PositionOfFirstStartCodon << " " << OperonObject.PositionOfTranscriptionTerminationSite << " " << (OperonObject.Box10WasFound == true ? 1 : 0) << " " << (OperonObject.TerminatorWasFound == true ? 1 : 0) << " " << (OperonObject.StemOfTerminator.empty() == true ? "-" : OperonObject.StemOfTerminator) << " " << OperonObject.LengthOfLoopOfTerminator << " " << OperonObject.LengthOfPolyUTractOfTerminator;

        for (const auto IndexOfGene : OperonObject.IndexesOfGenes)
            FileOfOperons << " " << Genes[IndexOfGene].LocusTag;

        FileOfOperons << "\n";
    }

    return true;
}
