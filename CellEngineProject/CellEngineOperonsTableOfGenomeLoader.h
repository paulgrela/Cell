
#ifndef CELL_ENGINE_OPERONS_TABLE_OF_GENOME_LOADER_H
#define CELL_ENGINE_OPERONS_TABLE_OF_GENOME_LOADER_H

#include <string>
#include <vector>

#include "CellEngineTypes.h"

// [OPERONS TABLE 2026-12] NEW FILE
//
// WHAT THIS FILE READS
//
// OPERONS_SYN3A.DAT, which holds the operons, promoters and terminators of JCVI-syn3A. The table is NOT computed by CellEngine: it was
// built from the full-length PacBio transcriptome of Syn1.0 (459 operons covering all 911 genes) and from the genome-reduction analysis
// which says what each of the 95 deletions did to every one of those operons, and then mapped onto Syn3A through the ortholog table and
// the coordinates of GENES.txt. So where the table says experimental, the number was measured in a laboratory and not guessed here.
//
// WHY EVERY ROW CARRIES ITS OWN PROVENANCE
//
// The measurement that would give Syn3A its own operon map does not exist: the long-read sequencing was run on Syn1.0, and for Syn3A only
// short reads and Nanopore direct RNA were available. So what can be inherited is inherited, and the rest has to be predicted. A row which
// does not say how good it is would be worse than useless, because the simulation could not tell a measured transcription start site from
// a guessed one. The tiers are:
//
//   experimental      the operon came through minimization untouched AND both of its ends fell in intergenic regions in Syn1.0, so the
//                     transcription start and termination sites are genuine. 40 operons.
//   mapped_intact     the operon came through untouched, but its ends in Syn1.0 were ribonuclease processed termini and not true start and
//                     stop points. Which genes share the transcript is measured; where it begins and ends is not. 110 operons.
//   mapped_truncated  a deletion cut one boundary of the operon, so even a measured end may no longer apply. 59 operons.
//   predicted         no Syn1.0 counterpart at all - filled by CellEngineGenesOperonsPromotersTerminatorsGenerator. 8 genes of Syn3A.
//
// HOW TRANSCRIPTION IS MEANT TO END
//
// This organism has NO Rho factor - there is no such gene in Syn1.0 or in Syn3A - so there is no protein which chases RNA polymerase and
// pulls it off the DNA. Polymerase can therefore stop in only two ways, and the column EndKind says which one applies to each operon:
//
//   terminator  an intrinsic stem loop followed by a tract of uracils. 39 operons. TerminatorConfidence is how good that terminator is,
//               in percent, and it is meant to be used as the PROBABILITY of stopping there - not as a certainty, because read-through
//               past a real terminator happens and is visible in the isoform data.
//   processed   there is no terminator. Polymerase reads on and the 3' end which the experiment measured was made afterwards by a
//               ribonuclease cutting the RNA. The position is real; the mechanism is not termination. Until the nucleases are modelled as
//               particles of their own, the simulation stops polymerase at that position and the row says it was a cut and not a stop.
//
// So a terminator must never be a switch which is looked up and obeyed. It is a place where the grip of polymerase becomes weak.

enum class TierOfOperonOfGenome : std::uint8_t
{
    Experimental = 0,
    MappedIntact = 1,
    MappedTruncated = 2,
    Predicted = 3
};

enum class KindOfEndOfOperonOfGenome : std::uint8_t
{
    IntrinsicTerminator = 0,
    ProcessedByRibonuclease = 1
};

class OperonOfGenomeFromTable
{
public:
    std::string OperonIdStr;
    bool OnComplementStrand{};
    UnsignedInt PositionOfStart{};
    UnsignedInt PositionOfEnd{};
    UnsignedInt PositionOfTranscriptionStartSite{};
    UnsignedInt PositionOfTranscriptionTerminationSite{};
    TierOfOperonOfGenome Tier{ TierOfOperonOfGenome::Predicted };
    KindOfEndOfOperonOfGenome KindOfEnd{ KindOfEndOfOperonOfGenome::ProcessedByRibonuclease };
    UnsignedInt PositionOfBox10{};
    std::string TierOfBox10Str;
    std::string Box10Str;
    UnsignedInt ConfidenceOfTerminatorInPercent{};
    UnsignedInt LengthOfStemOfTerminator{};
    UnsignedInt LengthOfLoopOfTerminator{};
    UnsignedInt LengthOfPolyUTractOfTerminator{};
    std::vector<std::string> LocusTagsOfGenes;
public:
    [[nodiscard]] bool HasMeasuredBox10() const { return PositionOfBox10 != 0; }
    [[nodiscard]] bool HasIntrinsicTerminator() const { return KindOfEnd == KindOfEndOfOperonOfGenome::IntrinsicTerminator; }
    // the probability, from 0 to 1, that polymerase lets go at the end of this operon - see the note above on how transcription ends
    [[nodiscard]] double GetProbabilityOfTerminationAtEnd() const { return HasIntrinsicTerminator() == true ? static_cast<double>(ConfidenceOfTerminatorInPercent) / 100.0 : 1.0; }
};

class StatisticsOfOperonsTableOfGenome
{
public:
    UnsignedInt NumberOfOperonsRead{};
    UnsignedInt NumberOfOperonsExperimental{};
    UnsignedInt NumberOfOperonsMappedIntact{};
    UnsignedInt NumberOfOperonsMappedTruncated{};
    UnsignedInt NumberOfOperonsWithMeasuredBox10{};
    UnsignedInt NumberOfOperonsEndingAtIntrinsicTerminator{};
    UnsignedInt NumberOfOperonsEndingAtProcessedEnd{};
    UnsignedInt NumberOfGenesCoveredByTable{};
    UnsignedInt NumberOfLinesRejected{};
};

class CellEngineOperonsTableOfGenomeLoader
{
private:
    std::vector<OperonOfGenomeFromTable> Operons;
    StatisticsOfOperonsTableOfGenome Statistics;
private:
    [[nodiscard]] static std::vector<std::string> SplitLineIntoFields(const std::string& LineOfFile, char Separator);
    [[nodiscard]] static TierOfOperonOfGenome GetTierFromString(const std::string& TierStr);
    [[nodiscard]] static KindOfEndOfOperonOfGenome GetKindOfEndFromString(const std::string& KindOfEndStr);
    [[nodiscard]] static bool ReadOneOperonFromFields(const std::vector<std::string>& FieldsOfLine, OperonOfGenomeFromTable& OperonObject);
    void CountStatisticsOfOneOperon(const OperonOfGenomeFromTable& OperonObject);
public:
    bool ReadOperonsFromTableFile(const std::string& NameOfFileWithOperons);
    // fills ParticlesKindsManagerObject.Promoters and .Terminators from the rows which carry a measured element
    // [VERIFIED AGAINST THE GENOME 2026-12] takes the genome, because nothing from the table is inserted now unless it is really found in it
    void FillPromotersAndTerminatorsOfParticlesKindsManager(const std::string& GenomeSequence) const;
    [[nodiscard]] static std::string GetReverseComplementOfSequence(const std::string& SequenceOfNucleotides);
    static bool FindSequenceOfBox10NearPositionInGenome(const std::string& GenomeSequence, const std::string& SequenceOfBox10, UnsignedInt PositionStated, UnsignedInt MaximalDistanceToSearch, UnsignedInt& PositionFound);
    static bool FindHairpinOfTerminatorNearPositionInGenome(const std::string& GenomeSequence, UnsignedInt PositionStated, UnsignedInt LengthOfStem, UnsignedInt LengthOfLoop, UnsignedInt MaximalDistanceToSearch, UnsignedInt& PositionOfStemFound, std::string& LeftStemFound, std::string& RightStemFound);
    [[nodiscard]] std::vector<std::string> GetLocusTagsOfGenesNotCoveredByTable(const std::vector<std::string>& LocusTagsOfAllGenes) const;
    // [LONGER SIGNATURE OF A PROMOTER 2026-12] NEW: cuts the signature of a promoter out of the genome around the verified position of its box
    [[nodiscard]] static std::string GetSignatureOfPromoterFromGenome(const std::string& GenomeSequence, UnsignedInt PositionOfBox10, UnsignedInt& PositionOfBox10InsideSignature);
    // [LONGER SIGNATURE OF A PROMOTER 2026-12] NEW: every place in the genome where this signature stands, on either strand, given back as the
    // positions of the six letter box inside each of them
    [[nodiscard]] static std::vector<UnsignedInt> FindEveryPlaceOfSignatureOfPromoterInGenome(const std::string& GenomeSequence, const std::string& SignatureOfPromoter, UnsignedInt PositionOfBox10InsideSignature);
public:
    [[nodiscard]] const std::vector<OperonOfGenomeFromTable>& GetOperons() const { return Operons; }
    [[nodiscard]] const StatisticsOfOperonsTableOfGenome& GetStatistics() const { return Statistics; }
};


// [WIRING 2026-12] NEW: one global object of the loader, in the same way as ComplexesLocationsOfGenomeLoaderObject, so the generation of the
// whole cell can read the table of operons without creating a loader of its own at every phase.
inline CellEngineOperonsTableOfGenomeLoader OperonsTableOfGenomeLoaderObject;

#endif
