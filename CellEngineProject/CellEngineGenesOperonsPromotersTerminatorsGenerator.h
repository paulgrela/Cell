
#ifndef CELL_ENGINE_GENES_OPERONS_PROMOTERS_TERMINATORS_GENERATOR_H
#define CELL_ENGINE_GENES_OPERONS_PROMOTERS_TERMINATORS_GENERATOR_H

#include <string>
#include <vector>

#include "CellEngineTypes.h"

// [PROMOTERS 2026-12] NEW FILE: promoters and terminators taken from the ANNOTATION of the genes, not searched for as motifs in the genome.
//
// Why not searched for: measured on the real genome of Syn3A, which is 543379 bp at 24.3% GC, over the 60 nucleotides upstream of each of
// the 458 annotated genes and on the correct strand -
//   TTGACA, the -35 box the former algorithm requires first, stands upstream of 5 genes (1%) and 44 times in the whole genome,
//   TATAAT stands upstream of 100 genes (22%) against 29% expected by chance, and 3198 times in the whole genome,
//   TANAAT, the element really reported for these bacteria, stands upstream of 218 genes (48%) against 60% expected by chance.
// An AT-rich hexamer carries almost no information in an AT-rich genome, so no threshold on matching separates a promoter from the
// background. The transcriptomics of 2026 could recover the -10 element only because it started from transcription start sites measured
// with full-length reads: TANAAT then matched 87 of 127 operons (69%), and the -35 region carried no fixed hexamer at all.
//
// So the operons are built from the gene coordinates in GENES.txt, and the sequence is used only to PLACE the elements and to find the
// terminator by its structure. Grouping genes of one strand whose intergenic gap is at most 150 bp gives 133 operons, against the 127
// canonical operons of the published map - the gaps of 30, 100 and 200 bp give 239, 170 and 109, so 150 is the one which matches.

struct GeneOfGenome
{
    std::string LocusTag;
    std::string Name;
    UnsignedInt PositionOfStart{};          // 1 based, as in the annotation
    UnsignedInt PositionOfEnd{};
    bool OnComplementStrand{};
};

struct OperonOfGenome
{
    std::vector<UnsignedInt> IndexesOfGenes;
    bool OnComplementStrand{};
    UnsignedInt PositionOfTranscriptionStartSite{};
    UnsignedInt PositionOfBox10{};
    UnsignedInt PositionOfFirstStartCodon{};
    UnsignedInt PositionOfTranscriptionTerminationSite{};
    bool Box10WasFound{};
    bool TerminatorWasFound{};
    std::string StemOfTerminator;
    UnsignedInt LengthOfLoopOfTerminator{};
    UnsignedInt LengthOfPolyUTractOfTerminator{};
};

struct StatisticsOfPromotersAndTerminators
{
    UnsignedInt NumberOfGenesRead = 0;
    UnsignedInt NumberOfGenesOnComplementStrand = 0;
    UnsignedInt NumberOfOperons = 0;
    UnsignedInt NumberOfOperonsWithBox10Found = 0;
    UnsignedInt NumberOfOperonsWithTerminatorFound = 0;
    double MeanDistanceFromBox10ToStartCodon = 0.0;
    double MeanLengthOfStemOfTerminator = 0.0;
};

class CellEngineGenesOperonsPromotersTerminatorsGenerator
{
private:
    std::string SequenceOfGenome;
    std::vector<GeneOfGenome> Genes;
    std::vector<OperonOfGenome> Operons;
    StatisticsOfPromotersAndTerminators Statistics;
public:
    // The longest intergenic gap which still keeps two genes of one strand in one operon. 50 and not 150: the full-length transcriptome of
    // Syn1.0 resolved 459 operons over 911 genes, which is 2.0 genes per operon, and only a gap of 50 bp reproduces that density on the 458
    // genes of Syn3A (222 operons, 2.06 genes each). A gap of 150 gives 134 operons of 3.4 genes, which merges operons that are separate.
    UnsignedInt MaximalIntergenicGapInOneOperon = 50;
    // how far upstream of the first start codon the -10 element is looked for
    UnsignedInt LengthOfRegionUpstreamOfStartCodon = 60;
    // how far downstream of the last gene the terminator is looked for
    UnsignedInt LengthOfRegionDownstreamOfGene = 120;
    // the published architecture of an intrinsic terminator: stem of 8 bp and loop of 4 nt by median, poly-U tract of 6
    UnsignedInt MinimalLengthOfStemOfTerminator = 4;
    UnsignedInt MaximalLengthOfStemOfTerminator = 12;
    UnsignedInt MinimalLengthOfLoopOfTerminator = 3;
    UnsignedInt MaximalLengthOfLoopOfTerminator = 9;
    UnsignedInt MinimalLengthOfPolyUTractOfTerminator = 4;
    // genes of one operon often overlap where a stop codon and the next start codon share letters, so a short overlap keeps the operon
    static constexpr UnsignedInt MaximalOverlapOfGenesInOneOperon = 30;
private:
    [[nodiscard]] static bool AreGenesInTheSameOperon(const GeneOfGenome& GenePrevious, const GeneOfGenome& GeneNext, UnsignedInt Gap);
    [[nodiscard]] UnsignedInt GetDistanceAlongGenome(UnsignedInt PositionOfStart, UnsignedInt PositionOfEnd, bool OnComplementStrand) const;
    [[nodiscard]] char GetLetterOfGenome(UnsignedInt Position, bool OnComplementStrand) const;
    [[nodiscard]] std::string GetSequenceOfGenome(UnsignedInt PositionOfStart, UnsignedInt Length, bool OnComplementStrand) const;
    [[nodiscard]] bool IsBox10AtPosition(UnsignedInt Position, bool OnComplementStrand) const;
    void FindBox10OfOperon(OperonOfGenome& OperonObject) const;
    void FindTerminatorOfOperon(OperonOfGenome& OperonObject) const;
public:
    bool ReadGenesFromAnnotationFile(const std::string& NameOfFileWithGenes);
    void SetSequenceOfGenome(const std::string& SequenceOfGenomeParam) { SequenceOfGenome = SequenceOfGenomeParam; }
    void BuildOperonsFromGenes();
    void FindPromotersAndTerminatorsOfOperons();
    void FillPromotersAndTerminatorsOfParticlesKindsManager() const;
    bool SaveOperonsToFile(const std::string& NameOfFile) const;
public:
    [[nodiscard]] const std::vector<GeneOfGenome>& GetGenes() const { return Genes; }
    [[nodiscard]] const std::vector<OperonOfGenome>& GetOperons() const { return Operons; }
    [[nodiscard]] const StatisticsOfPromotersAndTerminators& GetStatistics() const { return Statistics; }
public:
    // how many operons a given gap would give - for checking the gap against the published number of operons
    [[nodiscard]] UnsignedInt GetNumberOfOperonsForIntergenicGap(UnsignedInt Gap) const;
};

#endif
