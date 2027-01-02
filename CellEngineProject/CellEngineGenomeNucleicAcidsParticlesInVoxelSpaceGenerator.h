
#ifndef CELL_ENGINE_GENOME_NUCLEIC_ACIDS_PARTICLES_IN_VOXEL_SPACE_GENERATOR_H
#define CELL_ENGINE_GENOME_NUCLEIC_ACIDS_PARTICLES_IN_VOXEL_SPACE_GENERATOR_H

#include <unordered_set>

#include "CellEngineRealRandomParticlesInVoxelSpaceGenerator.h"
#include "CellEngineGenomeNucleicAcidsParticlesInSpaceGenerator.h"
#include "CellEngineChromosomeChainGenerator.h"
#include "CellEngineChromosomeDoubleHelixGenerator.h"

class CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator : public CellEngineRealRandomParticlesInVoxelSpaceGenerator, public CellEngineGenomeNucleicAcidsParticlesInSpaceGenerator
{
public:
    void AddPairedNucleotidesToExistingNucleotidesFromGenome(UnsignedInt ParticleSizeX, UnsignedInt ParticleSizeY, UnsignedInt ParticleSizeZ);
public:
    // [CHROMOSOME 2026-12] NEW: the chromosome is built as a closed self-avoiding chain of beads in nanometres and only then drawn into the
    // voxel space. This replaces GenerateRandomDNAInWholeCell1or2RandomTurn and ...Vertical, which walk nucleotide by nucleotide and cannot
    // finish a genome of 543379 base pairs - they stop on a limit of 15 seconds and leave a chain which is only a few thousand long.
    // The two old functions are left untouched below, so the former behaviour can still be compared with the new one.
    bool GenerateChromosomeOfWholeCellAsChainOfBeads(UnsignedInt NumberOfBasePairsOfGenome, bool TakeRibosomesAsObstacles, std::uint64_t Seed);
    // [NUCLEOTIDES 2026-12] NEW: one particle per nucleotide of both strands, and the entry point which chooses between the two resolutions
    bool GenerateChromosomeOfWholeCellAsNucleotides(UnsignedInt NumberOfBasePairsOfGenome, bool TakeRibosomesAsObstacles, std::uint64_t Seed);
    bool GenerateChromosomeOfWholeCell(UnsignedInt NumberOfBasePairsOfGenome, bool TakeRibosomesAsObstacles, std::uint64_t Seed);
    // [V34 2027-01] the number of PARTICLES in every sector, which Particles.size() is not
    [[nodiscard]] UnsignedInt GetNumberOfParticlesInEverySector() const;
    // [V35 2027-01] a free voxel which TOUCHES the nucleotide before, so that the chain is never left with a hole
    [[nodiscard]] bool FindFreeVoxelTouchingTheNucleotideBefore(const Particle* ParticleBefore, UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ) const;
    // [V35 2027-01] the last resort, so that every nucleotide is placed
    [[nodiscard]] bool FindFreeVoxelHoweverFarItHasToLook(UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ) const;
    mutable UnsignedInt NumberOfNucleotidesWhichNeededTheLongSearch{};
    mutable UnsignedInt GreatestDistanceEverNeededToPlaceANucleotide{};
    mutable UnsignedInt NumberOfTimesThePlaceOfTheCurveDidNotTouchTheNeighbour{};
    mutable UnsignedInt NumberOfTimesAVoxelTouchingTheNeighbourWasFound{};
    mutable UnsignedInt NumberOfTimesEveryVoxelTouchingTheNeighbourWasTaken{};
    // [V38 2027-01] the second voxel of a nucleotide
    [[nodiscard]] bool FindTheSecondVoxelOfNucleotideTowardsItsNeighbour(const Particle* ParticleBefore, UnsignedInt PosX, UnsignedInt PosY, UnsignedInt PosZ, UnsignedInt& SecondPosX, UnsignedInt& SecondPosY, UnsignedInt& SecondPosZ) const;
    mutable UnsignedInt NumberOfNucleotidesWhichTookASecondVoxel{};
    mutable UnsignedInt NumberOfNucleotidesWhichCouldNotTakeASecondVoxel{};
    // [V44 2027-01] THE SQUARE OF FOUR VOXELS WHICH HOLDS ONE WHOLE BASE PAIR
    struct OneVoxelOfASquareOfABasePair
    {
        UnsignedInt X{}, Y{}, Z{};
    };
    struct SquareOfFourVoxelsOfOneBasePair
    {
        OneVoxelOfASquareOfABasePair VoxelsOfTheFirstStrand[2];
        OneVoxelOfASquareOfABasePair VoxelsOfTheSecondStrand[2];
    };
    // how two voxels meet: 1 by a wall, 2 by an edge, 3 by a corner, 0 when they do not touch at all or are one and the same voxel
    [[nodiscard]] static UnsignedInt HowTwoVoxelsMeet(UnsignedInt X1, UnsignedInt Y1, UnsignedInt Z1, UnsignedInt X2, UnsignedInt Y2, UnsignedInt Z2);
    // the closest way the two voxels of one half of a square meet any voxel of the nucleotide before it, 0 when they do not touch it
    [[nodiscard]] static UnsignedInt HowAHalfOfASquareMeetsTheNucleotideBefore(const Particle* ParticleBefore, const OneVoxelOfASquareOfABasePair VoxelsOfThisHalf[2]);
    [[nodiscard]] bool FindASquareOfFourFreeVoxelsForOneBasePair(const Particle* ParticleOfTheFirstStrandBefore, const Particle* ParticleOfTheSecondStrandBefore, UnsignedInt WantedPosXOfTheFirstStrand, UnsignedInt WantedPosYOfTheFirstStrand, UnsignedInt WantedPosZOfTheFirstStrand, UnsignedInt WantedPosXOfTheSecondStrand, UnsignedInt WantedPosYOfTheSecondStrand, UnsignedInt WantedPosZOfTheSecondStrand, SquareOfFourVoxelsOfOneBasePair& SquareFound) const;
    bool DrawOneBasePairAsASquareOfFourVoxels(Particle*& ParticlePreviousOfTheFirstStrand, Particle*& ParticlePreviousOfTheSecondStrand, const NucleotideOfChromosomePosition& PositionOfTheFirstStrand, const NucleotideOfChromosomePosition& PositionOfTheSecondStrand, char LetterOfTheFirstStrand, char LetterOfTheSecondStrand, UnsignedInt IndexOfBasePair, double NanometresPerVoxel, double CentreOfSpaceInVoxels, UnsignedInt& NumberOfNucleotidesMovedToFreeVoxel, UnsignedInt& NumberOfNucleotidesNotPlaced);
    mutable UnsignedInt NumberOfBasePairsPlacedAsASquare{};
    mutable UnsignedInt NumberOfBasePairsForWhichNoSquareCouldBeFound{};
    mutable UnsignedInt NumberOfSquaresMeetingTheOneBeforeByAWallOrAnEdgeOnBothStrands{};
    mutable UnsignedInt NumberOfSquaresMeetingTheOneBeforeByAWallOrAnEdgeOnOneStrandOnly{};
    mutable UnsignedInt NumberOfSquaresMeetingTheOneBeforeOnlyByACorner{};
    mutable UnsignedInt NumberOfSquaresNotMeetingTheOneBeforeAtAll{};
    mutable UnsignedInt GreatestDistanceEverNeededToFindASquare{};
    // how many particles the chromosome is going to be in a space of this size - two per base pair at nucleotide resolution, one per bead of
    // ten base pairs below it
    [[nodiscard]] static UnsignedInt GetExpectedNumberOfParticlesOfChromosome(UnsignedInt SizeOfSimulationSpaceInEachDimension);
    [[nodiscard]] const DoubleHelixStatistics& GetStatisticsOfLastGeneratedNucleotides() const { return StatisticsOfLastGeneratedNucleotides; }
    [[nodiscard]] const ChromosomeChainStatistics& GetStatisticsOfLastGeneratedChromosome() const { return StatisticsOfLastGeneratedChromosome; }
protected:
    std::vector<ChromosomeObstacleSphere> GetObstaclesForChromosomeFromParticlesAlreadyPlaced();
    // [NUCLEOTIDES 2026-12] NEW: the parts of the generation of single nucleotides
    [[nodiscard]] UnsignedInt GetNumberOfBasePairsOfGenomeToGenerate(UnsignedInt NumberOfBasePairsOfGenome) const;
    [[nodiscard]] char GetLetterOfGenomeForNucleotide(UnsignedInt IndexOfBasePair) const;
    static void GetVoxelPositionOfNucleotide(const NucleotideOfChromosomePosition& PositionOfNucleotide, double NanometresPerVoxel, double CentreOfSpaceInVoxels, UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ);
    [[nodiscard]] bool IsVoxelInsideSpaceAndFree(UnsignedInt PosX, UnsignedInt PosY, UnsignedInt PosZ) const;
    [[nodiscard]] bool FindFreeVoxelNearPositionOfNucleotide(UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ) const;
    // [NO NUCLEOTIDE LEFT OUT 2026-12] NEW: one shell of the search for a free voxel, at exactly this distance from the wanted voxel
    [[nodiscard]] bool FindFreeVoxelInShellAroundPositionOfNucleotide(UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ, SignedInt DistanceOfShell) const;
    Particle* DrawOneNucleotideOfStrandIntoVoxelSpace(Particle* ParticlePrevious, const NucleotideOfChromosomePosition& PositionOfNucleotide, char LetterOfNucleotide, UnsignedInt GenomeThread, UnsignedInt GenomeIndex, double NanometresPerVoxel, double CentreOfSpaceInVoxels, UnsignedInt& NumberOfNucleotidesMovedToFreeVoxel, UnsignedInt& NumberOfNucleotidesNotPlaced);
    // [AD 3 2026-12 DIAGNOSTIC - TO BE REMOVED] what stopped the nucleotides which could not be placed
    public:
    inline static std::map<UniqueIdUInt32Type, UnsignedInt> WhichKindsOfParticlesBlockedTheNucleotides{};
    inline static UnsignedInt NumberOfTimesTheWantedVoxelWasFreeButTheSearchStillFailed{};
    inline static UnsignedInt NumberOfNucleotidesWantingAVoxelOutsideTheSpace{};
    inline static std::map<UnsignedInt, UnsignedInt> HowDeepInsideTheBlockingParticleTheNucleotideWas{};
    inline static double GreatestHalfOfTheBoxOfABlockingParticle{};
    private:
    UnsignedInt DrawNucleotidesOfBothStrandsIntoVoxelSpace(const std::vector<NucleotideOfChromosomePosition>& NucleotidesOfFirstStrand, const std::vector<NucleotideOfChromosomePosition>& NucleotidesOfSecondStrand);
    void CloseBothStrandsOfChromosomeIntoCircles();
    void LogStatisticsOfGenerationOfNucleotides(UnsignedInt NumberOfNucleotidesDrawn, UnsignedInt NumberOfParticlesBeforeGeneration) const;
    UnsignedInt DrawChainOfBeadsOfChromosomeIntoVoxelSpace(const std::vector<ChromosomeBeadPosition>& Beads, UnsignedInt NumberOfBasePairsPerBead);
private:
    ChromosomeChainStatistics StatisticsOfLastGeneratedChromosome;
    DoubleHelixStatistics StatisticsOfLastGeneratedNucleotides;
public:
    void GenerateRandomDNAInWholeCell1or2RandomTurn(UnsignedInt NumberOfNucleotidesToBeGenerated, UnsignedInt RandomPosX, UnsignedInt RandomPosY, UnsignedInt RandomPosZ, UnsignedInt ParticleSizeX, UnsignedInt ParticleSizeY, UnsignedInt ParticleSizeZ, UnsignedInt ParticleSize1, UnsignedInt ParticleSize2, UnsignedInt ParticleSize3, UnsignedInt ParticleSize4, UnsignedInt ParticleSize5, bool Paired);
    void GenerateRandomDNAInWholeCell1or2Vertical(UnsignedInt NumberOfNucleotidesToBeGenerated, UnsignedInt RandomPosX, UnsignedInt RandomPosY, UnsignedInt RandomPosZ, UnsignedInt ParticleSizeX, UnsignedInt ParticleSizeY, UnsignedInt ParticleSizeZ, UnsignedInt ParticleSize1, UnsignedInt ParticleSize2, UnsignedInt ParticleSize3, UnsignedInt ParticleSize4, UnsignedInt ParticleSize5, bool Paired);
protected:
    static void UpdateRandomPositions(UnsignedInt RandomMoveDirection, UnsignedInt& RandomPosX, UnsignedInt& RandomPosY, UnsignedInt& RandomPosZ, UnsignedInt Size);
    static bool TestFormerForbiddenPositions(const MainSetType<std::string>& TestedFormerForbiddenPositions, UnsignedInt RandomMoveDirection, UnsignedInt RandomPosX, UnsignedInt RandomPosY, UnsignedInt RandomPosZ, UnsignedInt Size);
    std::tuple<UnsignedInt, UnsignedInt, UnsignedInt> EraseLastRandomDNAParticle(std::vector<UniqueIdUInt64Type>& Genome);
protected:
    void GenerateParticleElementsWhenSelectedSpaceIsFreeBasic(UnsignedInt ParticleUniqueId, UnsignedInt StartPosX, UnsignedInt StartPosY, UnsignedInt StartPosZ, UnsignedInt ParticleSizeX, UnsignedInt ParticleSizeY, UnsignedInt ParticleSizeZ, UnsignedInt ParticleStepX, UnsignedInt ParticleStepY, UnsignedInt ParticleStepZ) override;
protected:
    explicit CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator(ParticlesContainer<Particle>& ParticlesParam) : CellEngineRealRandomParticlesInVoxelSpaceGenerator(ParticlesParam), CellEngineGenomeNucleicAcidsParticlesInSpaceGenerator()
    {
    }
    ~CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator() override = default;
};

#endif
