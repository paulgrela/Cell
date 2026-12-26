
#include "CellEngineParticlesKindsManager.h"

#include "CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator.h"

#ifdef USING_MODULES
import CellEngineColors;
#else
#include "CellEngineColors.h"
#endif

using namespace std;

// [NUCLEOTIDES 2026-12] NEW FILE: it draws ONE PARTICLE PER NUCLEOTIDE of both strands into the voxel space, from the positions which
// CellEngineChromosomeDoubleHelixGenerator computed around the axis of the chromosome. See that header for the geometry and for why the
// nucleotides wind around the axis instead of lying on it.
//
// This is the resolution which CellEngine keeps and which the reference model does not: there a monomer of the spatial chromosome is ten
// base pairs, here a particle is one nucleotide, so a polymerase can walk the genome base by base. It costs 1,086,758 particles for the
// whole genome of JCVI-syn3A, against 54,338 for the chain of beads.
//
// The loop below is the hot part of the generation of the whole cell, so it does no allocation of its own, keeps the pointers of the
// previous nucleotide of each strand in registers, and tests a voxel directly instead of going through the generator of shapes.

// the voxel which holds a position given in nanometres from the centre of the cell
void CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetVoxelPositionOfNucleotide(const NucleotideOfChromosomePosition& PositionOfNucleotide, const double NanometresPerVoxel, const double CentreOfSpaceInVoxels, UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ)
{
    PosX = static_cast<UnsignedInt>(llround(PositionOfNucleotide.X / NanometresPerVoxel + CentreOfSpaceInVoxels));
    PosY = static_cast<UnsignedInt>(llround(PositionOfNucleotide.Y / NanometresPerVoxel + CentreOfSpaceInVoxels));
    PosZ = static_cast<UnsignedInt>(llround(PositionOfNucleotide.Z / NanometresPerVoxel + CentreOfSpaceInVoxels));
}

bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::IsVoxelInsideSpaceAndFree(const UnsignedInt PosX, const UnsignedInt PosY, const UnsignedInt PosZ) const
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;

    if (PosX >= SizeOfSpace || PosY >= SizeOfSpace || PosZ >= SizeOfSpace)
        return false;

    return GetSpaceVoxel(PosX, PosY, PosZ) == GetZeroSimulationSpaceVoxel();
}

// A tight turn of the axis squeezes the inner strand, and there about one nucleotide in four hundred wants a voxel which its neighbour has
// already taken. The nucleotide is then moved to the nearest free voxel of the 26 around it, which is a move of at most one voxel and so
// below the resolution of the space anyway. Giving up on the nucleotide instead would leave a hole in the genome, which is far worse.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::FindFreeVoxelNearPositionOfNucleotide(UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ) const
{
    if (IsVoxelInsideSpaceAndFree(PosX, PosY, PosZ) == true)
        return true;

    for (SignedInt OffsetZ = -1; OffsetZ <= 1; OffsetZ++)
        for (SignedInt OffsetY = -1; OffsetY <= 1; OffsetY++)
            for (SignedInt OffsetX = -1; OffsetX <= 1; OffsetX++)
            {
                if (OffsetX == 0 && OffsetY == 0 && OffsetZ == 0)
                    continue;

                const UnsignedInt TestedPosX = PosX + static_cast<UnsignedInt>(OffsetX);
                const UnsignedInt TestedPosY = PosY + static_cast<UnsignedInt>(OffsetY);
                const UnsignedInt TestedPosZ = PosZ + static_cast<UnsignedInt>(OffsetZ);

                if (IsVoxelInsideSpaceAndFree(TestedPosX, TestedPosY, TestedPosZ) == true)
                {
                    PosX = TestedPosX, PosY = TestedPosY, PosZ = TestedPosZ;

                    return true;
                }
            }

    return false;
}

// one nucleotide of one strand: the particle, its link to the nucleotide before it, and its single voxel
Particle* CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::DrawOneNucleotideOfStrandIntoVoxelSpace(Particle* ParticlePrevious, const NucleotideOfChromosomePosition& PositionOfNucleotide, const char LetterOfNucleotide, const UnsignedInt GenomeThread, const UnsignedInt GenomeIndex, const double NanometresPerVoxel, const double CentreOfSpaceInVoxels, UnsignedInt& NumberOfNucleotidesMovedToFreeVoxel, UnsignedInt& NumberOfNucleotidesNotPlaced)
{
    UnsignedInt PosX, PosY, PosZ;

    GetVoxelPositionOfNucleotide(PositionOfNucleotide, NanometresPerVoxel, CentreOfSpaceInVoxels, PosX, PosY, PosZ);

    const UnsignedInt PosXWanted = PosX, PosYWanted = PosY, PosZWanted = PosZ;

    if (FindFreeVoxelNearPositionOfNucleotide(PosX, PosY, PosZ) == false)
    {
        NumberOfNucleotidesNotPlaced++;

        return ParticlePrevious;
    }

    if (PosX != PosXWanted || PosY != PosYWanted || PosZ != PosZWanted)
        NumberOfNucleotidesMovedToFreeVoxel++;

    return GenerateNucleotideParticle(ParticlePrevious, CellEngineConfigDataObject.DNAIdentifier, CellEngineUseful::GetChainIdFromLetterForDNAorRNA(LetterOfNucleotide), GenomeThread, GenomeIndex, PosX, PosY, PosZ, 1, 1, 1, true, Genomes[GenomeThread], CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor()), ParticlePrevious != nullptr);
}

// the chromosome is circular, so the last nucleotide of each strand is the neighbour of the first one
void CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::CloseBothStrandsOfChromosomeIntoCircles()
{
    for (UnsignedInt IndexOfStrand = 0; IndexOfStrand < 2; IndexOfStrand++)
    {
        if (Genomes[IndexOfStrand].size() < 3)
            continue;

        Particle& ParticleOfFirst = GetParticleFromUniqueId(Genomes[IndexOfStrand].front());
        Particle& ParticleOfLast = GetParticleFromUniqueId(Genomes[IndexOfStrand].back());

        ParticleOfLast.Next = &ParticleOfFirst;
        ParticleOfFirst.Prev = &ParticleOfLast;
    }
}

char CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetLetterOfGenomeForNucleotide(const UnsignedInt IndexOfBasePair) const
{
    if (GenomesLines.empty() == true || GenomesLines[0].empty() == true)
        return 'A';

    return GenomesLines[0][IndexOfBasePair % GenomesLines[0].size()];
}

UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::DrawNucleotidesOfBothStrandsIntoVoxelSpace(const vector<NucleotideOfChromosomePosition>& NucleotidesOfFirstStrand, const vector<NucleotideOfChromosomePosition>& NucleotidesOfSecondStrand)
{
    UnsignedInt NumberOfNucleotidesDrawn = 0;

    try
    {
        const double NanometresPerVoxel = CellEngineChromosomeChainGenerator::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
        const double CentreOfSpaceInVoxels = 0.5 * static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

        Genomes[0].reserve(NucleotidesOfFirstStrand.size());
        Genomes[1].reserve(NucleotidesOfSecondStrand.size());

        Particle* ParticlePreviousOfFirstStrand = nullptr;
        Particle* ParticlePreviousOfSecondStrand = nullptr;

        UnsignedInt NumberOfNucleotidesMovedToFreeVoxel = 0;
        UnsignedInt NumberOfNucleotidesNotPlaced = 0;

        for (UnsignedInt IndexOfBasePair = 0; IndexOfBasePair < NucleotidesOfFirstStrand.size(); IndexOfBasePair++)
        {
            const char LetterOfFirstStrand = GetLetterOfGenomeForNucleotide(IndexOfBasePair);
            const char LetterOfSecondStrand = CellEngineUseful::GetLetterFromChainIdForDNAorRNA(CellEngineUseful::GetPairedChainIdForDNAorRNA(CellEngineUseful::GetChainIdFromLetterForDNAorRNA(LetterOfFirstStrand)));

            // GenomeIndex is the POSITION IN THE GENOME in base pairs, and not the index in Genomes[], because a nucleotide whose voxel
            // lies inside a ribosome is not placed at all. Numbering by the index in Genomes[] would then shift every nucleotide after the
            // gap by one, and a promoter read from OPERONS_SYN3A.DAT would no longer point at the base pair it names.
            Particle* const ParticleOfFirstStrand = DrawOneNucleotideOfStrandIntoVoxelSpace(ParticlePreviousOfFirstStrand, NucleotidesOfFirstStrand[IndexOfBasePair], LetterOfFirstStrand, 0, IndexOfBasePair, NanometresPerVoxel, CentreOfSpaceInVoxels, NumberOfNucleotidesMovedToFreeVoxel, NumberOfNucleotidesNotPlaced);
            Particle* const ParticleOfSecondStrand = DrawOneNucleotideOfStrandIntoVoxelSpace(ParticlePreviousOfSecondStrand, NucleotidesOfSecondStrand[IndexOfBasePair], LetterOfSecondStrand, 1, IndexOfBasePair, NanometresPerVoxel, CentreOfSpaceInVoxels, NumberOfNucleotidesMovedToFreeVoxel, NumberOfNucleotidesNotPlaced);

            // the two nucleotides of one base pair know each other, which is what a special reaction at a promoter walks across
            if (ParticleOfFirstStrand != ParticlePreviousOfFirstStrand && ParticleOfSecondStrand != ParticlePreviousOfSecondStrand)
            {
                PairedNucleotide<Particle>::LinkPairedNucleotides(ParticleOfFirstStrand, ParticleOfSecondStrand);

                NumberOfNucleotidesDrawn += 2;
            }

            ParticlePreviousOfFirstStrand = ParticleOfFirstStrand;
            ParticlePreviousOfSecondStrand = ParticleOfSecondStrand;
        }

        CloseBothStrandsOfChromosomeIntoCircles();

        StatisticsOfLastGeneratedNucleotides.NumberOfNucleotidesMovedToFreeVoxel = NumberOfNucleotidesMovedToFreeVoxel;
        StatisticsOfLastGeneratedNucleotides.NumberOfNucleotidesNotPlaced = NumberOfNucleotidesNotPlaced;
    }
    CATCH("drawing nucleotides of both strands into voxel space")

    return NumberOfNucleotidesDrawn;
}

void CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::LogStatisticsOfGenerationOfNucleotides(const UnsignedInt NumberOfNucleotidesDrawn, const UnsignedInt NumberOfParticlesBeforeGeneration) const
{
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: base pairs = " << StatisticsOfLastGeneratedNucleotides.NumberOfBasePairsGenerated << ", nucleotides drawn = " << NumberOfNucleotidesDrawn << ", particles added = " << Particles.size() - NumberOfParticlesBeforeGeneration));
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: axis = " << StatisticsOfLastGeneratedNucleotides.LengthOfAxisInNm << " nm, distance between neighbour nucleotides = " << StatisticsOfLastGeneratedNucleotides.MeanDistanceBetweenNeighbourNucleotidesInNm << " nm, between strands = " << StatisticsOfLastGeneratedNucleotides.MinimalDistanceBetweenNucleotidesOfBothStrandsInNm << " nm"));
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: moved to a free voxel = " << StatisticsOfLastGeneratedNucleotides.NumberOfNucleotidesMovedToFreeVoxel << ", not placed = " << StatisticsOfLastGeneratedNucleotides.NumberOfNucleotidesNotPlaced << ", angle of closure of frame = " << StatisticsOfLastGeneratedNucleotides.AngleOfClosureOfFrameInDegrees << " deg, time = " << StatisticsOfLastGeneratedNucleotides.TimeOfGenerationInSeconds << " s"));
}

bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GenerateChromosomeOfWholeCellAsNucleotides(const UnsignedInt NumberOfBasePairsOfGenome, const bool TakeRibosomesAsObstacles, const std::uint64_t Seed)
{
    bool ChromosomeWasGenerated = false;

    try
    {
        EraseAllDNAParticles();

        const UnsignedInt NumberOfParticlesBeforeGeneration = Particles.size();
        const UnsignedInt NumberOfBasePairsOfGenomeUsed = GetNumberOfBasePairsOfGenomeToGenerate(NumberOfBasePairsOfGenome);

        ChromosomeChainParameters ParametersOfChain = CellEngineChromosomeChainGenerator::GetParametersForVoxelSpaceOfSize(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, NumberOfBasePairsOfGenomeUsed);
        ParametersOfChain.Seed = Seed;

        const vector<ChromosomeObstacleSphere> Obstacles = (TakeRibosomesAsObstacles == true ? GetObstaclesForChromosomeFromParticlesAlreadyPlaced() : vector<ChromosomeObstacleSphere>());

        LoggersManagerObject.Log(STREAM("GENERATION OF CHROMOSOME AS NUCLEOTIDES: genome = " << NumberOfBasePairsOfGenomeUsed << " bp, obstacles = " << Obstacles.size() << ", voxel = " << CellEngineChromosomeChainGenerator::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension) << " nm, arc per nucleotide = " << CellEngineChromosomeDoubleHelixGenerator::GetArcPerNucleotideInNm(DoubleHelixParameters{}) << " nm"));

        CellEngineChromosomeChainGenerator ChainGeneratorObject;

        if (ChainGeneratorObject.GenerateCircularChromosome(ParametersOfChain, Obstacles) == false)
            return false;

        StatisticsOfLastGeneratedChromosome = ChainGeneratorObject.GetStatistics();

        DoubleHelixParameters ParametersOfHelix;
        ParametersOfHelix.NumberOfBasePairsOfGenome = NumberOfBasePairsOfGenomeUsed;

        CellEngineChromosomeDoubleHelixGenerator HelixGeneratorObject;

        ChromosomeWasGenerated = HelixGeneratorObject.GenerateNucleotidesOfBothStrands(ChainGeneratorObject.GetBeads(), ParametersOfHelix);

        StatisticsOfLastGeneratedNucleotides = HelixGeneratorObject.GetStatistics();

        const UnsignedInt NumberOfNucleotidesDrawn = DrawNucleotidesOfBothStrandsIntoVoxelSpace(HelixGeneratorObject.GetNucleotidesOfFirstStrand(), HelixGeneratorObject.GetNucleotidesOfSecondStrand());

        GetMinMaxCoordinatesForDNA();

        LogStatisticsOfGenerationOfNucleotides(NumberOfNucleotidesDrawn, NumberOfParticlesBeforeGeneration);
    }
    CATCH("generating chromosome of whole cell as nucleotides")

    return ChromosomeWasGenerated;
}

// The one entry point which the menu calls. One particle per nucleotide is possible only where the arc which a backbone travels per base
// pair is at least one voxel, which holds at 1024^3 and 2048^3 and not at 512^3 or 256^3 - see CellEngineChromosomeDoubleHelixGenerator.h.
// Below that the generator keeps one particle per bead of ten base pairs, and says so in the log, so the resolution is never silent.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GenerateChromosomeOfWholeCell(const UnsignedInt NumberOfBasePairsOfGenome, const bool TakeRibosomesAsObstacles, const std::uint64_t Seed)
{
    const bool EveryNucleotideCanHaveItsOwnVoxel = CellEngineChromosomeDoubleHelixGenerator::CanEveryNucleotideHaveItsOwnVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

    if (EveryNucleotideCanHaveItsOwnVoxel == true && CellEngineConfigDataObject.GenerateChromosomeAsSingleNucleotidesInVoxelSpace == true)
        return GenerateChromosomeOfWholeCellAsNucleotides(NumberOfBasePairsOfGenome, TakeRibosomesAsObstacles, Seed);

    LoggersManagerObject.Log(STREAM("CHROMOSOME WILL BE GENERATED AS CHAIN OF BEADS OF TEN BASE PAIRS - " << (EveryNucleotideCanHaveItsOwnVoxel == false ? "a voxel of this space is longer than the arc which a backbone travels per base pair, so one particle per nucleotide does not fit the grid" : "single nucleotides are switched off in the configuration")));

    return GenerateChromosomeOfWholeCellAsChainOfBeads(NumberOfBasePairsOfGenome, TakeRibosomesAsObstacles, Seed);
}

UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetNumberOfBasePairsOfGenomeToGenerate(const UnsignedInt NumberOfBasePairsOfGenome) const
{
    if (NumberOfBasePairsOfGenome != 0)
        return NumberOfBasePairsOfGenome;

    return (GenomesLines.empty() == true || GenomesLines[0].empty() == true) ? 543379 : GenomesLines[0].size();
}

// [PHASES 2026-12] NEW: the cost of the chromosome, known before it is paid
UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetExpectedNumberOfParticlesOfChromosome(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
{
    constexpr UnsignedInt NumberOfBasePairsOfGenomeOfSyn3A = 543379;

    if (CellEngineChromosomeDoubleHelixGenerator::CanEveryNucleotideHaveItsOwnVoxel(SizeOfSimulationSpaceInEachDimension) == true && CellEngineConfigDataObject.GenerateChromosomeAsSingleNucleotidesInVoxelSpace == true)
        return 2 * NumberOfBasePairsOfGenomeOfSyn3A;

    return NumberOfBasePairsOfGenomeOfSyn3A / 10;
}
