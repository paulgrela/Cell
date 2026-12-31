
#include "CellEngineParticlesKindsManager.h"

#include "CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator.h"

#ifdef USING_MODULES
import CellEngineColors;
#else
#include "CellEngineColors.h"
#endif

using namespace std;

// [CHROMOSOME 2026-12] NEW FILE: it joins CellEngineChromosomeChainGenerator, which knows only nanometres, to the voxel space and the
// particles. The chain is built first in nanometres and drawn afterwards - the shape of the chromosome is physics and does not depend on
// the size of the box, so the same chain serves 256^3, 512^3 and 1024^3 and only the drawing differs.

// the ribosomes already standing in the cell, which the chain has to go around - the reference places the ribosomes from cryo-electron
// tomography first and grows the chromosome around them afterwards
vector<ChromosomeObstacleSphere> CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetObstaclesForChromosomeFromParticlesAlreadyPlaced()
{
    vector<ChromosomeObstacleSphere> Obstacles;

    try
    {
        const double NanometresPerVoxel = CellEngineChromosomeChainGenerator::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
        const double CentreOfSpaceInVoxels = 0.5 * static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

        // [AD 3 2026-12] EVERY PARTICLE WHICH ALREADY STANDS IN THE SPACE IS AN OBSTACLE, and not the ribosomes alone.
        // Why this was changed: the chromosome is generated after the ribosomes AND after the two kinds of polymerase. The folding used to be
        // told about the ribosomes only, so the axis of the chain was free to run straight through a polymerase, and every nucleotide of the
        // helix which then landed inside that polymerase could not be placed at all and was LEFT OUT OF THE GENOME. Taking everything which is
        // already in the space as an obstacle makes the chain go round all of it, so no nucleotide is lost. Only particles which really occupy
        // voxels can block anything, so a particle without voxels is passed over.
        std::vector<UniqueIdUInt32Type> KindsOfParticlesWhichAreObstacles;

        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            if (CellEngineConfigDataObject.EveryParticleAlreadyPlacedIsAnObstacleForTheChromosome == true)
                KindsOfParticlesWhichAreObstacles.emplace_back(ParticleKindObject.second.ParticleKindId);
            else
                for (const auto& ParticleKindSpecialDataObject : ParticleKindObject.second.ParticleKindSpecialDataSector)
                    if (ParticleKindSpecialDataObject.ParticleType == ParticlesTypes::Ribosome)
                    {
                        KindsOfParticlesWhichAreObstacles.emplace_back(ParticleKindObject.second.ParticleKindId);

                        break;
                    }

        for (const auto ParticleKindId : KindsOfParticlesWhichAreObstacles)
            for (const auto ParticleUniqueId : GetAllParticlesWithChosenParticleKindId(ParticleKindId))
            {
                const Particle& ParticleObject = GetParticleFromUniqueId(ParticleUniqueId);

                if (ParticleObject.ListOfVoxels.empty() == true)
                    continue;

                // the chromosome which is about to be generated must not be an obstacle for itself
                if (ParticleObject.ParticleKindId == CellEngineConfigDataObject.DNAIdentifier || ParticleObject.ParticleKindId == CellEngineConfigDataObject.RNAIdentifier)
                    continue;

                UnsignedInt MinX = ParticleObject.ListOfVoxels[0].X, MaxX = MinX;
                UnsignedInt MinY = ParticleObject.ListOfVoxels[0].Y, MaxY = MinY;
                UnsignedInt MinZ = ParticleObject.ListOfVoxels[0].Z, MaxZ = MinZ;

                for (const auto& VoxelOfParticle : ParticleObject.ListOfVoxels)
                {
                    MinX = std::min<UnsignedInt>(MinX, VoxelOfParticle.X), MaxX = std::max<UnsignedInt>(MaxX, VoxelOfParticle.X);
                    MinY = std::min<UnsignedInt>(MinY, VoxelOfParticle.Y), MaxY = std::max<UnsignedInt>(MaxY, VoxelOfParticle.Y);
                    MinZ = std::min<UnsignedInt>(MinZ, VoxelOfParticle.Z), MaxZ = std::max<UnsignedInt>(MaxZ, VoxelOfParticle.Z);
                }

                const double RadiusInVoxels = 0.5 * static_cast<double>(std::max({ MaxX - MinX, MaxY - MinY, MaxZ - MinZ }) + 1);

                // [AD 3 2026-12] THE SPHERE IS PUT IN THE MIDDLE OF THE VOXELS OF THE PARTICLE, and no longer at Particle::Center.
                // Why this was wrong: a ribosome which the generation of the whole cell puts into the space has its voxels written but its
                // Center left at (0,0,0). Every obstacle was therefore reported at one and the same phantom point in the corner of the space,
                // so the folding of the chain went round NOTHING and ran straight through every real ribosome, and each nucleotide of the helix
                // which landed inside one of them was left out of the genome - which was the whole of this fault. The middle of the voxels is
                // measured here anyway for the radius, so the position costs nothing more.
                const double MiddleOfVoxelsX = 0.5 * static_cast<double>(MinX + MaxX);
                const double MiddleOfVoxelsY = 0.5 * static_cast<double>(MinY + MaxY);
                const double MiddleOfVoxelsZ = 0.5 * static_cast<double>(MinZ + MaxZ);

                Obstacles.push_back(ChromosomeObstacleSphere{ (MiddleOfVoxelsX - CentreOfSpaceInVoxels) * NanometresPerVoxel, (MiddleOfVoxelsY - CentreOfSpaceInVoxels) * NanometresPerVoxel, (MiddleOfVoxelsZ - CentreOfSpaceInVoxels) * NanometresPerVoxel, RadiusInVoxels * NanometresPerVoxel });
            }
    }
    CATCH("getting obstacles for chromosome from particles already placed")

    return Obstacles;
}

// one particle of DNA per bead, linked into a CIRCLE by Prev and Next, drawn as a sphere of voxels of the radius of a bead but never
// smaller than one voxel. GenomeIndex keeps the position of the bead in base pairs, so transcription can still walk the genome base by
// base: the bead which holds base pair N is N / NumberOfBasePairsPerBead.
UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::DrawChainOfBeadsOfChromosomeIntoVoxelSpace(const vector<ChromosomeBeadPosition>& Beads, const UnsignedInt NumberOfBasePairsPerBead)
{
    UnsignedInt NumberOfBeadsDrawn = 0;

    try
    {
        const double NanometresPerVoxel = CellEngineChromosomeChainGenerator::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
        const double CentreOfSpaceInVoxels = 0.5 * static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

        // a bead of 1.7 nm is 3.4 voxels at 1024^3, 1.7 at 512^3 and 0.85 at 256^3 - under one voxel it is simply drawn as one voxel
        const auto RadiusOfBeadInVoxels = static_cast<UnsignedInt>(std::max(1.0, std::round(1.7 / NanometresPerVoxel)));

        const string& SequenceOfGenome = (GenomesLines.empty() == true ? string() : GenomesLines[0]);

        Particle* ParticlePrevious = nullptr;
        Particle* ParticleFirst = nullptr;

        for (UnsignedInt IndexOfBead = 0; IndexOfBead < Beads.size(); IndexOfBead++)
        {
            const auto PosX = static_cast<UnsignedInt>(std::lround(CentreOfSpaceInVoxels + Beads[IndexOfBead].X / NanometresPerVoxel));
            const auto PosY = static_cast<UnsignedInt>(std::lround(CentreOfSpaceInVoxels + Beads[IndexOfBead].Y / NanometresPerVoxel));
            const auto PosZ = static_cast<UnsignedInt>(std::lround(CentreOfSpaceInVoxels + Beads[IndexOfBead].Z / NanometresPerVoxel));

            const UnsignedInt PositionInGenomeInBasePairs = IndexOfBead * NumberOfBasePairsPerBead;

            // the first letter of the stretch the bead holds, so everything which reads ChainId still gets a base
            const ChainIdUInt16Type ChainId = (PositionInGenomeInBasePairs < SequenceOfGenome.size() ? CellEngineUseful::GetChainIdFromLetterForDNAorRNA(SequenceOfGenome[PositionInGenomeInBasePairs]) : static_cast<ChainIdUInt16Type>(1));

            const UniqueIdUInt64Type ParticleUniqueId = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), CellEngineConfigDataObject.DNAIdentifier, ChainId, 0, PositionInGenomeInBasePairs, 0, (PositionInGenomeInBasePairs + NumberOfBasePairsPerBead <= SequenceOfGenome.size() ? SequenceOfGenome.substr(PositionInGenomeInBasePairs, NumberOfBasePairsPerBead) : string()), CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor())));

            Particle& ParticleObject = GetParticleFromUniqueId(ParticleUniqueId);

            if (ParticlePrevious != nullptr)
                Particle::InsertAfterGivenNode(ParticlePrevious, &ParticleObject);
            else
                ParticleFirst = &ParticleObject;

            if (GenerateParticleVoxelsWhenSelectedSpaceIsFree(ParticleUniqueId, PosX, PosY, PosZ, RadiusOfBeadInVoxels, RadiusOfBeadInVoxels, RadiusOfBeadInVoxels, 0, 0, 0, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, &CellEngineParticlesVoxelsShapesGenerator::CheckFreeSpaceForEllipsoidSelectedSpace, &CellEngineParticlesVoxelsShapesGenerator::SetValueToVoxelsForEllipsoidSelectedSpace) == true)
                NumberOfBeadsDrawn++;

            Genomes[0].emplace_back(ParticleUniqueId);

            ParticlePrevious = &ParticleObject;
        }

        // the chromosome of a bacterium is CIRCULAR - the last bead is linked back to the first one, so a walk along Prev or Next never
        // meets an end and the assumption the parallel algorithm relies on, that the chain is never broken, holds everywhere
        if (ParticleFirst != nullptr && ParticlePrevious != nullptr && ParticleFirst != ParticlePrevious)
        {
            ParticlePrevious->Next = ParticleFirst;
            ParticleFirst->Prev = ParticlePrevious;
        }
    }
    CATCH("drawing chain of beads of chromosome into voxel space")

    return NumberOfBeadsDrawn;
}

bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GenerateChromosomeOfWholeCellAsChainOfBeads(const UnsignedInt NumberOfBasePairsOfGenome, const bool TakeRibosomesAsObstacles, const std::uint64_t Seed)
{
    bool ChromosomeWasGenerated = false;

    try
    {
        EraseAllDNAParticles();

        const UnsignedInt NumberOfParticlesBeforeGeneration = Particles.size();

        const UnsignedInt NumberOfBasePairsOfGenomeUsed = (NumberOfBasePairsOfGenome == 0 ? (GenomesLines.empty() == true || GenomesLines[0].empty() == true ? 543379 : GenomesLines[0].size()) : NumberOfBasePairsOfGenome);

        ChromosomeChainParameters ParametersOfChain = CellEngineChromosomeChainGenerator::GetParametersForVoxelSpaceOfSize(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, NumberOfBasePairsOfGenomeUsed);
        ParametersOfChain.Seed = Seed;

        const vector<ChromosomeObstacleSphere> Obstacles = (TakeRibosomesAsObstacles == true ? GetObstaclesForChromosomeFromParticlesAlreadyPlaced() : vector<ChromosomeObstacleSphere>());

        LoggersManagerObject.Log(STREAM("GENERATION OF CHROMOSOME: genome = " << NumberOfBasePairsOfGenomeUsed << " bp, beads asked = " << ParametersOfChain.NumberOfBeads << ", obstacles = " << Obstacles.size() << ", voxel = " << CellEngineChromosomeChainGenerator::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension) << " nm"));

        CellEngineChromosomeChainGenerator ChainGeneratorObject;
        ChromosomeWasGenerated = ChainGeneratorObject.GenerateCircularChromosome(ParametersOfChain, Obstacles);

        StatisticsOfLastGeneratedChromosome = ChainGeneratorObject.GetStatistics();

        const UnsignedInt NumberOfBeadsDrawn = DrawChainOfBeadsOfChromosomeIntoVoxelSpace(ChainGeneratorObject.GetBeads(), StatisticsOfLastGeneratedChromosome.NumberOfBasePairsPerBead);

        GetMinMaxCoordinatesForDNA();

        LoggersManagerObject.Log(STREAM("CHROMOSOME: beads = " << StatisticsOfLastGeneratedChromosome.NumberOfBeadsGenerated << " of " << StatisticsOfLastGeneratedChromosome.NumberOfBasePairsPerBead << " bp, drawn into voxels = " << NumberOfBeadsDrawn << ", particles added = " << Particles.size() - NumberOfParticlesBeforeGeneration));
        LoggersManagerObject.Log(STREAM("CHROMOSOME: contour = " << StatisticsOfLastGeneratedChromosome.ContourLengthInNm << " nm, spacing = " << StatisticsOfLastGeneratedChromosome.AchievedBeadSpacingInNm << " nm, radius of gyration = " << StatisticsOfLastGeneratedChromosome.RadiusOfGyrationInNm << " nm, persistence length = " << StatisticsOfLastGeneratedChromosome.MeasuredPersistenceLengthInNm << " nm"));
        LoggersManagerObject.Log(STREAM("CHROMOSOME: overlapping beads = " << StatisticsOfLastGeneratedChromosome.NumberOfOverlappingBeads << " (before relaxation " << StatisticsOfLastGeneratedChromosome.NumberOfOverlappingBeadsBeforeRelaxation << "), in obstacles = " << StatisticsOfLastGeneratedChromosome.NumberOfBeadsOverlappingObstacles << ", outside cell = " << StatisticsOfLastGeneratedChromosome.NumberOfBeadsOutsideConfiningSphere << ", time = " << StatisticsOfLastGeneratedChromosome.TimeOfGenerationInSeconds << " s"));
    }
    CATCH("generating chromosome of whole cell as chain of beads")

    return ChromosomeWasGenerated;
}
