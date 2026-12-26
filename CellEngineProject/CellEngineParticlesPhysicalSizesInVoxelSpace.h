
#ifndef CELL_ENGINE_PARTICLES_PHYSICAL_SIZES_IN_VOXEL_SPACE_H
#define CELL_ENGINE_PARTICLES_PHYSICAL_SIZES_IN_VOXEL_SPACE_H

#include <cmath>
#include <algorithm>

#include "CellEngineTypes.h"
#include "CellEngineParticleKind.h"
#include "CellEngineConfigData.h"

// [SIZES 2026-12] NEW FILE
//
// WHY THIS FILE EXISTS
//
// The sizes used until now are divisors of Radius1ForGenerationOfParticles (a ribosome is Radius1/20, a polymerase Radius1/24) and, for
// every other protein, the cube root of the length of its gene divided by DivisionFactorForGeneratingPositionsOfParticles. With a division
// factor of 1.0 the proteins of the proteomics file take 4.729e7 nm3, which is 141% of the volume of the whole cell, so the generator can
// not place them and they are, as spheres, about twelve times too large in volume. This file gives every particle a radius from its mass
// instead, with the rule which the structures of real proteins follow:
//
//     radius in nanometres = 0.066 * (mass in daltons)^(1/3)
//
// The rule is checked against the ribosome of this organism: 2.3 MDa gives 8.7 nm against the 10 nm which is measured, so it is right to
// about 15% for the largest particle of the cell, and that is the accuracy which a voxel of 0.5 to 2.0 nm can show anyway.
//
// With physical radii the proteins take 3.988e6 nm3, which is 11.9% of the cell, and the whole budget of the cell comes out as
//
//     ribosomes   500 of radius 10.0 nm      6.2%
//     chromosome  54338 beads of radius 1.7 nm   3.3%
//     proteins    77764 copies               11.9%
//     metabolites about 1.1e6 copies          1.6%
//     ---------------------------------------------
//     together                               about 23%
//
// which is the crowding that this organism is measured to have. The whole change in linear size is a factor of 2.28 at 1024^3, and that
// is where the value of DivisionFactorForGeneratingPositionsOfParticles in the configuration file comes from. The factor is a function of
// the edge of the box, because a voxel is a different number of nanometres in every box:
//
//     1024^3 -> 0.5 nm per voxel -> 2.28        512^3 -> 1.0 nm -> 4.57
//      256^3 -> 2.0 nm per voxel -> 9.13       2048^3 -> 0.25 nm -> 1.14
//
// NOTHING HERE CHANGES THE FULL ATOM SIMULATION SPACE. Every function of this file is called only from the generators of the voxel
// simulation space.

namespace CellEngineParticlesPhysicalSizesInVoxelSpace
{
    // the radius of the modelled cell is 0.390625 of the edge of the box in every configuration of the project, and the radius of
    // JCVI-syn3A is 200 nm, so one voxel is 200 / (0.390625 * edge) nanometres
    // [PART OF A BIGGER BOX 2026-12] NEW: when the box which is really allocated stands for a PART of a bigger box, the scale of the voxel
    // must come from the bigger box and not from the edge which is allocated, or every size in voxels would be wrong. Zero, the default,
    // means that the real edge decides, which is what every normal run does. It is set only by a test which models a part of a cell.
    inline UnsignedInt SizeOfSimulationSpaceWhoseScaleOfVoxelIsToBeUsed = 0;

    [[nodiscard]] inline double GetNanometresPerVoxel(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
    {
        const UnsignedInt SizeWhichDecidesTheScaleOfVoxel = SizeOfSimulationSpaceWhoseScaleOfVoxelIsToBeUsed != 0 ? SizeOfSimulationSpaceWhoseScaleOfVoxelIsToBeUsed : SizeOfSimulationSpaceInEachDimension;

        return 200.0 / (0.390625 * static_cast<double>(SizeWhichDecidesTheScaleOfVoxel));
    }

    [[nodiscard]] inline double GetRadiusInNanometresFromMolecularMass(const double MolecularMassInDaltons)
    {
        return MolecularMassInDaltons <= 0.0 ? 0.0 : 0.066 * std::cbrt(MolecularMassInDaltons);
    }

    // the mean mass of a residue of a protein is 110 Da, and three nucleotides of a gene code for one residue
    [[nodiscard]] inline double GetMolecularMassOfProteinFromLengthOfGene(const UnsignedInt LengthOfGeneInNucleotides)
    {
        return 110.0 * static_cast<double>(LengthOfGeneInNucleotides) / 3.0;
    }

    // the measured radii of the particles which are not single proteins and for which the mass rule is not the best source
    constexpr double RadiusOfRibosomeInNm = 10.0;
    constexpr double RadiusOfRNAPolymeraseInNm = 6.5;
    constexpr double RadiusOfDNAPolymeraseInNm = 7.0;
    constexpr double RadiusOfBeadOfChromosomeInNm = 1.7;
    constexpr double RadiusOfMetaboliteInNm = 0.4;
    constexpr double RadiusOfTransferRNAInNm = 3.5;
    constexpr double RadiusOfMessengerRNAInNm = 5.0;
    // the mean protein of this proteome is 387 residues long, which is 42.6 kDa and a radius of 2.3 nm. It is used when the length of the
    // gene of the particle is not at hand, which happens when only the kind of the particle is known and not the particle itself.
    constexpr double RadiusOfMeanProteinInNm = 2.3;

    [[nodiscard]] inline double GetRadiusInNanometresOfParticleOfType(const ParticlesTypes ParticlesTypesObject, const UnsignedInt LengthOfGeneInNucleotides)
    {
        switch (ParticlesTypesObject)
        {
            case ParticlesTypes::Ribosome : return RadiusOfRibosomeInNm;
            case ParticlesTypes::RNAPolymerase : return RadiusOfRNAPolymeraseInNm;
            case ParticlesTypes::DNAPolymerase : return RadiusOfDNAPolymeraseInNm;
            case ParticlesTypes::DNANucleotide : return RadiusOfBeadOfChromosomeInNm;
            case ParticlesTypes::Lipid : return RadiusOfMetaboliteInNm;
            case ParticlesTypes::tRNA_charged :
            case ParticlesTypes::tRNA_uncharged : return RadiusOfTransferRNAInNm;
            case ParticlesTypes::mRNA :
            case ParticlesTypes::rRNA : return RadiusOfMessengerRNAInNm;
            case ParticlesTypes::Basic : return RadiusOfMetaboliteInNm;

            // every other kind is a protein or a complex of proteins, and the length of its gene gives its mass
            default : return LengthOfGeneInNucleotides == 0 ? RadiusOfMeanProteinInNm : GetRadiusInNanometresFromMolecularMass(GetMolecularMassOfProteinFromLengthOfGene(LengthOfGeneInNucleotides));
        }
    }

    // a particle smaller than one voxel is drawn as one voxel, because a voxel is the smallest thing the space can hold - it is then
    // larger than it should be, and that is the error which a coarse box can not avoid
    [[nodiscard]] inline UnsignedInt GetRadiusInVoxelsOfParticleOfType(const ParticlesTypes ParticlesTypesObject, const UnsignedInt LengthOfGeneInNucleotides, const UnsignedInt SizeOfSimulationSpaceInEachDimension)
    {
        const double RadiusInNanometres = GetRadiusInNanometresOfParticleOfType(ParticlesTypesObject, LengthOfGeneInNucleotides);

        return std::max<UnsignedInt>(1, static_cast<UnsignedInt>(std::lround(RadiusInNanometres / GetNanometresPerVoxel(SizeOfSimulationSpaceInEachDimension))));
    }

    // THE STEP OF TIME OF THE VOXEL SIMULATION SPACE
    //
    // A particle of the voxel space moves by one voxel in one of the 27 directions of its neighbourhood, or stands still. The mean square
    // of the displacement of one step is 2 * (voxel)^2, because six of the 26 directions move it by one voxel, twelve by the root of two
    // and eight by the root of three, and 2 * voxel^2 is what that comes to. Einstein says that this is 6 * D * tau in three dimensions,
    // so the step of time which belongs to a particle of diffusion coefficient D is
    //
    //     tau = (voxel)^2 / (3 * D)
    //
    // The step belongs to the FASTEST particle of the cell, and every slower one stands still in some of the steps, which is what
    // GetHopThresholdOfParticleKind does. With D = 1.0 um^2/s, which is the coefficient of a protein of the cytoplasm of this organism:
    //
    //     1024^3 -> 0.5 nm per voxel ->  83 ns per step      512^3 -> 1.0 nm ->  333 ns per step
    //      256^3 -> 2.0 nm per voxel -> 1.33 us per step     2048^3 -> 0.25 nm ->  21 ns per step
    //
    // The reference work uses a lattice of 8 nm with 30 us (2022) and of 10 nm with 50 us (4DWCM), which are far larger steps, because
    // there a whole sub-volume holds many particles and the method is not a walk of single particles. The doubling time of this organism
    // is 110 minutes, so a whole cell cycle at 1024^3 is 8.0e10 steps, which no machine will run. What the voxel space can do is a window
    // of the life of the cell: one second of the life of the cell is 1.2e7 steps at 1024^3 and 7.5e5 steps at 256^3.
    constexpr double DiffusionCoefficientOfFastestParticleInSquareMicrometresPerSecond = 1.0;

    [[nodiscard]] inline double GetStepOfTimeInSeconds(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
    {
        const double SizeOfVoxelInMetres = GetNanometresPerVoxel(SizeOfSimulationSpaceInEachDimension) * 1.0e-9;
        const double DiffusionCoefficientInSquareMetresPerSecond = DiffusionCoefficientOfFastestParticleInSquareMicrometresPerSecond * 1.0e-12;

        return SizeOfVoxelInMetres * SizeOfVoxelInMetres / (3.0 * DiffusionCoefficientInSquareMetresPerSecond);
    }

    // THE MEMBRANE
    //
    // The membrane of a cell with no wall is a bilayer of 4 to 5 nanometres, and the reference keeps beside it a separate region of outer
    // cytoplasm. Both are true at once and there is no contradiction between them: the bilayer is the lipid, the region beside it is where
    // the proteins which sit in the membrane and hang from it have their bulk. So the membrane here is two shells. The inner one is the
    // bilayer, 5 nm thick, and it starts at the radius of the cell. The outer one is the peripheral layer, 10 nm thick, and the proteins of
    // the membrane are placed in it. Below 512^3 a voxel is 2 nm, so the bilayer is only two or three voxels thick and the two shells are
    // the smallest they can be while still being two.
    constexpr double ThicknessOfBilayerOfMembraneInNm = 5.0;
    constexpr double ThicknessOfPeripheralLayerOfMembraneInNm = 10.0;

    [[nodiscard]] inline UnsignedInt GetRadiusOfCellInVoxels(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
    {
        return static_cast<UnsignedInt>(std::lround(0.390625 * static_cast<double>(SizeOfSimulationSpaceInEachDimension)));
    }

    [[nodiscard]] inline UnsignedInt GetThicknessInVoxels(const double ThicknessInNanometres, const UnsignedInt SizeOfSimulationSpaceInEachDimension)
    {
        return std::max<UnsignedInt>(1, static_cast<UnsignedInt>(std::lround(ThicknessInNanometres / GetNanometresPerVoxel(SizeOfSimulationSpaceInEachDimension))));
    }

    // the value which DivisionFactorForGeneratingPositionsOfParticles has to hold so that the old formula
    // radius = (length of gene)^(1/3) / DivisionFactor gives the physical radius of a mean protein of this proteome
    [[nodiscard]] inline double GetDivisionFactorForGeneratingPositionsOfParticles(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
    {
        return 2.28 * 1024.0 / static_cast<double>(SizeOfSimulationSpaceInEachDimension);
    }
}

#endif
