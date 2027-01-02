
#include <cmath>
#include <chrono>

#include <numbers>
#include <random>

#include "CellEngineParticlesKindsManager.h"
#include "CellEngineComplexesLocationsOfGenomeLoader.h"
#include "CellEngineRealRandomParticlesInVoxelSpaceGenerator.h"
#include "CellEngineParticlesPhysicalSizesInVoxelSpace.h"

#ifdef USING_MODULES
import CellEngineColors;
#else
#include "CellEngineColors.h"
#endif

using namespace std;

// [MEMBRANE 2026-12] NEW FILE
//
// THE MEMBRANE IS TWO SHELLS AND NOT ONE
//
// The membrane of a cell with no wall is a bilayer of 4 to 5 nanometres, and the reference model keeps beside it a separate region of outer
// cytoplasm. Both are right and they do not contradict each other: the bilayer is the lipid, and the region beside it is where the proteins
// which sit in the membrane and hang from it have their bulk. So:
//
//   the bilayer           starts at the radius of the cell and is 5 nm thick
//   the peripheral layer  starts where the bilayer ends and is 10 nm thick, and the membrane proteins live in it
//
// HOW MANY LIPIDS, AND WHY FILLING THE SHELL IS WRONG
//
// The surface of the cell is 5.03e5 nm2 and a lipid headgroup covers about 0.65 nm2, so with two leaflets the real membrane holds about
// 1.55e6 lipid molecules. Filling the whole 5 nm shell with one particle per voxel would place 2.01e7 of them at 1024^3, which is THIRTEEN
// TIMES too many - the same mistake as sizing a protein by the cube root of the length of its gene. A lipid is about 2.5 nm long and 0.8 nm
// wide: it spans half the bilayer, it is not a cube of half a nanometre.
//
// One spherical layer of voxels is 2.01e6 particles at 1024^3 and two layers, one per leaflet, is 4.02e6. The real number sits between
// them, so TwoLeaflets is the physically honest model and FillWholeShell is kept only so the two can be compared.
//
// A COMPLETE LAYER OF LIPIDS SEALS THE CELL. Nothing can then cross it, so the transport reactions of the 86 extracellular species will
// never fire unless channels are made on purpose. WithoutLipidParticles leaves the boundary open and lets the reactions do the transport,
// which is what the code did before this file existed.

UnsignedInt CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetExpectedNumberOfParticlesOfMembraneBilayer(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
{
    if (CellEngineConfigDataObject.TypeOfGenerationOfMembraneBilayer == CellEngineConfigData::TypesOfGenerationOfMembraneBilayer::WithoutLipidParticles)
        return 0;

    const double RadiusOfCellInVoxels = static_cast<double>(CellEngineParticlesPhysicalSizesInVoxelSpace::GetRadiusOfCellInVoxels(SizeOfSimulationSpaceInEachDimension));
    const double NumberOfVoxelsOfOneLayer = 4.0 * numbers::pi * RadiusOfCellInVoxels * RadiusOfCellInVoxels;

    switch (CellEngineConfigDataObject.TypeOfGenerationOfMembraneBilayer)
    {
        case CellEngineConfigData::TypesOfGenerationOfMembraneBilayer::OneLeaflet : return static_cast<UnsignedInt>(NumberOfVoxelsOfOneLayer);
        case CellEngineConfigData::TypesOfGenerationOfMembraneBilayer::TwoLeaflets : return static_cast<UnsignedInt>(2.0 * NumberOfVoxelsOfOneLayer);
        case CellEngineConfigData::TypesOfGenerationOfMembraneBilayer::FillWholeShell : return static_cast<UnsignedInt>(NumberOfVoxelsOfOneLayer * static_cast<double>(CellEngineParticlesPhysicalSizesInVoxelSpace::GetThicknessInVoxels(CellEngineParticlesPhysicalSizesInVoxelSpace::ThicknessOfBilayerOfMembraneInNm, SizeOfSimulationSpaceInEachDimension)));

        default : return 0;
    }
}

// the radii, in voxels, of the two shells of the membrane
void CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetRadiiOfShellsOfMembraneInVoxels(UnsignedInt& RadiusOfStartOfBilayer, UnsignedInt& RadiusOfEndOfBilayer, UnsignedInt& RadiusOfEndOfPeripheralLayer)
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;

    RadiusOfStartOfBilayer = CellEngineParticlesPhysicalSizesInVoxelSpace::GetRadiusOfCellInVoxels(SizeOfSpace);
    RadiusOfEndOfBilayer = RadiusOfStartOfBilayer + CellEngineParticlesPhysicalSizesInVoxelSpace::GetThicknessInVoxels(CellEngineParticlesPhysicalSizesInVoxelSpace::ThicknessOfBilayerOfMembraneInNm, SizeOfSpace);
    RadiusOfEndOfPeripheralLayer = RadiusOfEndOfBilayer + CellEngineParticlesPhysicalSizesInVoxelSpace::GetThicknessInVoxels(CellEngineParticlesPhysicalSizesInVoxelSpace::ThicknessOfPeripheralLayerOfMembraneInNm, SizeOfSpace);
}

UniqueIdUInt32Type CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetParticleKindIdOfLipid()
{
    for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
        for (const auto& ParticleKindSpecialDataObject : ParticleKindObject.second.ParticleKindSpecialDataSector)
            if (ParticleKindSpecialDataObject.ParticleType == ParticlesTypes::Lipid)
                return ParticleKindObject.second.ParticleKindId;

    return 0;
}

// one lipid particle in one voxel, placed only where the voxel is free
bool CellEngineRealRandomParticlesInVoxelSpaceGenerator::AddOneLipidParticleOfMembrane(const UniqueIdUInt32Type ParticleKindIdOfLipid, const UnsignedInt PosX, const UnsignedInt PosY, const UnsignedInt PosZ)
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;

    if (PosX >= SizeOfSpace || PosY >= SizeOfSpace || PosZ >= SizeOfSpace)
        return false;

    if (GetSpaceVoxel(PosX, PosY, PosZ) != GetZeroSimulationSpaceVoxel())
        return false;

    const UniqueIdUInt64Type ParticleUniqueId = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ParticleKindIdOfLipid, 0, -1, 0, 0, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor())));

    // the last three arguments are the SIZE of the cuboid, not an offset: with zeroes the loops of
    // SetValueToVoxelsForCuboidSelectedSpace never run and the particle ends up holding no voxels at all, which is what happened in v12 -
    // the lipids existed as particles and occupied nothing, so they neither filled the membrane nor blocked anything.
    Particle& ParticleOfLipid = GetParticleFromUniqueId(ParticleUniqueId);

    SetValueToVoxelsForCuboidSelectedSpace(&ParticleOfLipid.ListOfVoxels, ParticleUniqueId, PosX, PosY, PosZ, 1, 1, 1, 1, 1, 1);

    // the centre MUST be set: a particle is assigned to its block and its sector by its centre alone, so a lipid left with the default
    // centre of (0,0,0) would be handled as if it stood at the origin of the space instead of in the membrane.
    ParticleOfLipid.Center = vector3_Real32{ static_cast<RealType>(PosX), static_cast<RealType>(PosY), static_cast<RealType>(PosZ) };

    return true;
}

// Walks the whole bounding cube of the membrane once and keeps the voxels whose distance from the centre falls inside the chosen leaflet or
// leaflets. One pass, integer arithmetic for the distance, no allocation inside the loop - at 1024^3 it visits about 1.1e9 voxels, so the
// body of the loop has to stay this small.
UnsignedInt CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateLipidParticlesBetweenRadii(const UniqueIdUInt32Type ParticleKindIdOfLipid, const UnsignedInt RadiusOfStart, const UnsignedInt RadiusOfEnd)
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;
    const SignedInt CentreOfSpace = static_cast<SignedInt>(SizeOfSpace / 2);

    // the band is HALF OPEN: a voxel belongs to it when its distance from the centre is at least RadiusOfStart and less than RadiusOfEnd.
    // Comparing the squared distance for equality with one squared radius would keep only the few voxels which land exactly on that sphere -
    // 147 of them instead of the 125,663 of a whole layer at 256^3 - so one leaflet is asked for as (R, R + 1).
    const UnsignedInt SquareOfRadiusOfStart = RadiusOfStart * RadiusOfStart;
    const UnsignedInt SquareOfRadiusOfEnd = RadiusOfEnd * RadiusOfEnd;

    const SignedInt LowestPosition = max<SignedInt>(0, CentreOfSpace - static_cast<SignedInt>(RadiusOfEnd) - 1);
    const SignedInt HighestPosition = min<SignedInt>(static_cast<SignedInt>(SizeOfSpace) - 1, CentreOfSpace + static_cast<SignedInt>(RadiusOfEnd) + 1);

    UnsignedInt NumberOfLipidParticlesAdded = 0;

    for (SignedInt PosZ = LowestPosition; PosZ <= HighestPosition; PosZ++)
    {
        const SignedInt DistanceZ = PosZ - CentreOfSpace;
        const SignedInt SquareOfDistanceZ = DistanceZ * DistanceZ;

        for (SignedInt PosY = LowestPosition; PosY <= HighestPosition; PosY++)
        {
            const SignedInt DistanceY = PosY - CentreOfSpace;
            const SignedInt SquareOfDistanceZAndY = SquareOfDistanceZ + DistanceY * DistanceY;

            if (static_cast<UnsignedInt>(SquareOfDistanceZAndY) > SquareOfRadiusOfEnd)
                continue;

            for (SignedInt PosX = LowestPosition; PosX <= HighestPosition; PosX++)
            {
                const SignedInt DistanceX = PosX - CentreOfSpace;
                const UnsignedInt SquareOfDistance = static_cast<UnsignedInt>(SquareOfDistanceZAndY + DistanceX * DistanceX);

                if (SquareOfDistance < SquareOfRadiusOfStart || SquareOfDistance >= SquareOfRadiusOfEnd)
                    continue;

                if (AddOneLipidParticleOfMembrane(ParticleKindIdOfLipid, static_cast<UnsignedInt>(PosX), static_cast<UnsignedInt>(PosY), static_cast<UnsignedInt>(PosZ)) == true)
                    NumberOfLipidParticlesAdded++;
            }
        }
    }

    return NumberOfLipidParticlesAdded;
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateMembraneBilayerOfWholeCell()
{
    try
    {
        const auto TimeOfStart = chrono::high_resolution_clock::now();

        UnsignedInt RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer;
        GetRadiiOfShellsOfMembraneInVoxels(RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer);

        const auto TypeOfGeneration = CellEngineConfigDataObject.TypeOfGenerationOfMembraneBilayer;

        LoggersManagerObject.Log(STREAM("MEMBRANE: bilayer from radius " << RadiusOfStartOfBilayer << " to " << RadiusOfEndOfBilayer << " voxels, peripheral layer to " << RadiusOfEndOfPeripheralLayer << " voxels, about " << GetExpectedNumberOfParticlesOfMembraneBilayer(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension) << " lipid particles expected"));

        if (TypeOfGeneration == CellEngineConfigData::TypesOfGenerationOfMembraneBilayer::WithoutLipidParticles)
        {
            LoggersManagerObject.Log(STREAM("MEMBRANE: no lipid particles generated - the membrane stays a radius for placing the proteins and for the boundary of the extracellular space, and the cell is not sealed"));

            return;
        }

        const UniqueIdUInt32Type ParticleKindIdOfLipid = GetParticleKindIdOfLipid();

        if (ParticleKindIdOfLipid == 0)
        {
            LoggersManagerObject.Log(STREAM("MEMBRANE: NO KIND OF PARTICLE OF TYPE LIPID EXISTS - the bilayer can not be generated"));

            return;
        }

        UnsignedInt NumberOfLipidParticlesAdded = 0;

        switch (TypeOfGeneration)
        {
            // the inner leaflet alone, which is the cheapest model that still shows a membrane
            case CellEngineConfigData::TypesOfGenerationOfMembraneBilayer::OneLeaflet :
                NumberOfLipidParticlesAdded = GenerateLipidParticlesBetweenRadii(ParticleKindIdOfLipid, RadiusOfStartOfBilayer, RadiusOfStartOfBilayer + 1);
                break;

            // both leaflets, one layer of voxels each, at the two faces of the bilayer - the count closest to the real 1.55e6 lipids
            case CellEngineConfigData::TypesOfGenerationOfMembraneBilayer::TwoLeaflets :
                NumberOfLipidParticlesAdded = GenerateLipidParticlesBetweenRadii(ParticleKindIdOfLipid, RadiusOfStartOfBilayer, RadiusOfStartOfBilayer + 1);
                NumberOfLipidParticlesAdded += GenerateLipidParticlesBetweenRadii(ParticleKindIdOfLipid, RadiusOfEndOfBilayer, RadiusOfEndOfBilayer + 1);
                break;

            // the whole thickness of the bilayer filled voxel by voxel - thirteen times too many lipids, kept only for comparison
            case CellEngineConfigData::TypesOfGenerationOfMembraneBilayer::FillWholeShell :
                NumberOfLipidParticlesAdded = GenerateLipidParticlesBetweenRadii(ParticleKindIdOfLipid, RadiusOfStartOfBilayer, RadiusOfEndOfBilayer);
                break;

            default : break;
        }

        LoggersManagerObject.Log(STREAM("MEMBRANE: " << NumberOfLipidParticlesAdded << " lipid particles added in " << chrono::duration<double>(chrono::high_resolution_clock::now() - TimeOfStart).count() << " s - THE CELL IS NOW SEALED, so transport reactions need channels made on purpose"));
    }
    CATCH("generating membrane bilayer of whole cell")
}

// the proteins which sit in the membrane go into the PERIPHERAL layer, outside the bilayer, where their bulk really is
void CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateMembraneProteinsInPeripheralLayer()
{
    try
    {
        UnsignedInt RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer;
        GetRadiiOfShellsOfMembraneInVoxels(RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer);

        LoggersManagerObject.Log(STREAM("MEMBRANE PROTEINS: placed in the shell from radius " << RadiusOfEndOfBilayer << " to " << RadiusOfEndOfPeripheralLayer << " voxels"));

        InsertNewRandomParticlesForType(ParticlesTypes::MembraneProtein, false, RadiusOfEndOfPeripheralLayer, RadiusOfEndOfPeripheralLayer - RadiusOfEndOfBilayer);
    }
    CATCH("generating membrane proteins in peripheral layer")
}

// [PHASES 2026-12] NEW: every particle goes but the nucleic acids, so the rest of the cell can be generated again around a chromosome which
// is already in place. Without it GenerateAllRealRandomParticles destroyed a chromosome generated before it.
void CellEngineRealRandomParticlesInVoxelSpaceGenerator::ClearAllParticlesExceptNucleicAcids()
{
    try
    {
        std::vector<UniqueIdUInt64Type> UniqueIdsOfParticlesToRemove;

        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
        {
            if (CellEngineUseful::IsDNAorRNA(ParticleKindObject.second.ParticleKindId) == true)
                continue;

            for (const auto ParticleUniqueId : GetAllParticlesWithChosenParticleKindId(ParticleKindObject.second.ParticleKindId))
                UniqueIdsOfParticlesToRemove.emplace_back(ParticleUniqueId);
        }

        for (const auto ParticleUniqueId : UniqueIdsOfParticlesToRemove)
            RemoveParticle(ParticleUniqueId, true, false, false);

        LoggersManagerObject.Log(STREAM("CLEARED " << UniqueIdsOfParticlesToRemove.size() << " PARTICLES AND KEPT THE NUCLEIC ACIDS - " << GetNumberOfAllParticlesInSpace() << " particles left in the space"));
    }
    CATCH("clearing all particles except nucleic acids")
}

UnsignedInt CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetNumberOfAllParticlesInSpace() const
{
    UnsignedInt NumberOfAllParticles = 0;

    for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
        NumberOfAllParticles += GetNumberOfParticlesWithChosenParticleKindId(ParticleKindObject.second.ParticleKindId);

    return NumberOfAllParticles;
}

// [COMPLEXES 2026-12] NEW: the macromolecular complexes which sit in or on the membrane carry the compartment m in Syn3A_updated_Ver1.xml
// and Syn3A_updated_Ver2.xml. They are placed in the peripheral layer, beside the single proteins of the membrane. With the file that has no
// complexes there is no kind of compartment m at all and this does nothing.
void CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateComplexesOfMembraneInPeripheralLayer()
{
    try
    {
        UnsignedInt RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer;
        GetRadiiOfShellsOfMembraneInVoxels(RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer);

        for (const auto ParticleTypeOfComplexOfMembrane : { ParticlesTypes::Basic, ParticlesTypes::OtherProtein, ParticlesTypes::MembraneProtein, ParticlesTypes::Other })
            InsertNewRandomParticlesForType(ParticleTypeOfComplexOfMembrane, false, RadiusOfEndOfPeripheralLayer, RadiusOfEndOfPeripheralLayer - RadiusOfEndOfBilayer, "m");
    }
    CATCH("generating complexes of membrane in peripheral layer")
}

// [V33 2027-01] NEW AND THIS IS THE ONE WHICH MUST BE USED - counts EVERY particle of EVERY type in ONE SINGLE PASS over the particles.
//
// WHY IT HAD TO BE WRITTEN. The two functions below it count by asking, for one kind or for one type at a time, how many particles of that kind
// there are - and each of those questions SWEEPS THE WHOLE SPACE, every sector of it. With one sector that costs nothing. With the space of a
// whole cell of 1024 voxels divided into 32 sectors in each direction, there are 32768 sectors, and asking the question once for each of about
// 1538 kinds of particle and once for each of 21 types of particle comes to more than ONE THOUSAND MILLION sweeps of a sector - and all of it
// happens twice for every part of the generation, once before the part and once after it, only to say how many particles the part added. That is
// what made the first part of the generation look as though the program had stopped: it had not stopped, it was counting.
//
// THIS ONE walks the particles once, looks up the kind of each particle to learn its type, and raises the count of that type. The cost no longer
// depends on the number of kinds or the number of types at all, only on how many particles there really are.
std::vector<UnsignedInt> CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetNumbersOfParticlesInSpacePerTypeInOnePass(UnsignedInt& NumberOfAllParticlesInSpace) const
{
    std::vector<UnsignedInt> NumbersOfParticlesPerType(static_cast<UnsignedInt>(ParticlesTypes::UnknownParticleKind) + 1, 0);

    NumberOfAllParticlesInSpace = 0;

    try
    {
        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
        {
            NumberOfAllParticlesInSpace++;

            const auto KindOfThisParticle = ParticlesKindsManagerObject.ParticlesKinds.find(ParticleObject.second.ParticleKindId);

            const UnsignedInt IndexOfTheType = KindOfThisParticle != ParticlesKindsManagerObject.ParticlesKinds.end() && KindOfThisParticle->second.ParticleKindSpecialDataSector.empty() == false
                ? static_cast<UnsignedInt>(KindOfThisParticle->second.ParticleKindSpecialDataSector[0].ParticleType)
                : static_cast<UnsignedInt>(ParticlesTypes::UnknownParticleKind);

            NumbersOfParticlesPerType[IndexOfTheType < NumbersOfParticlesPerType.size() ? IndexOfTheType : NumbersOfParticlesPerType.size() - 1]++;
        }
    }
    CATCH("counting the particles of every type in one pass")

    return NumbersOfParticlesPerType;
}

// [PER TYPE 2026-12] NEW: one pass over the kinds of this type, so a phase pays for it twice and not once per particle
UnsignedInt CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetNumberOfParticlesInSpaceOfParticleType(const ParticlesTypes ParticlesTypesObject) const
{
    UnsignedInt NumberOfParticlesOfType = 0;

    for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
        if (ParticleKindObject.second.ParticleKindSpecialDataSector.empty() == false && ParticleKindObject.second.ParticleKindSpecialDataSector[0].ParticleType == ParticlesTypesObject)
            NumberOfParticlesOfType += GetNumberOfParticlesWithChosenParticleKindId(ParticleKindObject.second.ParticleKindId);

    return NumberOfParticlesOfType;
}

// a uniform real number in [0,1) for choosing the direction of a complex across the membrane. The generator of particles is not on the hot
// path of the simulation, so an engine of its own costs nothing and keeps the placement reproducible from one seed.
double CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetUniformRandomRealValueForPlacingComplexes()
{
    static std::mt19937_64 RandomEngineForPlacingComplexes{ 20261223ULL };
    static std::uniform_real_distribution<double> UniformDistributionForPlacingComplexes{ 0.0, 1.0 };

    return UniformDistributionForPlacingComplexes(RandomEngineForPlacingComplexes);
}

// [TRANSMEMBRANE 2026-12] NEW: one complex laid ALONG THE RADIUS of the cell, from the inner face of the bilayer to the outer face, so that
// it genuinely crosses the membrane. The direction is the unit vector from the centre of the cell to the chosen point, and the voxels are
// written one after another along it. No rotation is stored anywhere: the list of voxels IS the orientation, and the end which faces out is
// the voxel at the greatest distance from the centre, which GetRadiusOfOuterEndOfParticle below reads back.
bool CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateOneComplexCrossingMembrane(const UniqueIdUInt32Type ParticleKindIdOfComplex, const double DirectionX, const double DirectionY, const double DirectionZ, const UnsignedInt RadiusOfStartOfBilayer, const UnsignedInt RadiusOfEndOfPeripheralLayer)
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;
    const double CentreOfSpaceInVoxels = 0.5 * static_cast<double>(SizeOfSpace);

    // the complex starts one voxel inside the inner face and ends at the outer edge of the peripheral layer, so both of its ends stick out
    // of the lipid and a substrate can reach them from the cytoplasm on one side and from outside the cell on the other
    const UnsignedInt RadiusOfInnerEnd = RadiusOfStartOfBilayer > 1 ? RadiusOfStartOfBilayer - 1 : RadiusOfStartOfBilayer;
    const UnsignedInt RadiusOfOuterEnd = RadiusOfEndOfPeripheralLayer;

    ListOfVoxelsType ListOfVoxelsOfComplex;
    ListOfVoxelsOfComplex.reserve(RadiusOfOuterEnd - RadiusOfInnerEnd + 1);

    for (UnsignedInt RadiusOfVoxel = RadiusOfInnerEnd; RadiusOfVoxel <= RadiusOfOuterEnd; RadiusOfVoxel++)
    {
        const auto PosX = static_cast<SignedInt>(llround(CentreOfSpaceInVoxels + DirectionX * static_cast<double>(RadiusOfVoxel)));
        const auto PosY = static_cast<SignedInt>(llround(CentreOfSpaceInVoxels + DirectionY * static_cast<double>(RadiusOfVoxel)));
        const auto PosZ = static_cast<SignedInt>(llround(CentreOfSpaceInVoxels + DirectionZ * static_cast<double>(RadiusOfVoxel)));

        if (PosX < 0 || PosY < 0 || PosZ < 0 || PosX >= static_cast<SignedInt>(SizeOfSpace) || PosY >= static_cast<SignedInt>(SizeOfSpace) || PosZ >= static_cast<SignedInt>(SizeOfSpace))
            return false;

        if (GetSpaceVoxel(PosX, PosY, PosZ) != GetZeroSimulationSpaceVoxel())
            return false;

        ListOfVoxelsOfComplex.emplace_back(vector3_16{ static_cast<std::uint16_t>(PosX), static_cast<std::uint16_t>(PosY), static_cast<std::uint16_t>(PosZ) });
    }

    if (ListOfVoxelsOfComplex.empty() == true)
        return false;

    const UniqueIdUInt64Type ParticleUniqueId = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ParticleKindIdOfComplex, 0, -1, 0, 0, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor())));

    Particle& ParticleOfComplex = GetParticleFromUniqueId(ParticleUniqueId);

    for (const auto& VoxelOfComplex : ListOfVoxelsOfComplex)
        SetValueToVoxelsForCuboidSelectedSpace(&ParticleOfComplex.ListOfVoxels, ParticleUniqueId, VoxelOfComplex.X, VoxelOfComplex.Y, VoxelOfComplex.Z, 1, 1, 1, 1, 1, 1);

    // the centre sits in the middle of the bilayer, which is where the particle is drawn and where diffusion would move it from
    const auto& VoxelOfMiddle = ListOfVoxelsOfComplex[ListOfVoxelsOfComplex.size() / 2];
    ParticleOfComplex.Center = vector3_Real32{ static_cast<RealType>(VoxelOfMiddle.X), static_cast<RealType>(VoxelOfMiddle.Y), static_cast<RealType>(VoxelOfMiddle.Z) };

    return true;
}

// the distance from the centre of the cell of the end of the particle which faces OUT of the cell. A substrate outside the cell meets the
// complex here; a substrate in the cytoplasm meets it at GetRadiusOfInnerEndOfParticle.
double CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetRadiusOfEndOfParticle(const Particle& ParticleObject, const bool OuterEnd)
{
    const double CentreOfSpaceInVoxels = 0.5 * static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

    double RadiusOfEnd = OuterEnd == true ? 0.0 : 1e30;

    for (const auto& VoxelOfParticle : ParticleObject.ListOfVoxels)
    {
        const double DistanceX = static_cast<double>(VoxelOfParticle.X) - CentreOfSpaceInVoxels;
        const double DistanceY = static_cast<double>(VoxelOfParticle.Y) - CentreOfSpaceInVoxels;
        const double DistanceZ = static_cast<double>(VoxelOfParticle.Z) - CentreOfSpaceInVoxels;

        const double RadiusOfVoxel = sqrt(DistanceX * DistanceX + DistanceY * DistanceY + DistanceZ * DistanceZ);

        RadiusOfEnd = OuterEnd == true ? max(RadiusOfEnd, RadiusOfVoxel) : min(RadiusOfEnd, RadiusOfVoxel);
    }

    return RadiusOfEnd;
}

// [TRANSMEMBRANE 2026-12] NEW: every complex which the table of locations says crosses the bilayer, placed across it in the number of copies
// the assembly paper measured. Directions are drawn uniformly on the sphere, so the channels are spread evenly over the membrane.
void CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateComplexesCrossingMembrane()
{
    try
    {
        UnsignedInt RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer;
        GetRadiiOfShellsOfMembraneInVoxels(RadiusOfStartOfBilayer, RadiusOfEndOfBilayer, RadiusOfEndOfPeripheralLayer);

        UnsignedInt NumberOfComplexesPlaced = 0, NumberOfComplexesNotPlaced = 0, NumberOfKindsCrossingMembrane = 0;

        for (const auto& ComplexObject : ComplexesLocationsOfGenomeLoaderObject.GetComplexes())
        {
            if (ComplexObject.IsCrossingMembrane() == false)
                continue;

            const auto ParticleKindObject = ParticlesKindsManagerObject.GetParticleKindFromStrId(ComplexObject.SpeciesIdStr);

            if (ParticleKindObject.has_value() == false)
                continue;

            NumberOfKindsCrossingMembrane++;

            for (UnsignedInt IndexOfCopy = 0; IndexOfCopy < ComplexObject.NumberOfCopiesAtStartOfCellCycle; IndexOfCopy++)
            {
                bool CopyWasPlaced = false;

                for (UnsignedInt IndexOfTry = 0; IndexOfTry < CellEngineConfigDataObject.NumberOfTriesOfPlacingOneComplexCrossingMembrane && CopyWasPlaced == false; IndexOfTry++)
                {
                    // a direction drawn uniformly on the sphere - taking three uniform numbers and normalising would crowd the corners
                    const double CosinusOfPolarAngle = 2.0 * GetUniformRandomRealValueForPlacingComplexes() - 1.0;
                    const double SinusOfPolarAngle = sqrt(max(0.0, 1.0 - CosinusOfPolarAngle * CosinusOfPolarAngle));
                    const double AzimuthalAngle = 2.0 * numbers::pi * GetUniformRandomRealValueForPlacingComplexes();

                    CopyWasPlaced = GenerateOneComplexCrossingMembrane(ParticleKindObject.value().ParticleKindId, SinusOfPolarAngle * cos(AzimuthalAngle), SinusOfPolarAngle * sin(AzimuthalAngle), CosinusOfPolarAngle, RadiusOfStartOfBilayer, RadiusOfEndOfPeripheralLayer);
                }

                CopyWasPlaced == true ? NumberOfComplexesPlaced++ : NumberOfComplexesNotPlaced++;
            }
        }

        LoggersManagerObject.Log(STREAM("COMPLEXES CROSSING THE MEMBRANE: kinds = " << NumberOfKindsCrossingMembrane << ", copies placed = " << NumberOfComplexesPlaced << ", copies not placed = " << NumberOfComplexesNotPlaced << ", each spanning from radius " << (RadiusOfStartOfBilayer > 1 ? RadiusOfStartOfBilayer - 1 : RadiusOfStartOfBilayer) << " to " << RadiusOfEndOfPeripheralLayer << " voxels"));
    }
    CATCH("generating complexes crossing membrane")
}

// [TRANSCRIPTION AND TRANSLATION 2026-12] NEW: places single free particles of one chosen kind at random inside the sphere of the cytoplasm.
// Free means exactly this: the particle has NO link to a previous and NO link to a next nucleotide, so it belongs to no chain, and that is
// the only condition by which SaveFoundFreeNucleotidesAndRNANucleotidesInProximity recognizes a nucleotide as free and offers it to the
// polymerase. Each particle takes ONE voxel, and its centre is set, because a particle is assigned to its block and to its sector by its
// centre alone.
UnsignedInt CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateSingleFreeParticlesOfChosenKindInCytoplasm(const UniqueIdUInt32Type ParticleKindIdOfFreeParticle, const UnsignedInt NumberOfParticlesToGenerate, const UnsignedInt RadiusOfCytoplasmInVoxels)
{
    UnsignedInt NumberOfParticlesGenerated = 0;

    try
    {
        const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;
        const UnsignedInt CentreOfSpace = SizeOfSpace / 2;
        const UnsignedInt MaximalNumberOfTries = NumberOfParticlesToGenerate * 16 + 1024;
        const SignedInt SquareOfRadiusOfCytoplasm = static_cast<SignedInt>(RadiusOfCytoplasmInVoxels) * static_cast<SignedInt>(RadiusOfCytoplasmInVoxels);

        for (UnsignedInt NumberOfTry = 0; NumberOfTry < MaximalNumberOfTries && NumberOfParticlesGenerated < NumberOfParticlesToGenerate; NumberOfTry++)
        {
            const UnsignedInt PosX = static_cast<UnsignedInt>(GetUniformRandomRealValueForPlacingComplexes() * static_cast<double>(SizeOfSpace - 1));
            const UnsignedInt PosY = static_cast<UnsignedInt>(GetUniformRandomRealValueForPlacingComplexes() * static_cast<double>(SizeOfSpace - 1));
            const UnsignedInt PosZ = static_cast<UnsignedInt>(GetUniformRandomRealValueForPlacingComplexes() * static_cast<double>(SizeOfSpace - 1));

            const SignedInt DistanceX = static_cast<SignedInt>(PosX) - static_cast<SignedInt>(CentreOfSpace);
            const SignedInt DistanceY = static_cast<SignedInt>(PosY) - static_cast<SignedInt>(CentreOfSpace);
            const SignedInt DistanceZ = static_cast<SignedInt>(PosZ) - static_cast<SignedInt>(CentreOfSpace);

            if (DistanceX * DistanceX + DistanceY * DistanceY + DistanceZ * DistanceZ > SquareOfRadiusOfCytoplasm)
                continue;

            if (GetSpaceVoxel(PosX, PosY, PosZ) != GetZeroSimulationSpaceVoxel())
                continue;

            const UniqueIdUInt64Type ParticleUniqueId = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ParticleKindIdOfFreeParticle, 0, -1, 0, 0, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor())));

            Particle& ParticleOfFreeKind = GetParticleFromUniqueId(ParticleUniqueId);

            SetValueToVoxelsForCuboidSelectedSpace(&ParticleOfFreeKind.ListOfVoxels, ParticleUniqueId, PosX, PosY, PosZ, 1, 1, 1, 1, 1, 1);

            ParticleOfFreeKind.Center = vector3_Real32{ static_cast<RealType>(PosX), static_cast<RealType>(PosY), static_cast<RealType>(PosZ) };

            NumberOfParticlesGenerated++;
        }
    }
    CATCH("generating single free particles of chosen kind in cytoplasm")

    return NumberOfParticlesGenerated;
}

// [THE PROTEIN IS BORN HERE 2026-12] NEW: creates ONE particle of a chosen kind at a chosen place, taking one voxel, with its centre set.
// It is used when a reaction has to bring a particle into being rather than find one, as the start of translation now does for the protein
// which is being built. If the voxel is already taken the particle is not created and zero is returned, so the caller can give up before it
// has changed anything else.
UniqueIdUInt64Type CellEngineRealRandomParticlesInVoxelSpaceGenerator::AddNewSingleParticleOfChosenKindAtChosenCenter(const UniqueIdUInt32Type ParticleKindIdOfNewParticle, const vector3_Real32& CenterOfNewParticle)
{
    try
    {
        const UnsignedInt PosX = static_cast<UnsignedInt>(CenterOfNewParticle.X);
        const UnsignedInt PosY = static_cast<UnsignedInt>(CenterOfNewParticle.Y);
        const UnsignedInt PosZ = static_cast<UnsignedInt>(CenterOfNewParticle.Z);

        if (PosX >= CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension || PosY >= CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension || PosZ >= CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension)
            return 0;

        if (GetSpaceVoxel(PosX, PosY, PosZ) != GetZeroSimulationSpaceVoxel())
            return 0;

        const UniqueIdUInt64Type ParticleUniqueId = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ParticleKindIdOfNewParticle, 0, -1, 0, 0, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor())));

        Particle& ParticleOfNewKind = GetParticleFromUniqueId(ParticleUniqueId);

        SetValueToVoxelsForCuboidSelectedSpace(&ParticleOfNewKind.ListOfVoxels, ParticleUniqueId, PosX, PosY, PosZ, 1, 1, 1, 1, 1, 1);

        ParticleOfNewKind.Center = vector3_Real32{ static_cast<RealType>(PosX), static_cast<RealType>(PosY), static_cast<RealType>(PosZ) };

        return ParticleUniqueId;
    }
    CATCH("adding new single particle of chosen kind at chosen center")

    return 0;
}
