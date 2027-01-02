
#ifndef CELL_ENGINE_REAL_RANDOM_PARTICLES_GENERATOR_H
#define CELL_ENGINE_REAL_RANDOM_PARTICLES_GENERATOR_H

#include "CellEngineParticleKind.h"
#include "CellEngineRandomDeviceEngine.h"
#include "CellEngineParticlesVoxelsShapesGenerator.h"

class CellEngineRealRandomParticlesInVoxelSpaceGenerator : public CellEngineParticlesVoxelsShapesGenerator, virtual public CellEngineRandomDeviceEngine, virtual public CellEngineBasicParticlesOperations
{
private:
    const UnsignedInt MaxNumberOfTriesToInsertNewParticle = 1000;
    const UnsignedInt MaxNumberOfTriesToFindARandomPositionInCell = 1000;
private:
    UnsignedInt TotalNumberOfAllParticles = 0;
public:
    void GenerateAllRealRandomParticles();
public:
    void UpdateSequence(ParticlesTypes ParticleTypeParam) const;
    static void ShowParticlesKindsData(ParticlesTypes ParticleTypeParam);
protected:
    [[nodiscard]] UnsignedInt GetNumberOfRealParticlesOfKind(ParticlesTypes ParticleTypeParam) const;
    std::tuple<UnsignedInt, UnsignedInt> GetNumberOfParticlesKind(ParticlesTypes ParticleTypeParam, bool AddToTotalNumberOfAllParticles);
    std::tuple<UnsignedInt, UnsignedInt, UnsignedInt> GetRandomPositionInsideSphere(UnsignedInt Radius, UnsignedInt RadiusSize);
public:
    void InsertNewRandomParticlesForType(ParticlesTypes ParticleTypeParam, bool ModifyParticleKindIdForRNA, UnsignedInt Radius, UnsignedInt RadiusSize, const std::string& CompartmentOfParticles = "c");
    // [MEMBRANE 2026-12] NEW: the membrane as two shells - the bilayer of lipid, and the peripheral layer where the proteins of the membrane live
    void GenerateMembraneBilayerOfWholeCell();
    void GenerateMembraneProteinsInPeripheralLayer();
    void GenerateExtracellularParticlesOutsideMembrane();
    void GenerateComplexesOfMembraneInPeripheralLayer();
    // [TRANSCRIPTION AND TRANSLATION 2026-12] NEW: single free particles, belonging to no chain, which transcription and translation need
    UnsignedInt GenerateSingleFreeParticlesOfChosenKindInCytoplasm(UniqueIdUInt32Type ParticleKindIdOfFreeParticle, UnsignedInt NumberOfParticlesToGenerate, UnsignedInt RadiusOfCytoplasmInVoxels);
    // [THE PROTEIN IS BORN HERE 2026-12] NEW: brings ONE particle into being at a chosen place, for a reaction which creates rather than finds
    UniqueIdUInt64Type AddNewSingleParticleOfChosenKindAtChosenCenter(UniqueIdUInt32Type ParticleKindIdOfNewParticle, const vector3_Real32& CenterOfNewParticle);
    // [TRANSMEMBRANE 2026-12] NEW: the complexes which CROSS the bilayer, laid along the radius of the cell so they have an inside end and
    // an outside end. See CellEngineComplexesLocationsOfGenomeLoader.h for why the reactions file cannot say which ones these are.
    void GenerateComplexesCrossingMembrane();
    bool GenerateOneComplexCrossingMembrane(UniqueIdUInt32Type ParticleKindIdOfComplex, double DirectionX, double DirectionY, double DirectionZ, UnsignedInt RadiusOfStartOfBilayer, UnsignedInt RadiusOfEndOfPeripheralLayer);
    [[nodiscard]] static double GetRadiusOfEndOfParticle(const Particle& ParticleObject, bool OuterEnd);
    [[nodiscard]] static double GetUniformRandomRealValueForPlacingComplexes();
    [[nodiscard]] static UnsignedInt GetExpectedNumberOfParticlesOfMembraneBilayer(UnsignedInt SizeOfSimulationSpaceInEachDimension);
    // [PHASES 2026-12] NEW: removes every particle but the nucleotides of the chromosome, so the particles can be generated again around a
    // chromosome which is already there instead of the chromosome being destroyed
    void ClearAllParticlesExceptNucleicAcids();
    [[nodiscard]] UnsignedInt GetNumberOfAllParticlesInSpace() const;
    // [PER TYPE 2026-12] NEW: how many particles of one type stand in the space now, for the per-type report of each phase of generation
    [[nodiscard]] UnsignedInt GetNumberOfParticlesInSpaceOfParticleType(ParticlesTypes ParticlesTypesObject) const;
    // [V33 2027-01] NEW: counts every particle of every type in ONE pass over the particles, instead of sweeping the whole space once for every
    // kind and once for every type. At 1024 voxels divided into 32 sectors in each direction the old way came to more than a thousand million
    // sweeps of a sector for a single part of the generation, which is why the first part looked as though the program had stopped.
    [[nodiscard]] std::vector<UnsignedInt> GetNumbersOfParticlesInSpacePerTypeInOnePass(UnsignedInt& NumberOfAllParticlesInSpace) const;
    static void GetRadiiOfShellsOfMembraneInVoxels(UnsignedInt& RadiusOfStartOfBilayer, UnsignedInt& RadiusOfEndOfBilayer, UnsignedInt& RadiusOfEndOfPeripheralLayer);
protected:
    [[nodiscard]] static UniqueIdUInt32Type GetParticleKindIdOfLipid();
    bool AddOneLipidParticleOfMembrane(UniqueIdUInt32Type ParticleKindIdOfLipid, UnsignedInt PosX, UnsignedInt PosY, UnsignedInt PosZ);
        UnsignedInt GenerateLipidParticlesBetweenRadii(UniqueIdUInt32Type ParticleKindIdOfLipid, UnsignedInt RadiusOfStart, UnsignedInt RadiusOfEnd);
public:
    bool TryToGenerateRandomParticlesForType(const std::pair<const UniqueIdUInt32Type, ParticleKind>& ParticleKindObject, UniqueIdUInt32Type ParticleKindId, UnsignedInt Radius, UnsignedInt RadiusSize, UnsignedInt& NumberOfErrors, GeneIdUInt64Type GeneNumId, const std::string& GeneSequence, UnsignedInt GeneSequenceLength);
public:
    void RemoveParticlesWithChosenParticleKindId(UniqueIdUInt32Type ParticleKindId, UnsignedInt NumberOfParticlesToBeRemoved);
    void RemoveAllParticlesWithChosenParticleKindId(UniqueIdUInt32Type ParticleKindId);
    void RemoveParticlesWithChosenParticleType(ParticlesTypes ParticleTypeParam, UnsignedInt NumberOfParticlesToBeRemoved);
    void RemoveAllParticlesWithChosenParticleType(ParticlesTypes ParticleTypeParam);
public:
    void RemoveAllRNAParticles();
    void RemoveAllmRNAParticles();
    void RemoveAlltRNAParticles();
    void RemoveAllrRNAParticles();
public:
    void PrintNumberOfParticlesForAllMainTypesOfParticles();
    static void PrintInformationAboutRibosomesProteins();
protected:
    explicit CellEngineRealRandomParticlesInVoxelSpaceGenerator(ParticlesContainer<Particle>& ParticlesParam) : CellEngineParticlesVoxelsShapesGenerator(ParticlesParam), CellEngineBasicParticlesOperations(ParticlesParam)
    {
    }
};

#endif
