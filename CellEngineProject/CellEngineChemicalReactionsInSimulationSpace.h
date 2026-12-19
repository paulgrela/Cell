
#ifndef CELL_ENGINE_CHEMICAL_REACTIONS_IN_SIMULATION_SPACE_H
#define CELL_ENGINE_CHEMICAL_REACTIONS_IN_SIMULATION_SPACE_H

#include "CellEngineNucleicAcidsChemicalReactionsInSimulationSpace.h"

class CellEngineChemicalReactionsInSimulationSpace : public CellEngineNucleicAcidsChemicalReactionsInSimulationSpace
{
protected:
    UnsignedInt GenerateCombinationsStateNumber{};
protected:
    virtual void ClearSpaceForParticle(Particle& ParticleObject, bool ClearVoxels) = 0;
    // [VOXEL THREADS 2026-12] NEW: puts the voxels of a particle back into the space - called by CancelChemicalReaction for every reactant put back into the container
    // (its voxels were cleared when it was erased). Empty here (full atom space has no voxels), implemented in CellEngineChemicalReactionsInVoxelSimulationSpace.
    virtual void RestoreSpaceForParticle(const Particle& ParticleObject)
    {
    }
public:
    void RemoveParticle(UniqueIdUInt64Type ParticleUniqueId, bool ClearVoxels, bool CountAllParticlesBool, bool PrintLogs) override;
protected:
    void MakingZeroSizeForContainersForFoundParticlesInProximity();
    // [VOXEL THREADS 2026-12] NEW (refactoring): parts of UpdateFoundNucleotidesForFoundParticlesInProximity
    void SaveFoundNucleotidesWithFreeEndingsInProximity(UnsignedInt ParticleUniqueId, const Particle& ParticleObject);              // free next or previous ending
    void SaveFoundFreeNucleotidesAndRNANucleotidesInProximity(UnsignedInt ParticleUniqueId, const Particle& ParticleObject);        // free nucleotides and RNA
    void SaveFoundTransferRNAInProximity(UnsignedInt ParticleUniqueId, const Particle& ParticleObject);                             // charged and uncharged tRNA
    void UpdateFoundNucleotidesForFoundParticlesInProximity(UnsignedInt ParticleUniqueId);
    void PrintInformationAboutFoundParticlesInProximity(const ParallelTaskPosType& CurrentThreadPos);
protected:
    bool FindParticlesInProximityOfSimulationSpaceForSelectedSpace(bool UpdateNucleotides, UnsignedInt StartXPosParam, UnsignedInt StartYPosParam, UnsignedInt StartZPosParam, UnsignedInt SizeXParam, UnsignedInt SizeYParam, UnsignedInt SizeZParam);

    virtual void FindParticlesInProximityInSimulationSpaceForSelectedLocalSpace(MainSetType<UnsignedInt>& FoundParticleUniqueIdes, bool UpdateNucleotides, UnsignedInt StartXPosParam, UnsignedInt StartYPosParam, UnsignedInt StartZPosParam, UnsignedInt SizeXParam, UnsignedInt SizeYParam, UnsignedInt SizeZParam) = 0;

    void SaveParticleFoundInProximity(UniqueIdUInt64Type ParticleUniqueId, MainSetType<UnsignedInt>& FoundParticleUniqueIdes, bool UpdateNucleotides);
protected:
    explicit CellEngineChemicalReactionsInSimulationSpace(ParticlesContainer<Particle>& ParticlesParam) : CellEngineNucleicAcidsChemicalReactionsInSimulationSpace(ParticlesParam)
    {
    }
};

#endif
