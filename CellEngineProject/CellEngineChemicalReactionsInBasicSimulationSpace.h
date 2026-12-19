
#ifndef CELL_ENGINE_CHEMICAL_REACTIONS_IN_BASIC_SIMULATION_SPACE_H
#define CELL_ENGINE_CHEMICAL_REACTIONS_IN_BASIC_SIMULATION_SPACE_H

#include "CellEngineBasicParticlesOperations.h"

struct ThreadLocalParticlesInProximity
{
public:
    MainMapType<UniqueIdUInt32Type, UnsignedInt> ParticlesKindsFoundInProximity;
    std::vector<UniqueIdUInt64Type> ParticlesSortedByCapacityFoundInProximity;
public:
    std::vector<UniqueIdUInt64Type> NucleotidesWithFreeNextEndingsFoundInProximity;
    std::vector<UniqueIdUInt64Type> NucleotidesWithFreePrevEndingsFoundInProximity;
    std::vector<UniqueIdUInt64Type> DNANucleotidesWithFreeNextEndingsFoundInProximity;
    std::vector<UniqueIdUInt64Type> DNANucleotidesWithFreePrevEndingsFoundInProximity;
public:
    std::vector<UniqueIdUInt64Type> NucleotidesFreeFoundInProximity;
    std::vector<UniqueIdUInt64Type> RNANucleotidesFreeFoundInProximity;
    std::vector<UniqueIdUInt64Type> RNANucleotidesFoundInProximity;
public:
    std::vector<UniqueIdUInt64Type> DNANucleotidesFullFreeFoundInProximity;
    std::vector<UniqueIdUInt64Type> RNANucleotidesFullFreeFoundInProximity;
    std::vector<UniqueIdUInt64Type> tRNAChargedFoundInProximity;
    std::vector<UniqueIdUInt64Type> tRNAUnchargedFoundInProximity;
};

// [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5 - cancelled reaction restored reactants with old links): all links of one particle as they were before the reaction
// changed them - saved for every erased reactant which has links and for its partners, before RemoveParticle cuts the links on both sides.
// CancelChemicalReaction puts the reactants back at NEW addresses, so the saved pointers are translated: address before the reaction -> address now.
struct LinksOfParticleBeforeReaction
{
    UniqueIdUInt64Type ParticleUniqueId = 0;
    Particle* AddressBeforeReaction = nullptr;
    bool ErasedInReaction = false;
    Particle* Prev = nullptr;
    Particle* Next = nullptr;
    Particle* PairedNucleotidePtr = nullptr;
    std::vector<Particle*> LinkedParticlesPointersList;
};

class CellEngineChemicalReactionsInBasicSimulationSpace : virtual public CellEngineBasicParticlesOperations
{
protected:
    ThreadLocalParticlesInProximity LocalThreadParticlesInProximityObject;
protected:
    static bool CompareFitnessOfParticle(const ParticleKindForChemicalReaction& ParticleKindForReactionObject, Particle& ParticleObjectForReaction);
    void EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction(UnsignedInt ParticleUniqueIdChosenForReaction, ListOfCentersType &Centers, std::vector<Particle>& ParticlesBackup);
protected:
    // [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5): links of particles changed by erasing reactants of the current reaction (first state of every particle),
    // cleared when the first reactant of the next reaction is erased (its ParticlesBackup is empty then) and after a cancelled reaction
    std::vector<LinksOfParticleBeforeReaction> LinksOfParticlesBeforeReaction;
    void SaveLinksOfParticleErasedInReactionAndOfItsPartners(Particle& ParticleObjectToBeErased);
    void SaveLinksOfParticleBeforeReaction(Particle& ParticleObject);
    void RestoreLinksOfParticlesAfterCancelledReaction(const std::vector<Particle>& ParticlesBackup);
    [[nodiscard]] std::vector<std::pair<Particle*, Particle*>> GetAddressesNowOfParticlesErasedInCancelledReaction(const std::vector<Particle>& ParticlesBackup);
    [[nodiscard]] static Particle* GetAddressNowOfParticleOfCancelledReaction(const std::vector<std::pair<Particle*, Particle*>>& AddressesNowOfErasedParticles, Particle* AddressBeforeReaction);
    static void SetLinksOfParticleAsBeforeCancelledReaction(Particle& ParticleObject, const LinksOfParticleBeforeReaction& Links, const std::vector<std::pair<Particle*, Particle*>>& AddressesNowOfErasedParticles);
protected:
    explicit CellEngineChemicalReactionsInBasicSimulationSpace(ParticlesContainer<Particle>& ParticlesParam) : CellEngineBasicParticlesOperations(ParticlesParam)
    {
        #ifdef CONTAINERS_FOR_SPEED
        LocalThreadParticlesInProximityObject.ParticlesKindsFoundInProximity.reserve(1024);
        #endif
        LocalThreadParticlesInProximityObject.ParticlesSortedByCapacityFoundInProximity.reserve(10240);

        LocalThreadParticlesInProximityObject.NucleotidesWithFreeNextEndingsFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.NucleotidesWithFreePrevEndingsFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.DNANucleotidesWithFreeNextEndingsFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.DNANucleotidesWithFreePrevEndingsFoundInProximity.reserve(1024);

        LocalThreadParticlesInProximityObject.NucleotidesFreeFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.RNANucleotidesFreeFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.reserve(1024);

        LocalThreadParticlesInProximityObject.DNANucleotidesFullFreeFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.tRNAUnchargedFoundInProximity.reserve(1024);
    }
    ~CellEngineChemicalReactionsInBasicSimulationSpace() override = default;
};

#endif
