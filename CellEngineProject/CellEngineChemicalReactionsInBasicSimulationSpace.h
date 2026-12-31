
#ifndef CELL_ENGINE_CHEMICAL_REACTIONS_IN_BASIC_SIMULATION_SPACE_H
#define CELL_ENGINE_CHEMICAL_REACTIONS_IN_BASIC_SIMULATION_SPACE_H

#include <atomic>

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
    // [AN EMPTY RNA TO BEGIN A TRANSCRIPTION WITH 2026-12] NEW: particles of RNA which are EMPTY and FREE - no letters written in them and
    // nothing linked to them. These are the particles a polymerase takes as the beginning of a new RNA.
    //
    // WHY A LIST OF ITS OWN IS NEEDED. The list above means two different things in the two ways of keeping an RNA. When an RNA is a chain of
    // separate nucleotides it holds free nucleotides, which is what a polymerase needs. When a whole RNA is held in ONE particle, which is how
    // the simulation runs, it holds instead the RNAs whose letters BEGIN with the sequence of the start of translation - that is, finished
    // messenger RNAs ready to be read by a ribosome. A polymerase looking there for something to begin a new RNA with therefore found only
    // finished messages, or nothing at all, and a transcription could never begin.
    std::vector<UniqueIdUInt64Type> RNANucleotidesEmptyAndFreeFoundInProximity;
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
public:
    // [PROTEIN CREATED AT START OF TRANSLATION 2026-12] NEW: creates ONE new particle of the chosen kind at the chosen place and gives back its
    // unique number, or zero when it could not be created.
    //
    // Why this is a virtual method. The reactions of transcription and of translation are written in CellEngineNucleicAcidsComplexOperations,
    // which descends from this class. Putting a particle into the space is a different thing in the voxel space, where voxels have to be
    // written, than in the space of full atoms, where atoms have to be placed, and the code which does either of those lives in the spaces
    // themselves - that is, in classes which descend from this one. A class can call the methods of its parents but never the methods of its
    // children, which is why the reaction could not create a particle at all before this method existed.
    //
    // The body here does NOTHING and gives back zero. Only the voxel space answers it with real work. The space of full atoms does not answer
    // it, so it keeps this empty body and behaves exactly as it behaved before, without one instruction of difference. The cost is one
    // indirect call at the start of a translation, which happens once for each protein and not in the loop of diffusion.
    virtual UniqueIdUInt64Type AddNewSingleParticleOfChosenKindAtChosenCenterInSimulationSpace(UniqueIdUInt32Type ParticleKindIdOfNewParticle, const vector3_Real32& CenterOfNewParticle);
protected:
    // [LINKS BY UNIQUE NUMBER 2026-12] CHANGED: no longer static, because it now looks the linked particles up by their unique numbers, which
    // only an object of the space can do.
    bool CompareFitnessOfParticle(const ParticleKindForChemicalReaction& ParticleKindForReactionObject, Particle& ParticleObjectForReaction);
public:
    // [WHY AN INGREDIENT WITH LINKS IS REFUSED 2026-12] NEW: counters which say why the test of an ingredient that asks for links said no.
    static inline std::atomic<UnsignedInt> NumberOfTimesFitnessWithLinksWasTested{};
    static inline std::atomic<UnsignedInt> NumberOfTimesFitnessRefusedBecauseOfTheNumberOfLinks{};
    static inline std::atomic<UnsignedInt> NumberOfTimesFitnessRefusedBecauseALinkedParticleWasNotFound{};
    static inline std::atomic<UnsignedInt> NumberOfTimesFitnessRefusedBecauseOfTheKindOfALinkedParticle{};
    static inline std::atomic<UnsignedInt> NumberOfTimesFitnessWithLinksSaidYes{};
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
        LocalThreadParticlesInProximityObject.RNANucleotidesEmptyAndFreeFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.RNANucleotidesFoundInProximity.reserve(1024);

        LocalThreadParticlesInProximityObject.DNANucleotidesFullFreeFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.RNANucleotidesFullFreeFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.tRNAChargedFoundInProximity.reserve(1024);
        LocalThreadParticlesInProximityObject.tRNAUnchargedFoundInProximity.reserve(1024);
    }
    ~CellEngineChemicalReactionsInBasicSimulationSpace() override = default;
};

#endif
