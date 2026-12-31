
#ifndef CELL_ENGINE_NUCLEIC_ACIDS_COMPLEX_OPERATIONS_H
#define CELL_ENGINE_NUCLEIC_ACIDS_COMPLEX_OPERATIONS_H

#include <atomic>

#include <set>

#include "CellEngineChemicalReaction.h"
#include "CellEngineNucleicAcidsBasicOperations.h"
#include "CellEngineChemicalReactionsInBasicSimulationSpace.h"

bool CheckIfThisIsPromoter(UnsignedInt Box10Position);

class CellEngineNucleicAcidsComplexOperations : public CellEngineChemicalReactionsInBasicSimulationSpace, public CellEngineNucleicAcidsBasicOperations
{
private:
    void Move2ParticlesNearOtherParticleIfSpaceIsEmptyOrNearSpace(std::vector<ParticleToBeMovedFromOneSectorToAnotherSector>& ListOfParticlesToChangeSectors, Particle &ParticleObject1, const Particle &NewPositionParticleObject1, RealType AddX1, RealType AddY1, RealType AddZ1, Particle &ParticleObject2, const Particle &NewPositionParticleObject2, RealType AddX2, RealType AddY2, RealType AddZ2);
    void SelectMPIorThreadsForMoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(Particle &ParticleObject1, const Particle &NewPositionParticleObject1, RealType AddX1, RealType AddY1, RealType AddZ1, Particle &ParticleObject2, const Particle &NewPositionParticleObject2, RealType AddX2, RealType AddY2, RealType AddZ2);
protected:
    virtual void MoveParticleNearOtherParticleIfSpaceIsEmptyOrNearSpace(vector<ParticleToBeMovedFromOneSectorToAnotherSector>& ListOfParticlesToChangeSectors, Particle &ParticleObject, const Particle &NewPositionParticleObject, float AddX, float AddY, float AddZ) = 0;
public:
    bool CutDNAInChosenPlace(bool BothStrandsBool, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool CutDNASingleStrandInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool CutDNABothStrandsInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
public:
    bool LinkDNAInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
public:
    bool LinkDNAInAnyPlace(bool BothStrandsBool, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool LinkDNASingleStrandInAnyPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool LinkDNABothStrandsInAnyPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
public:
    bool CutDNACrisperInChosenPlace(bool BothStrandsBool, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool CutDNASingleStrandCrisperInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool CutDNABothStrandsCrisperInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
public:
    bool LinkDNALigaseInChosenPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool LinkDNALigaseInAnyPlaceSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
public:
    bool PolymeraseRNATranscriptionStart(bool FullPromoter, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool PolymeraseRNATranscriptionStartSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool PolymeraseRNATranscriptionFullStartSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
public:
    static void CheckEndingByHairpin(Particle& ParticleObject, Particle* NucleotideOfDNABeingRead);
    static void CheckEndingByCodonStop(Particle& ParticleObject, const string& SequenceOfLettersToCheckFinishSequence);
public:
    // [THE ENDING OF TRANSLATION AS IN THIS ORGANISM 2026-12] how many translations really reached their stop codon and let their protein go
    inline static std::atomic<UnsignedInt> NumberOfTranslationsWhichReachedTheirStopCodon{};

    // [WHY A TRANSLATION DOES NOT BEGIN 2026-12] counters which say, for every single try of the start of a translation, WHICH condition was the
    // one which refused it. They are raised only inside the function which starts a translation, which is tried rarely, so they cost nothing.
    inline static std::atomic<UnsignedInt> NumberOfTriesOfTheStartOfTranslation{};
    inline static std::atomic<UnsignedInt> NumberOfStartsRefusedBecauseTheRibosomeAlreadyHasLinks{};
    inline static std::atomic<UnsignedInt> NumberOfStartsRefusedBecauseNoReadableRNAWasInProximity{};
    inline static std::atomic<UnsignedInt> NumberOfStartsRefusedBecauseNoChargedTransferRNAWasInProximity{};
    inline static std::atomic<UnsignedInt> NumberOfStartsRefusedBecauseTheProteinCouldNotBeCreated{};
    inline static std::atomic<UnsignedInt> NumberOfStartsOfTranslationWhichSucceeded{};
protected:
    // [LINKS BY UNIQUE NUMBER 2026-12] NEW: the particle linked at this place, found by the UNIQUE NUMBER written down in the link and not by
    // the address kept beside it. Gives nullptr when there is no link at that place or when the particle of that number is no longer in the
    // space, and so can never read through an address which has stopped being true.
    Particle* GetParticleLinkedToParticleByUniqueIdOfLink(const Particle& ParticleObject, UnsignedInt PositionOfLink);
public:
    // [WHERE A TRANSCRIPTION STOPS 2026-12] NEW: counters which say how far the reaction that continues a transcription got each time it was
    // called, so that the place where it gives up can be seen instead of guessed. Shared by every worker thread.
    static inline std::atomic<UnsignedInt> NumberOfTimesTranscriptionContinueWasEntered{};
    static inline std::atomic<UnsignedInt> NumberOfTimesTranscriptionContinueFoundNoLinks{};
    static inline std::atomic<UnsignedInt> NumberOfTimesTranscriptionContinueCouldNotFindLinkedParticles{};
    static inline std::atomic<UnsignedInt> NumberOfTimesTranscriptionContinueFoundNoFittingNucleotide{};
    static inline std::atomic<UnsignedInt> NumberOfTimesTranscriptionContinueAddedALetter{};
    // how many particles the container of the working thread held, and how many the main container held, at the moment a link could not be found
    static inline std::atomic<UnsignedInt> NumberOfParticlesInTheContainerOfTheThreadWhenALinkWasLost{};
    static inline std::atomic<UnsignedInt> NumberOfParticlesInTheMainContainerWhenALinkWasLost{};
    static inline std::atomic<UnsignedInt> NumberOfTimesTranscriptionContinueRanInTheSerialPhase{};
    static inline std::atomic<UnsignedInt> NumberOfTimesTranscriptionContinueRanOutsideTheSerialPhase{};
    static inline std::atomic<UnsignedInt> NumberOfFreeBuildingBlocksInProximityWhenNoneFitted{};
    static inline std::atomic<UnsignedInt> LetterOfDNAWhichWasBeingLookedFor{};
    // [PROTEIN CREATED AT START OF TRANSLATION 2026-12] NEW: creates the particle of the protein which is being built in a free place next to
    // the ribosome and gives back its unique number, or zero when no free place was found.
    UniqueIdUInt64Type CreateParticleOfProteinBeingBuiltNearParticleOfRibosome(const Particle& ParticleOfRibosome);
    UniqueIdUInt64Type TryToCreateParticleOfProteinBeingBuiltAtChosenDistanceFromRibosome(const Particle& ParticleOfRibosome, SignedInt DistanceFromCenterOfRibosome);
public:
    bool PolymeraseRNATranscriptionContinue(bool EndingByHairpin, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool PolymeraseRNATranscriptionContinueEndedByHairpinSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool PolymeraseRNATranscriptionContinueEndedByCodonStopSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
public:
    bool RibosomeTranslationStartSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool RibosomeTranslationContinueSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    // [PROTEASE 2026-12] NEW: a protease takes hold of a protein, and then eats it one amino acid at a time until nothing is left of it
    bool ProteaseDigestionStartSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    bool ProteaseDigestionContinueSpecialReactionFunction(const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>& ParticlesIndexesChosenForReaction, const vector<pair<UniqueIdUInt64Type, UnsignedInt>> &NucleotidesIndexesChosenForReaction, const ChemicalReaction& ReactionObject);
    // [PROTEASE 2026-12] NEW: creates one free particle of the amino acid which these three letters stand for, beside the protease
    UniqueIdUInt64Type CreateParticleOfAminoAcidForCodonNearParticle(const std::string& CodonOfAminoAcid, const Particle& ParticleToPutItBeside);
protected:
    explicit CellEngineNucleicAcidsComplexOperations(ParticlesContainer<Particle>& ParticlesParam) : CellEngineChemicalReactionsInBasicSimulationSpace(ParticlesParam), CellEngineBasicParticlesOperations(ParticlesParam)
    {
    }
    ~CellEngineNucleicAcidsComplexOperations() override = default;
};


#endif
