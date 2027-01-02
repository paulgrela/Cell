
#ifndef CELL_ENGINE_WHOLE_CELL_GENERATION_PHASES_MANAGER_H
#define CELL_ENGINE_WHOLE_CELL_GENERATION_PHASES_MANAGER_H

#include <string>
#include <vector>

#include <utility>

#include "CellEngineTypes.h"
#include "CellEngineParticleKind.h"

// [PHASES 2026-12] NEW FILE
//
// WHY THE GENERATION IS SPLIT INTO PHASES
//
// Generating the whole cell at 1024^3 places about two and a half million particles and takes minutes. Done inside one call the window
// stops redrawing and nothing says how far the work has got. This manager does one phase per call, so the menu can advance one phase per
// frame, keep drawing, and show which phase is running. Every phase writes its name, how many particles it added and how long it took to
// the log AND to a line of text which the menu displays.
//
// THE ORDER OF THE PHASES, AND WHY IT IS THIS ORDER
//
// The chromosome is the only thing in the cell which can not be put somewhere else. A protein which does not fit is simply tried again at
// another random position; the chromosome is one connected chain, so where a ribosome already stands the chain has to route around it -
// which it can only do if the ribosomes are already there. That is why the large bodies come first and the chromosome third, and it is the
// same order the reference model uses, where ribosome positions from cryo-electron tomography are placed first and the chromosome is grown
// around them. It is NOT about space: the chromosome takes 0.41% of the voxels of the cell even as 1,086,758 nucleotides.
//
//   1  ribosomes                       500, radius 10 nm - the obstacles the chromosome must respect
//   2  RNA and DNA polymerases         next largest, also effectively rigid
//   3  chromosome                      nucleotides at 1024^3 and above, beads of 10 bp below, phases 1 and 2 as obstacles
//   4  proteins and their complexes    retryable, so they fill around what already stands
//   5  membrane bilayer                a shell of its own, it does not compete with the cytoplasm
//   6  membrane proteins               docked into the peripheral layer outside the bilayer
//   7  transfer, messenger and ribosomal RNA
//   8  metabolites                     radius of one voxel, they fit anywhere, so they go last
//   9  extracellular species           the 86 species of the compartment e, outside the membrane

class CellEngineWholeCellGenerationPhasesManager
{
public:
    enum class PhasesOfGenerationOfWholeCell : UnsignedInt
    {
        ClearingOfSpace = 0,
        Ribosomes = 1,
        Polymerases = 2,
        Chromosome = 3,
        ProteinsAndComplexes = 4,
        MembraneBilayer = 5,
        MembraneProteins = 6,
        NucleicAcidsOfRNA = 7,
        Metabolites = 8,
        ExtracellularSpecies = 9,
        NumberOfPhases = 10
    };
public:
    class ResultOfOnePhaseOfGeneration
    {
    public:
        std::string NameOfPhase;
        UnsignedInt NumberOfParticlesAddedInPhase{};
        // [PER TYPE 2026-12] NEW: what the phase added, broken down by the kind of particle, for the log and for the menu. Only the types
        // which the phase actually touched are kept, so a phase which places nothing shows nothing instead of twenty zeroes.
        std::vector<std::pair<std::string, UnsignedInt>> NumbersOfParticlesAddedPerType;
        UnsignedInt NumberOfParticlesInSpaceAfterPhase{};
        double TimeOfPhaseInSeconds{};
        bool PhaseWasExecutedWithoutErrors{ true };
    };
private:
    std::vector<ResultOfOnePhaseOfGeneration> ResultsOfPhases;
    UnsignedInt IndexOfNextPhaseToExecute{};
    std::string TextOfProgressOfGeneration;
private:
    // [WIRING 2026-12] NEW: reads the tables of the genome which the generation needs, once, before the first particle is generated
    static void ReadTablesOfGenomeUsedByGenerationOfWholeCell();
    // [ASSOCIATION 2026-12] NEW: builds ParticleKind::AssociatedChemicalReactions, without which no reaction can ever be found
    static void LinkParticlesKindsWithChemicalReactionsBeforeGenerationOfWholeCell();
    // [TRANSCRIPTION AND TRANSLATION 2026-12] NEW: the single free particles without which neither transcription nor translation can begin
    static void GenerateFreeNucleotidesAndProteinsInBuildingProcess();

    void ExecutePhaseOfClearingOfSpace() const;
    void ExecutePhaseOfRibosomes() const;
    void ExecutePhaseOfPolymerases() const;
    void ExecutePhaseOfChromosome() const;
    void ExecutePhaseOfProteinsAndComplexes() const;
    void ExecutePhaseOfMembraneBilayer() const;
    void ExecutePhaseOfMembraneProteins() const;
    void ExecutePhaseOfNucleicAcidsOfRNA() const;
    void ExecutePhaseOfMetabolites() const;
    void ExecutePhaseOfExtracellularSpecies() const;
private:
    [[nodiscard]] static UnsignedInt GetNumberOfParticlesInSpace();
    // [PER TYPE 2026-12] NEW: one count per type of particle, indexed by the type itself
    [[nodiscard]] static std::vector<UnsignedInt> GetNumbersOfParticlesInSpacePerType();
    // [V33 2027-01] NEW: the total and the count of every type, from ONE pass over the particles
    [[nodiscard]] static std::vector<UnsignedInt> GetNumbersOfParticlesInSpacePerTypeAndTheirTotal(UnsignedInt& NumberOfAllParticlesInSpace);
    [[nodiscard]] static std::vector<std::pair<std::string, UnsignedInt>> GetDifferenceOfNumbersOfParticlesPerType(const std::vector<UnsignedInt>& NumbersBeforePhase, const std::vector<UnsignedInt>& NumbersAfterPhase);
    [[nodiscard]] static std::string GetNameOfParticleType(ParticlesTypes ParticlesTypesObject);
    // [V30 2027-01] NEW: the choice of which phase is meant, and the running of one phase with the measuring of what it did
    void ExecuteBodyOfChosenPhase(UnsignedInt IndexOfPhase) const;
    void ExecuteOnePhaseAndMeasureWhatItDid(UnsignedInt IndexOfPhase, const std::string& NameOfPhase);
    void SaveResultOfPhaseAndWriteItToLog(const std::string& NameOfPhase, UnsignedInt NumberOfParticlesBeforePhase, const std::vector<UnsignedInt>& NumbersOfParticlesPerTypeBeforePhase, double TimeOfPhaseInSeconds);
public:
    [[nodiscard]] static UnsignedInt GetNumberOfPhases() { return static_cast<UnsignedInt>(PhasesOfGenerationOfWholeCell::NumberOfPhases); }
    [[nodiscard]] static std::string GetNameOfPhase(UnsignedInt IndexOfPhase);
    // how many particles the phase is going to place, so the cost is known BEFORE the phase runs - the membrane can be very expensive
    [[nodiscard]] static UnsignedInt GetExpectedNumberOfParticlesOfPhase(UnsignedInt IndexOfPhase);
public:
    void StartGenerationOfWholeCellFromFirstPhase();
    // executes one phase and moves to the next one; returns false when all the phases are done
    bool ExecuteNextPhaseOfGenerationOfWholeCell();
    // [PART OF A BIGGER BOX 2026-12] NEW: advances past the next phase WITHOUT executing it, so a test which models a part of a cell can
    // leave out the membrane, which has no meaning inside a part, and can generate the chromosome itself with a part of the genome
    bool SkipNextPhaseOfGenerationOfWholeCell();
    void ExecuteAllPhasesOfGenerationOfWholeCell();
    // [V30 2027-01] NEW: runs ONE chosen part of the generation, for the buttons which do the ten parts one at a time. It goes through the same
    // code as the ordinary run and writes down the same figures, and it leaves the place of the phase by phase run untouched.
    void ExecuteChosenPhaseOfGenerationOfWholeCell(UnsignedInt IndexOfPhase);
public:
    [[nodiscard]] bool AreAllPhasesExecuted() const { return IndexOfNextPhaseToExecute >= GetNumberOfPhases(); }
    [[nodiscard]] UnsignedInt GetIndexOfNextPhaseToExecute() const { return IndexOfNextPhaseToExecute; }
    [[nodiscard]] const std::string& GetTextOfProgressOfGeneration() const { return TextOfProgressOfGeneration; }
    [[nodiscard]] const std::vector<ResultOfOnePhaseOfGeneration>& GetResultsOfPhases() const { return ResultsOfPhases; }
    [[nodiscard]] UnsignedInt GetNumberOfParticlesAddedInAllPhases() const;
    [[nodiscard]] double GetTimeOfAllPhasesInSeconds() const;
};

inline CellEngineWholeCellGenerationPhasesManager WholeCellGenerationPhasesManagerObject;

#endif
