
#include <chrono>
#include <sstream>
#include <numeric>

#include "CellEngineDataFile.h"
#include "CellEngineConfigData.h"
#include "CellEngineParticlesKindsManager.h"
#include "CellEngineVoxelSimulationSpace.h"
#include "CellEngineParticlesPhysicalSizesInVoxelSpace.h"
#include "CellEngineAminoAcids.h"
#include "CellEngineWholeCellGenerationPhasesManager.h"
#include "CellEngineOperonsTableOfGenomeLoader.h"
#include "CellEngineComplexesLocationsOfGenomeLoader.h"
#include "CellEngineParticlesBinaryDataFileReaderWriter.h"
#include "CellEngineChemicalReactionsManager.h"
#include "CellEngineIllinoisDataCreator.h"

using namespace std;

// [PHASES 2026-12] NEW FILE - see the header for the order of the phases and for why it is this order.

namespace
{
    inline CellEngineVoxelSimulationSpace& GetVoxelSimulationSpace()
    {
        return *CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer;
    }

    inline UnsignedInt GetRadiusOfCytoplasm() { return CellEngineConfigDataObject.Radius1ForGenerationOfParticles; }
    inline UnsignedInt GetSizeOfCytoplasm() { return CellEngineConfigDataObject.Radius1SizeForGenerationOfParticles; }
}

string CellEngineWholeCellGenerationPhasesManager::GetNameOfPhase(const UnsignedInt IndexOfPhase)
{
    switch (static_cast<PhasesOfGenerationOfWholeCell>(IndexOfPhase))
    {
        case PhasesOfGenerationOfWholeCell::ClearingOfSpace : return "CLEARING OF THE VOXEL SPACE AND OF ALL PARTICLES";
        case PhasesOfGenerationOfWholeCell::Ribosomes : return "RIBOSOMES - the obstacles the chromosome must go around";
        case PhasesOfGenerationOfWholeCell::Polymerases : return "RNA AND DNA POLYMERASES";
        case PhasesOfGenerationOfWholeCell::Chromosome : return "CHROMOSOME - nucleotides or beads of ten base pairs";
        case PhasesOfGenerationOfWholeCell::ProteinsAndComplexes : return "PROTEINS AND PROTEIN COMPLEXES";
        case PhasesOfGenerationOfWholeCell::MembraneBilayer : return "MEMBRANE - the channels that cross it, then the lipid bilayer";
        case PhasesOfGenerationOfWholeCell::MembraneProteins : return "MEMBRANE PROTEINS in the peripheral layer";
        case PhasesOfGenerationOfWholeCell::NucleicAcidsOfRNA : return "TRANSFER, MESSENGER AND RIBOSOMAL RNA";
        case PhasesOfGenerationOfWholeCell::Metabolites : return "METABOLITES AND SMALL PARTICLES";
        case PhasesOfGenerationOfWholeCell::ExtracellularSpecies : return "EXTRACELLULAR SPECIES outside the membrane";

        default : return "UNKNOWN PHASE";
    }
}

// the number of particles which the phase is going to place, so the cost of the membrane is known before it is paid
UnsignedInt CellEngineWholeCellGenerationPhasesManager::GetExpectedNumberOfParticlesOfPhase(const UnsignedInt IndexOfPhase)
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;

    switch (static_cast<PhasesOfGenerationOfWholeCell>(IndexOfPhase))
    {
        case PhasesOfGenerationOfWholeCell::Ribosomes : return CellEngineConfigDataObject.NumberOfRibosomesToGenerate;
        case PhasesOfGenerationOfWholeCell::Chromosome : return CellEngineVoxelSimulationSpace::GetExpectedNumberOfParticlesOfChromosome(SizeOfSpace);
        case PhasesOfGenerationOfWholeCell::MembraneBilayer : return CellEngineVoxelSimulationSpace::GetExpectedNumberOfParticlesOfMembraneBilayer(SizeOfSpace);

        default : return 0;
    }
}

UnsignedInt CellEngineWholeCellGenerationPhasesManager::GetNumberOfParticlesInSpace()
{
    return GetVoxelSimulationSpace().GetNumberOfAllParticlesInSpace();
}

// [PER TYPE 2026-12] NEW
string CellEngineWholeCellGenerationPhasesManager::GetNameOfParticleType(const ParticlesTypes ParticlesTypesObject)
{
    switch (ParticlesTypesObject)
    {
        case ParticlesTypes::DNANucleotide : return "DNA nucleotides";
        case ParticlesTypes::Basic : return "metabolites";
        case ParticlesTypes::Lipid : return "lipids";
        case ParticlesTypes::mRNA : return "messenger RNA";
        case ParticlesTypes::rRNA : return "ribosomal RNA";
        case ParticlesTypes::tRNA_uncharged : return "transfer RNA uncharged";
        case ParticlesTypes::tRNA_charged : return "transfer RNA charged";
        case ParticlesTypes::RNAPolymeraseProtein : return "RNA polymerase subunits";
        case ParticlesTypes::PolymeraseProtein : return "polymerase subunits";
        case ParticlesTypes::RibosomeProtein : return "ribosomal proteins";
        case ParticlesTypes::MembraneProtein : return "membrane proteins";
        case ParticlesTypes::OtherProtein : return "other proteins";
        case ParticlesTypes::ProteinFrac : return "protein fractions";
        case ParticlesTypes::RNAPolymerase : return "RNA polymerases";
        case ParticlesTypes::DNAPolymerase : return "DNA polymerases";
        case ParticlesTypes::Ribosome : return "ribosomes";
        case ParticlesTypes::Other : return "other particles";
        case ParticlesTypes::ProteinInBuildingProcess : return "proteins being built";

        default : return "unknown";
    }
}

// [PER TYPE 2026-12] NEW: one pass over the kinds, so a phase pays for this twice and not once per particle
// [V33 2027-01] NEW - asks the space to count everything in ONE pass, and gives back both the total and the count of each type. See the long note
// beside GetNumbersOfParticlesInSpacePerTypeInOnePass for what this replaced and why it had to be replaced.
vector<UnsignedInt> CellEngineWholeCellGenerationPhasesManager::GetNumbersOfParticlesInSpacePerTypeAndTheirTotal(UnsignedInt& NumberOfAllParticlesInSpace)
{
    return GetVoxelSimulationSpace().GetNumbersOfParticlesInSpacePerTypeInOnePass(NumberOfAllParticlesInSpace);
}

vector<UnsignedInt> CellEngineWholeCellGenerationPhasesManager::GetNumbersOfParticlesInSpacePerType()
{
    vector<UnsignedInt> NumbersOfParticlesPerType(static_cast<UnsignedInt>(ParticlesTypes::UnknownParticleKind) + 1, 0);

    for (UnsignedInt IndexOfType = 0; IndexOfType < NumbersOfParticlesPerType.size(); IndexOfType++)
        NumbersOfParticlesPerType[IndexOfType] = GetVoxelSimulationSpace().GetNumberOfParticlesInSpaceOfParticleType(static_cast<ParticlesTypes>(IndexOfType));

    return NumbersOfParticlesPerType;
}

// [PER TYPE 2026-12] NEW
vector<pair<string, UnsignedInt>> CellEngineWholeCellGenerationPhasesManager::GetDifferenceOfNumbersOfParticlesPerType(const vector<UnsignedInt>& NumbersBeforePhase, const vector<UnsignedInt>& NumbersAfterPhase)
{
    vector<pair<string, UnsignedInt>> NumbersOfParticlesAddedPerType;

    for (UnsignedInt IndexOfType = 0; IndexOfType < NumbersAfterPhase.size() && IndexOfType < NumbersBeforePhase.size(); IndexOfType++)
        if (NumbersAfterPhase[IndexOfType] > NumbersBeforePhase[IndexOfType])
            NumbersOfParticlesAddedPerType.emplace_back(GetNameOfParticleType(static_cast<ParticlesTypes>(IndexOfType)), NumbersAfterPhase[IndexOfType] - NumbersBeforePhase[IndexOfType]);

    return NumbersOfParticlesAddedPerType;
}

void CellEngineWholeCellGenerationPhasesManager::SaveResultOfPhaseAndWriteItToLog(const string& NameOfPhase, const UnsignedInt NumberOfParticlesBeforePhase, const vector<UnsignedInt>& NumbersOfParticlesPerTypeBeforePhase, const double TimeOfPhaseInSeconds)
{
    ResultOfOnePhaseOfGeneration ResultOfPhase;

    UnsignedInt NumberOfParticlesInSpaceAfterPhase = 0;
    const vector<UnsignedInt> NumbersOfParticlesPerTypeAfterPhase = GetNumbersOfParticlesInSpacePerTypeAndTheirTotal(NumberOfParticlesInSpaceAfterPhase);

    ResultOfPhase.NumbersOfParticlesAddedPerType = GetDifferenceOfNumbersOfParticlesPerType(NumbersOfParticlesPerTypeBeforePhase, NumbersOfParticlesPerTypeAfterPhase);
    ResultOfPhase.NameOfPhase = NameOfPhase;
    ResultOfPhase.NumberOfParticlesInSpaceAfterPhase = NumberOfParticlesInSpaceAfterPhase;
    ResultOfPhase.NumberOfParticlesAddedInPhase = ResultOfPhase.NumberOfParticlesInSpaceAfterPhase > NumberOfParticlesBeforePhase ? ResultOfPhase.NumberOfParticlesInSpaceAfterPhase - NumberOfParticlesBeforePhase : 0;
    ResultOfPhase.TimeOfPhaseInSeconds = TimeOfPhaseInSeconds;

    ResultsOfPhases.emplace_back(ResultOfPhase);

    ostringstream StreamOfProgress;
    StreamOfProgress << "PHASE " << ResultsOfPhases.size() << " OF " << GetNumberOfPhases() << " DONE: " << NameOfPhase << " - added " << ResultOfPhase.NumberOfParticlesAddedInPhase << " particles, " << ResultOfPhase.NumberOfParticlesInSpaceAfterPhase << " in the space, " << TimeOfPhaseInSeconds << " s";

    TextOfProgressOfGeneration = StreamOfProgress.str();

    LoggersManagerObject.Log(STREAM(TextOfProgressOfGeneration));

    // [PER TYPE 2026-12] ADDED - which kinds of particle the phase actually placed, one line each, so the log says what was generated and
    // not only how much. The menu shows the same lines under the phase.
    for (const auto& [NameOfType, NumberOfParticlesOfType] : ResultOfPhase.NumbersOfParticlesAddedPerType)
        LoggersManagerObject.Log(STREAM("      " << NameOfType << " = " << NumberOfParticlesOfType));
}

// [WIRING 2026-12] NEW: the two tables of the genome were read by nothing, so the collections they fill stayed empty and the generation
// of the complexes which cross the membrane had no kind to place and the promoters and the terminators reached no particle kind. They are
// read here, at the first phase, which always executes before any particle is generated. Reading happens only once, because a collection
// which already holds its rows is left alone, so pressing the button of generation again costs nothing.
void CellEngineWholeCellGenerationPhasesManager::ReadTablesOfGenomeUsedByGenerationOfWholeCell()
{
    const std::string NameOfDirectoryOfData = std::string(".") + OS_DIR_SEP + std::string("data") + OS_DIR_SEP;

    if (ComplexesLocationsOfGenomeLoaderObject.GetComplexes().empty() == true)
    {
        if (ComplexesLocationsOfGenomeLoaderObject.ReadComplexesFromTableFile(NameOfDirectoryOfData + std::string("COMPLEXES_LOCATIONS_SYN3A.DAT")) == true)
            LoggersManagerObject.Log(STREAM("TABLE OF COMPLEXES OF PROTEINS READ: complexes = " << ComplexesLocationsOfGenomeLoaderObject.GetComplexes().size() << " of which crossing the membrane = " << ComplexesLocationsOfGenomeLoaderObject.GetParticlesKindsIdsOfComplexesCrossingMembrane().size()));
        else
            LoggersManagerObject.Log(STREAM("TABLE OF COMPLEXES OF PROTEINS NOT READ - no complex which crosses the membrane will be generated"));
    }

    // [SOURCE OF PROMOTERS 2026-12] the ComboBox decides. The finder of sequences of the project always runs, whatever is chosen here,
    // so basic recognition of a promoter and of a terminator never depends on the table at all.
    if (CellEngineConfigDataObject.TypeOfSourceOfPromotersAndTerminators == CellEngineConfigData::TypesOfSourceOfPromotersAndTerminators::OnlyFinderOfSequencesOfGenome)
    {
        LoggersManagerObject.Log(STREAM("TABLE OF OPERONS NOT USED - only the finder of sequences of the genome fills the promoters and the terminators"));

        return;
    }

    if (OperonsTableOfGenomeLoaderObject.GetOperons().empty() == true)
    {
        if (OperonsTableOfGenomeLoaderObject.ReadOperonsFromTableFile(NameOfDirectoryOfData + std::string("OPERONS_SYN3A.DAT")) == true)
        {
            LoggersManagerObject.Log(STREAM("TABLE OF OPERONS READ: operons = " << OperonsTableOfGenomeLoaderObject.GetOperons().size()));

            // the genome has to be there, because nothing of the table is inserted unless it is really found in the sequence
            OperonsTableOfGenomeLoaderObject.FillPromotersAndTerminatorsOfParticlesKindsManager(GetVoxelSimulationSpace().GetGenomeLine(0));
        }
        else
            LoggersManagerObject.Log(STREAM("TABLE OF OPERONS NOT READ - no promoter and no terminator will be filled from the table"));
    }
}

// [ASSOCIATION 2026-12] NEW: GetAllPossibleReactionsFromParticlesInProximity walks ParticleKind::AssociatedChemicalReactions for every kind
// it finds near a particle. That set is built by PreprocessLinkAndAssociateEveryParticleKindWithProperChemicalReaction, which was called from
// ONE place only, the reading of a binary file. On the path of ADD ILLINOIS DATA, then READ UPDATED ILLINOIS CHEMICAL REACTIONS, then
// GENERATE WHOLE CELL, it was never called, so EVERY kind carried an empty set and NO reaction could ever be found, however close the
// particles stood. Measured on the generated cell: 0 kinds with an associated reaction before, 635 after, and the number of reactions
// executed in ten steps went from 0 to more than four thousand. The association is built here, after the reactions are loaded and before
// the first particle is generated.
void CellEngineWholeCellGenerationPhasesManager::LinkParticlesKindsWithChemicalReactionsBeforeGenerationOfWholeCell()
{
    ChemicalReactionsManagerObject.PreprocessAllChemicalReactions(CellEngineConfigDataObject.ReverseReactantsAndProductsBecauseOfFormerErrorBool);

    // [MOVED HERE 2026-12] The four special reactions of transcription and of translation are added AFTER the rebuilding above and BEFORE
    // the linking below. Added any earlier, the rebuilding left the map pointing at the wrong places and reaction 151 was found with an
    // empty list of ingredients, so no kind was ever associated with it and it could never be considered by the matcher.
    if (CellEngineConfigDataObject.AddChemicalReactionsOfTranscriptionAndTranslation == true)
        CellEngineIllinoisDataCreator::AddChemicalReactionsOfTranscriptionAndTranslation();

    CellEngineParticlesBinaryDataFileReaderWriter::PreprocessLinkAndAssociateEveryParticleKindWithProperChemicalReaction();

    UnsignedInt NumberOfParticlesKindsWithAnAssociatedChemicalReaction = 0;
    for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds | std::views::values)
        if (ParticleKindObject.AssociatedChemicalReactions.empty() == false)
            NumberOfParticlesKindsWithAnAssociatedChemicalReaction++;

    LoggersManagerObject.Log(STREAM("PARTICLES KINDS LINKED WITH CHEMICAL REACTIONS: kinds with at least one associated reaction = " << NumberOfParticlesKindsWithAnAssociatedChemicalReaction << " of " << ParticlesKindsManagerObject.ParticlesKinds.size()));

    // [CHARGED TRANSFER RNA ON THE PATH OF GENERATION 2026-12] ADDED. The codons and the numbers of the amino acids and of the transfer RNAs
    // are mapped here as well. Until now this was done ONLY by the reader of the binary file, so a cell generated from scratch knew no
    // charged transfer RNA at all: IstRNACharged answered false for every kind, nothing was ever put into the list of charged transfer RNAs
    // found in the proximity, and a translation could neither begin, because there was no first amino acid, nor go on, because there was no
    // transfer RNA to answer the codon.
    // [THE FOUR BUILDING BLOCKS OF RNA 2026-12] ADDED - the numbers of the kinds adenosine, cytidine, guanosine, thymidine and uridine
    // triphosphate are found here as well.
    //
    // WHY. These five numbers are what IsFreeRNANucleotide and IsFreeDNANucleotide compare against, and a polymerase adds a nucleotide to a
    // growing RNA only from among them. FindNucleotidesIdentifiers had exactly ONE caller in the whole program, in the reader of the binary
    // file, so on the path of GENERATING a cell from scratch all five numbers stayed at zero. Nothing could then be recognised as a building
    // block of RNA - worse, zero is itself the number of a registered kind, so entirely wrong particles were collected as if they were
    // nucleotides - and a transcription which had begun could never add one single letter. This is the same kind of fault as the linking of the
    // kinds with their reactions and the mapping of the amino acids, both of which had only one caller in that same place.
    CellEngineParticlesBinaryDataFileReaderWriter::FindNucleotidesIdentifiers();

    LoggersManagerObject.Log(STREAM("THE BUILDING BLOCKS OF RNA AND DNA FOUND BEFORE GENERATION: adenosine = " << CellEngineConfigDataObject.ATP_ID << ", cytidine = " << CellEngineConfigDataObject.CTP_ID << ", guanosine = " << CellEngineConfigDataObject.GTP_ID << ", thymidine = " << CellEngineConfigDataObject.TTP_ID << ", uridine = " << CellEngineConfigDataObject.UTP_ID));

    CellEngineAminoAcidsManagerObject.MapAminoAcidsForProperCodons();

    const UnsignedInt NumberOfAminoAcidsMapped = CellEngineAminoAcidsManagerObject.MapAminoAcidsIdToAminoAcidsObjectForKindsWhichAreRegistered();

    LoggersManagerObject.Log(STREAM("AMINO ACIDS AND TRANSFER RNAS MAPPED BEFORE GENERATION: amino acids mapped = " << NumberOfAminoAcidsMapped));

    // [MISSING STARTING COUNTS 2026-12] ADDED - the kinds which some reaction asks for but which the data leaves with no copies at all are given
    // a starting number of copies here, BEFORE the particles are generated, so that the generation really creates them.
    // [PROTEASE 2026-12] ADDED - the reactions which break proteins down, registered here for the same reason as the reactions of transcription
    // and of translation: after the vector of reactions has been rebuilt and before the kinds are linked with their reactions.
    if (CellEngineConfigDataObject.AddChemicalReactionsOfDigestionOfProteinsByProtease == true)
        CellEngineIllinoisDataCreator::AddChemicalReactionsOfDigestionOfProteinsByProtease();

    const UnsignedInt NumberOfKindsWhichWereGivenCopies = CellEngineIllinoisDataCreator::AddStartingCountsForSpeciesWhichAreAskedForByReactionsButHaveNoCopies();

    LoggersManagerObject.Log(STREAM("STARTING COUNTS GIVEN TO KINDS WHICH HAD NONE: kinds = " << NumberOfKindsWhichWereGivenCopies));
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfClearingOfSpace() const
{
    // [V33 2027-01] EACH OF THE THREE STEPS OF THIS PART IS NOW ANNOUNCED BEFORE IT BEGINS AND TIMED WHEN IT ENDS. This part does three quite
    // different things, and when it seemed to take for ever there was no way of telling which of the three it was sitting in, because the only
    // words written were those of the part as a whole. Now the log names the step it is about to do, so the LAST line written is the step which
    // is slow, even if it never finishes.
    const auto SayTheStepBegins = [](const std::string& NameOfStep)
    {
        LoggersManagerObject.Log(STREAM("   PART 1, STEP BEGINS: " << NameOfStep));

        return std::chrono::high_resolution_clock::now();
    };

    const auto SayTheStepIsDone = [](const std::string& NameOfStep, const std::chrono::high_resolution_clock::time_point& TimeOfStart)
    {
        LoggersManagerObject.Log(STREAM("   PART 1, STEP DONE  : " << NameOfStep << " - " << std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - TimeOfStart).count() << " s"));
    };

    const auto TimeOfReadingTheTables = SayTheStepBegins("reading the tables of the genome - the operons and the locations of the complexes");
    ReadTablesOfGenomeUsedByGenerationOfWholeCell();
    SayTheStepIsDone("reading the tables of the genome", TimeOfReadingTheTables);

    const auto TimeOfLinking = SayTheStepBegins("linking every kind of particle with the chemical reactions it can take part in");
    LinkParticlesKindsWithChemicalReactionsBeforeGenerationOfWholeCell();
    SayTheStepIsDone("linking the kinds with the reactions", TimeOfLinking);

    const auto TimeOfClearing = SayTheStepBegins("clearing the voxel space itself - " + std::to_string(static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension) * static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension) * static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension) * 8.0 / 1e9) + " thousand million bytes are written here");

    if (CellEngineConfigDataObject.TypeOfClearingOfSpaceBeforeGeneration == CellEngineConfigData::TypesOfClearingOfSpaceBeforeGeneration::ClearEverything)
        GetVoxelSimulationSpace().ClearVoxelSpaceAndParticles();
    else
    if (CellEngineConfigDataObject.TypeOfClearingOfSpaceBeforeGeneration == CellEngineConfigData::TypesOfClearingOfSpaceBeforeGeneration::KeepChromosomeAndClearTheRest)
        GetVoxelSimulationSpace().ClearAllParticlesExceptNucleicAcids();

    SayTheStepIsDone("clearing the voxel space itself", TimeOfClearing);
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfRibosomes() const
{
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::Ribosome, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfPolymerases() const
{
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::RNAPolymerase, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::DNAPolymerase, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfChromosome() const
{
    GetVoxelSimulationSpace().GenerateChromosomeOfWholeCell(0, true, CellEngineConfigDataObject.SeedForGenerationOfChromosome);
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfProteinsAndComplexes() const
{
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::RibosomeProtein, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::PolymeraseProtein, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::RNAPolymeraseProtein, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::ProteinFrac, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::OtherProtein, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfMembraneBilayer() const
{
    // [TRANSMEMBRANE 2026-12] The channels go in BEFORE the lipid, and this order is not a detail. A complex which crosses the bilayer needs
    // a clear line of voxels from the inner face to the outer one, and the two leaflets of lipid sit exactly across that line - so with the
    // lipid placed first almost every channel is blocked, and the ones that got through only did so where rounding moved a lipid aside.
    // Placed first, the channels stand where they belong and the lipid fills in around them, which is also how a real membrane is built.
    GetVoxelSimulationSpace().GenerateComplexesCrossingMembrane();

    GetVoxelSimulationSpace().GenerateMembraneBilayerOfWholeCell();
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfMembraneProteins() const
{
    GetVoxelSimulationSpace().GenerateMembraneProteinsInPeripheralLayer();

    // [COMPLEXES 2026-12] ADDED - the complexes of the membrane carry the compartment m, which the reactions file did not have before the
    // versions Ver1 and Ver2 were made. They go into the same peripheral layer as the single proteins of the membrane.
    GetVoxelSimulationSpace().GenerateComplexesOfMembraneInPeripheralLayer();

}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfNucleicAcidsOfRNA() const
{
    for (const bool ModifyParticleKindIdForRNA : { false, true })
    {
        GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::tRNA_uncharged, ModifyParticleKindIdForRNA, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
        GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::tRNA_charged, ModifyParticleKindIdForRNA, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
        GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::mRNA, ModifyParticleKindIdForRNA, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
        GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::rRNA, ModifyParticleKindIdForRNA, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
    }

    GenerateFreeNucleotidesAndProteinsInBuildingProcess();
}

// [TRANSCRIPTION AND TRANSLATION 2026-12] NEW: the single free particles which transcription and translation need in order to begin at all.
// A free RNA nucleotide is a particle of the kind of RNA which has NO link to a previous and NO link to a next nucleotide, so it belongs to
// no chain. The polymerase takes one of them as the first nucleotide of the new RNA. The particle of the protein being built is what the
// ribosome attaches to before it starts adding amino acids. Neither was ever generated, so both lists stayed empty for ever.
void CellEngineWholeCellGenerationPhasesManager::GenerateFreeNucleotidesAndProteinsInBuildingProcess()
{
    const auto GenerateSingleFreeParticlesOfKind = [](const std::string& NameOfKind, const UnsignedInt NumberOfParticlesToGenerate)
    {
        const auto ParticleKindObject = ParticlesKindsManagerObject.GetParticleKindFromStrId(NameOfKind);

        if (ParticleKindObject.has_value() == false)
        {
            LoggersManagerObject.Log(STREAM("THE KIND " << NameOfKind << " IS NOT REGISTERED - no single free particle of it is generated"));

            return UnsignedInt{ 0 };
        }

        return GetVoxelSimulationSpace().GenerateSingleFreeParticlesOfChosenKindInCytoplasm(ParticleKindObject.value().ParticleKindId, NumberOfParticlesToGenerate, GetRadiusOfCytoplasm());
    };

    const UnsignedInt NumberOfFreeRNANucleotidesGenerated = GenerateSingleFreeParticlesOfKind("RNANucleotide", CellEngineConfigDataObject.NumberOfFreeRNANucleotidesToGenerate);
    const UnsignedInt NumberOfProteinsInBuildingProcessGenerated = GenerateSingleFreeParticlesOfKind("ProteinInBuildingProcess", CellEngineConfigDataObject.NumberOfParticlesOfProteinInBuildingProcessToGenerate);

    LoggersManagerObject.Log(STREAM("SINGLE FREE PARTICLES FOR TRANSCRIPTION AND TRANSLATION GENERATED: free RNA nucleotides = " << NumberOfFreeRNANucleotidesGenerated << ", particles of protein in building process = " << NumberOfProteinsInBuildingProcessGenerated));
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfMetabolites() const
{
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::Basic, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
    GetVoxelSimulationSpace().InsertNewRandomParticlesForType(ParticlesTypes::Other, false, GetRadiusOfCytoplasm(), GetSizeOfCytoplasm());
}

void CellEngineWholeCellGenerationPhasesManager::ExecutePhaseOfExtracellularSpecies() const
{
    GetVoxelSimulationSpace().GenerateExtracellularParticlesOutsideMembrane();
}

void CellEngineWholeCellGenerationPhasesManager::StartGenerationOfWholeCellFromFirstPhase()
{
    ResultsOfPhases.clear();
    IndexOfNextPhaseToExecute = 0;
    TextOfProgressOfGeneration = "GENERATION OF THE WHOLE CELL NOT STARTED YET";
}

// [PART OF A BIGGER BOX 2026-12] NEW: moves past the next phase without executing it and records a result which says so, so the count of
// the phases and the list of results stay complete and the log shows plainly which phase was left out and why.
bool CellEngineWholeCellGenerationPhasesManager::SkipNextPhaseOfGenerationOfWholeCell()
{
    if (AreAllPhasesExecuted() == true)
        return false;

    ResultOfOnePhaseOfGeneration ResultOfSkippedPhase;
    ResultOfSkippedPhase.NameOfPhase = GetNameOfPhase(IndexOfNextPhaseToExecute) + " - SKIPPED";
    ResultOfSkippedPhase.NumberOfParticlesAddedInPhase = 0;
    ResultOfSkippedPhase.TimeOfPhaseInSeconds = 0.0;
    ResultsOfPhases.emplace_back(ResultOfSkippedPhase);

    LoggersManagerObject.Log(STREAM("PHASE " << IndexOfNextPhaseToExecute + 1 << " OF " << GetNumberOfPhases() << " SKIPPED: " << ResultOfSkippedPhase.NameOfPhase));

    IndexOfNextPhaseToExecute++;

    return true;
}

bool CellEngineWholeCellGenerationPhasesManager::ExecuteNextPhaseOfGenerationOfWholeCell()
{
    if (AreAllPhasesExecuted() == true)
        return false;

    const UnsignedInt IndexOfPhase = IndexOfNextPhaseToExecute;
    const string NameOfPhase = GetNameOfPhase(IndexOfPhase);
    const UnsignedInt ExpectedNumberOfParticles = GetExpectedNumberOfParticlesOfPhase(IndexOfPhase);

    // written BEFORE the phase runs, so a phase which takes minutes says what it is doing while it does it
    TextOfProgressOfGeneration = "PHASE " + to_string(IndexOfPhase + 1) + " OF " + to_string(GetNumberOfPhases()) + " RUNNING: " + NameOfPhase + (ExpectedNumberOfParticles > 0 ? " - about " + to_string(ExpectedNumberOfParticles) + " particles to place" : "");

    LoggersManagerObject.Log(STREAM(TextOfProgressOfGeneration));

    ExecuteOnePhaseAndMeasureWhatItDid(IndexOfPhase, NameOfPhase);

    IndexOfNextPhaseToExecute++;

    return true;
}

// [V30 2027-01] NEW - the body of one phase, which is nothing but the choice of which phase is meant. It was taken out of the function above so
// that the phases can be run one at a time from the menu through exactly the same code, and can never drift apart from one another.
void CellEngineWholeCellGenerationPhasesManager::ExecuteBodyOfChosenPhase(const UnsignedInt IndexOfPhase) const
{
    try
    {
        switch (static_cast<PhasesOfGenerationOfWholeCell>(IndexOfPhase))
        {
            case PhasesOfGenerationOfWholeCell::ClearingOfSpace : ExecutePhaseOfClearingOfSpace(); break;
            case PhasesOfGenerationOfWholeCell::Ribosomes : ExecutePhaseOfRibosomes(); break;
            case PhasesOfGenerationOfWholeCell::Polymerases : ExecutePhaseOfPolymerases(); break;
            case PhasesOfGenerationOfWholeCell::Chromosome : ExecutePhaseOfChromosome(); break;
            case PhasesOfGenerationOfWholeCell::ProteinsAndComplexes : ExecutePhaseOfProteinsAndComplexes(); break;
            case PhasesOfGenerationOfWholeCell::MembraneBilayer : ExecutePhaseOfMembraneBilayer(); break;
            case PhasesOfGenerationOfWholeCell::MembraneProteins : ExecutePhaseOfMembraneProteins(); break;
            case PhasesOfGenerationOfWholeCell::NucleicAcidsOfRNA : ExecutePhaseOfNucleicAcidsOfRNA(); break;
            case PhasesOfGenerationOfWholeCell::Metabolites : ExecutePhaseOfMetabolites(); break;
            case PhasesOfGenerationOfWholeCell::ExtracellularSpecies : ExecutePhaseOfExtracellularSpecies(); break;

            default : break;
        }
    }
    CATCH("executing one phase of generation of the whole cell")
}

// [V30 2027-01] NEW - runs one phase and writes down what it did: how long it took, how many particles it added, and of which kinds
void CellEngineWholeCellGenerationPhasesManager::ExecuteOnePhaseAndMeasureWhatItDid(const UnsignedInt IndexOfPhase, const string& NameOfPhase)
{
    const auto TimeOfStartOfPhase = chrono::high_resolution_clock::now();
    // [V33 2027-01] THE COUNTING BEFORE THE PART IS NOW ANNOUNCED TOO. It used to be the one thing which happened after the words "PART n RUNNING"
    // and before anything else was written, so while it was being done the program looked as though it had stopped with no words to say where it was.
    LoggersManagerObject.Log(STREAM("   COUNTING THE PARTICLES IN THE SPACE BEFORE THE PART BEGINS"));

    UnsignedInt NumberOfParticlesBeforePhase = 0;
    const vector<UnsignedInt> NumbersOfParticlesPerTypeBeforePhase = GetNumbersOfParticlesInSpacePerTypeAndTheirTotal(NumberOfParticlesBeforePhase);

    ExecuteBodyOfChosenPhase(IndexOfPhase);

    SaveResultOfPhaseAndWriteItToLog(NameOfPhase, NumberOfParticlesBeforePhase, NumbersOfParticlesPerTypeBeforePhase, chrono::duration<double>(chrono::high_resolution_clock::now() - TimeOfStartOfPhase).count());
}

// [V30 2027-01] NEW - runs ONE chosen phase, whichever the person asked for, through the same code as the ordinary run and with the same writing
// down of what it did. It does NOT move the place at which the ordinary phase by phase run stands, so the two ways of generating do not disturb
// one another: pressing the button for one part leaves "EXECUTE NEXT PHASE" exactly where it was.
void CellEngineWholeCellGenerationPhasesManager::ExecuteChosenPhaseOfGenerationOfWholeCell(const UnsignedInt IndexOfPhase)
{
    if (IndexOfPhase >= GetNumberOfPhases())
        return;

    const string NameOfPhase = GetNameOfPhase(IndexOfPhase);

    TextOfProgressOfGeneration = "PART " + to_string(IndexOfPhase + 1) + " OF " + to_string(GetNumberOfPhases()) + " RUNNING ON ITS OWN: " + NameOfPhase;

    LoggersManagerObject.Log(STREAM(TextOfProgressOfGeneration));

    ExecuteOnePhaseAndMeasureWhatItDid(IndexOfPhase, NameOfPhase);
}

void CellEngineWholeCellGenerationPhasesManager::ExecuteAllPhasesOfGenerationOfWholeCell()
{
    StartGenerationOfWholeCellFromFirstPhase();

    while (ExecuteNextPhaseOfGenerationOfWholeCell() == true)
        ;

    LoggersManagerObject.Log(STREAM("GENERATION OF THE WHOLE CELL FINISHED: " << GetNumberOfParticlesAddedInAllPhases() << " particles added in " << GetTimeOfAllPhasesInSeconds() << " s over " << ResultsOfPhases.size() << " phases"));
}

UnsignedInt CellEngineWholeCellGenerationPhasesManager::GetNumberOfParticlesAddedInAllPhases() const
{
    return accumulate(ResultsOfPhases.begin(), ResultsOfPhases.end(), static_cast<UnsignedInt>(0), [](const UnsignedInt Sum, const ResultOfOnePhaseOfGeneration& ResultOfPhase){ return Sum + ResultOfPhase.NumberOfParticlesAddedInPhase; });
}

double CellEngineWholeCellGenerationPhasesManager::GetTimeOfAllPhasesInSeconds() const
{
    return accumulate(ResultsOfPhases.begin(), ResultsOfPhases.end(), 0.0, [](const double Sum, const ResultOfOnePhaseOfGeneration& ResultOfPhase){ return Sum + ResultOfPhase.TimeOfPhaseInSeconds; });
}
