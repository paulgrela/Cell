
#ifndef CELL_ENGINE_CONFIG_DATA_H
#define CELL_ENGINE_CONFIG_DATA_H

#include "vmath.h"
#include <random>

#include "sb7color.h"

#include "ExceptionsMacro.h"
#include "CellEngineTypes.h"

class CellEngineConfigData
{
public:
    int XTopMainWindow{};
    int YTopMainWindow{};
    int WidthMainWindow{};
    int HeightMainWindow{};
    int XTopMenuWindow{};
    int YTopMenuWindow{};
    int WidthMenuWindow{};
    int HeightMenuWindow{};
    int XTopSecondWindow{};
    int YTopSecondWindow{};
    int WidthSecondWindow{};
    int HeightSecondWindow{};
public:
    bool PrintLogToConsole = true;
    bool PrintLogToFiles = true;

    bool PrintLogLineNumberToConsole = false;
    bool PrintLogDateTimeToConsole = false;
    bool PrintLogProcessIdToConsole = false;
    bool PrintLogProcessPriorityLevelToConsole = false;
    bool PrintLogThreadIdToConsole = false;

    bool PrintLogLineNumberToFile = true;
    bool PrintLogDateTimeToFile = true;
    bool PrintLogProcessIdToFile = false;
    bool PrintLogProcessPriorityLevelToFile = false;
    bool PrintLogThreadIdToFile = false;

    UnsignedInt MaximalNumberOfLinesInOneFile = 100000;

    bool PrintLogToCommonFileWhenPrintLogToSpecialFile = true;
public:
    bool PrintAtomDescriptionOnScreen{};
    bool LogParametersOfRenderingToFile{};
public:
    std::string TimeParametersOfRenderingStr;
    std::string ExecutionDurationTimeForDrawingParticlesStr;
    std::string NumberOfRenderedAtomsParametersOfRenderingStr;
public:
    bool GenomeReadFromFile = false;
public:
    bool MixedFullAtomWithVoxelSpace = false;
public:
    enum class TypesOfFileToRead : UnsignedInt
    {
        BinaryFile = 0,
        CIFFile = 1,
        PDBFile = 2
    };
    TypesOfFileToRead TypeOfFileToRead = TypesOfFileToRead::BinaryFile;
public:
    enum class TypesOfSpace : UnsignedInt
    {
        FullAtomSimulationSpace = 1,
        VoxelSimulationSpace = 2,
    };
    TypesOfSpace TypeOfSpace = TypesOfSpace::FullAtomSimulationSpace;
public:
    bool MultiThreaded{};
    bool SetProcessPriorityHighest{};
public:
    bool FullAtomMPIParallelProcessesExecution = false;
public:
    bool NonParallelProcessesExecution = false;
public:
    bool GatherCancelledParticlesIndexes = false;
public:
    UnsignedInt MainMPIProcessNumber = 0;
public:
    bool OpenGLGraphicsSwitchedOff = false;
public:
    UnsignedInt NumberOfParticlesSectorsInX = 1;
    UnsignedInt NumberOfParticlesSectorsInY = 1;
    UnsignedInt NumberOfParticlesSectorsInZ = 1;
public:
    RealType ShiftCenterX = 2560.0f;
    RealType ShiftCenterY = 2560.0f;
    RealType ShiftCenterZ = 2560.0f;
public:
    RealType SizeOfParticlesSectorX = 128.0f;
    RealType SizeOfParticlesSectorY = 128.0f;
    RealType SizeOfParticlesSectorZ = 128.0f;
public:
    UnsignedInt SizeOfSimulationSpaceInEachDimension{};
public:
    float DivisionFactorForSimulationSpace{};
    float DivisionFactorForReadingPositionsOfParticles{ 1.0 };
    float DivisionFactorForGeneratingPositionsOfParticles{ 1.0 };
    // [SIZES 2026-12] ADDED - when true the generators of the VOXEL simulation space give every particle the radius which its mass says
    // it has, instead of a divisor of the radius of the cell. The full atom simulation space does not read this field at all.
    bool UsePhysicalSizesOfParticlesInVoxelSpace{ true };
    // [SIZES 2026-12] ADDED - how many ribosomes the generator places. 500 is the number measured for this organism.
    UnsignedInt NumberOfRibosomesToGenerate{ 500 };
    // [DIFFUSION 2026-12] ADDED - when true a particle of the VOXEL simulation space hops only in that fraction of the steps which its
    // size allows, and DNA and ribosomes do not hop at all. The full atom simulation space does not read this field at all.
    bool UseHopProbabilitiesOfParticlesKindsInVoxelSpace{ true };
    // [NUCLEOTIDES 2026-12] ADDED - one particle per nucleotide where the grid allows it (1024^3 and 2048^3); at 512^3 and 256^3 the
    // generator keeps one particle per bead of ten base pairs whatever this field says, because a voxel there is longer than the arc
    // which a backbone of DNA travels per base pair.
    bool GenerateChromosomeAsSingleNucleotidesInVoxelSpace{ true };
    // [MEMBRANE 2026-12] ADDED - how the lipid bilayer is built. See CellEngineMembraneInVoxelSpaceGenerator.cpp for the counts: at 1024^3
    // OneLeaflet is 2.0e6 lipid particles, TwoLeaflets 4.0e6 and FillWholeShell 2.0e7, against the 1.55e6 lipid molecules the real membrane
    // holds - so TwoLeaflets is the honest model and FillWholeShell is kept only so the two can be compared. Any layer of lipids SEALS the
    // cell, so with WithoutLipidParticles the boundary stays open and the reactions do the transport.
    enum class TypesOfGenerationOfMembraneBilayer : UnsignedInt
    {
        WithoutLipidParticles = 0,
        OneLeaflet = 1,
        TwoLeaflets = 2,
        FillWholeShell = 3
    };
    TypesOfGenerationOfMembraneBilayer TypeOfGenerationOfMembraneBilayer{ TypesOfGenerationOfMembraneBilayer::WithoutLipidParticles };
    // [PHASES 2026-12] ADDED - what the generation of the whole cell does to what is already in the space before it starts
    enum class TypesOfClearingOfSpaceBeforeGeneration : UnsignedInt
    {
        ClearEverything = 0,
        KeepChromosomeAndClearTheRest = 1,
        ClearNothing = 2
    };
    TypesOfClearingOfSpaceBeforeGeneration TypeOfClearingOfSpaceBeforeGeneration{ TypesOfClearingOfSpaceBeforeGeneration::ClearEverything };
    UnsignedInt SeedForGenerationOfChromosome{ 777 };
    // [COMPLEXES 2026-12] ADDED - which file of reactions the VOXEL simulation space reads, and so whether the 26 macromolecular complexes
    // of JCVI-syn3A are formed in one step from their subunits or through the 180 bimolecular associations and 154 intermediates of the
    // assembly pathway. The full atom simulation space always reads Syn3A_updated.xml, as it did before.
    //   WithoutComplexes               Syn3A_updated.xml        308 species, 356 reactions - no complexes at all
    //   InOneStepFromSubunits          Syn3A_updated_Ver1.xml   461 species, 382 reactions - all subunits to the complex in one reaction
    //   StepByStepWithIntermediates    Syn3A_updated_Ver2.xml   615 species, 536 reactions - 154 intermediates, order enforced
    enum class TypesOfGenerationOfComplexesOfProteins : UnsignedInt
    {
        WithoutComplexes = 0,
        InOneStepFromSubunits = 1,
        StepByStepWithIntermediates = 2
    };
    TypesOfGenerationOfComplexesOfProteins TypeOfGenerationOfComplexesOfProteins{ TypesOfGenerationOfComplexesOfProteins::WithoutComplexes };
    // [TRANSPORT 2026-12] ADDED - where a reaction that moves something across the membrane is allowed to happen. The reactions file names no
    // transporter protein, as no metabolic model does, so with AnywhereOnBoundary transport fires wherever substrate and product meet, which
    // is what the code did before. With OnlyAtMembraneOfCell it fires only where the participants are inside the shells of the membrane, so
    // the channels matter. Read by the VOXEL simulation space only.
    enum class TypesOfTransportThroughMembrane : UnsignedInt
    {
        AnywhereOnBoundary = 0,
        OnlyAtMembraneOfCell = 1,
        // [TRANSMEMBRANE 2026-12] ADDED - the strictest and the physically right one: the reaction happens only where a complex which
        // CROSSES the bilayer stands, so a substrate goes through a channel and not through the lipid
        OnlyThroughComplexCrossingMembrane = 2
    };
    TypesOfTransportThroughMembrane TypeOfTransportThroughMembrane{ TypesOfTransportThroughMembrane::AnywhereOnBoundary };
    // [TRANSMEMBRANE 2026-12] ADDED - how many directions to try before giving up on one copy of a complex that crosses the bilayer
    UnsignedInt NumberOfTriesOfPlacingOneComplexCrossingMembrane{ 32 };

    // [TRANSCRIPTION AND TRANSLATION 2026-12] the polymerase cannot start unless a FREE RNA NUCLEOTIDE stands near it, and the ribosome
    // cannot start unless a particle of the protein being built stands near it. A free nucleotide is one which has no link to a previous
    // and no link to a next nucleotide, so it belongs to no chain. Neither of them was ever generated, so both lists stayed empty and the
    // four special functions of transcription and of translation could never do anything at all.
    // [ONE VOXEL PER NUCLEOTIDE BELOW THE GEOMETRIC LIMIT 2026-12] The distance along the helix from one nucleotide to the next is 0.688 nm.
    // When a voxel is larger than that, two neighbours on the helix want the same voxel and the generator has to push some of them aside. At
    // 1024^3 a voxel is 0.5 nm and there is no problem. At 512^3 a voxel is 1.0 nm, so the limit is not met and the generator used to refuse.
    // The voxel space is a logical model in which the sizes are an assumed approximation, so on the decision of the author this switch allows
    // one voxel per nucleotide below that limit as well, and the number of nucleotides pushed aside is reported so the cost is visible.
    bool AllowOneVoxelPerNucleotideBelowGeometricLimit{ false };

    // [ONE STEP = ONE VOXEL 2026-12] ON, on the decision of the author of the project. The voxel space is a LOGICAL model, so the helix is
    // allowed to be longer and thinner than real DNA. Three numbers are then set from the size of the voxel and from nothing else:
    //   the axis advances EXACTLY ONE VOXEL for every base pair, so two nucleotides which follow one another never want the same voxel,
    //   the two backbones stand EXACTLY ONE VOXEL apart, so the two nucleotides of one pair are neighbours with nothing between them,
    //   the thread is THIN, half a voxel of radius instead of 1.7 nanometres, because the thickness of the bead is what used to stop the
    //   growth of the chain: the growth gives up when a new bead can no longer be placed without touching another, and THAT, and not the
    //   length which was asked for, is what held the axis at 26,698 nanometres however much more was requested.
    bool GenerateDNAWithPairedNucleotidesInNeighbourVoxels{ true };

    UnsignedInt NumberOfFreeRNANucleotidesToGenerate{ 20000 };
    UnsignedInt NumberOfParticlesOfProteinInBuildingProcessToGenerate{ 500 };
    // OFF, and now for a reason which is understood. With the registering of the reactions moved to its proper place the four reactions ARE
    // matched at last - and the moment they are, the program stops in RibosomeTranslationContinueSpecialReactionFunction. The cause is that a
    // link from one particle to another is a RAW POINTER to an address, and a particle can be moved or removed while the pointer still holds
    // its old address. Such a pointer is not null and CANNOT be told apart from a good one, because any check would have to read through it,
    // which is itself what stops the program. The cure is to keep the UNIQUE NUMBER of the linked particle instead of its address, and to
    // look the particle up by that number. That is a change to how links are stored, not a guard that can be added at the point of use.
    bool AddChemicalReactionsOfTranscriptionAndTranslation{ false };

    // [SOURCE OF PROMOTERS 2026-12] where the promoters and the terminators come from. The finder of sequences which the project already
    // had reads them off the genome and always runs. The measured table adds the operons which were mapped experimentally, and every row
    // of it is verified against the genome before it is used. The predictor can fill the operons for which the table holds no measured
    // -10, or it can be run only to report where it disagrees with the measured data, which is the safe way to compare the two.
    enum class TypesOfSourceOfPromotersAndTerminators : std::uint8_t
    {
        OnlyFinderOfSequencesOfGenome = 0,
        FinderAndMeasuredTableOfOperons = 1,
        FinderAndTableAndPredictionWhereTableHasNoMeasuredBox10 = 2,
        FinderAndTableAndPredictionOnlyAsCrossCheck = 3
    };
    TypesOfSourceOfPromotersAndTerminators TypeOfSourceOfPromotersAndTerminators{ TypesOfSourceOfPromotersAndTerminators::FinderAndMeasuredTableOfOperons };
public:
    UnsignedInt Radius1ForGenerationOfParticles{ 400 };
    UnsignedInt Radius1SizeForGenerationOfParticles{ 400 };
    UnsignedInt Radius2ForGenerationOfParticles{ 420 };
    UnsignedInt Radius2SizeForGenerationOfParticles{ 45 };
public:
    bool CompareBoundsBySectorsBounds = true;
    bool CompareBoundsBySpaceBounds = true;
public:
    bool DNAPaired = true;
    UnsignedInt SizeOfAdvanceDuringGenerationOfRandomDNA = 50;
public:
    UnsignedInt SimulationSpaceSelectionStartXPos{}, SimulationSpaceSelectionStartYPos{}, SimulationSpaceSelectionStartZPos{};
    UnsignedInt SimulationSpaceSelectionStepX{}, SimulationSpaceSelectionStepY{}, SimulationSpaceSelectionStepZ{};
    UnsignedInt SimulationSpaceSelectionSizeX{}, SimulationSpaceSelectionSizeY{}, SimulationSpaceSelectionSizeZ{};
public:
    UnsignedInt SizeOfBigPartOfTheCellMultiplyFactor = 1;
public:
    enum class TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles : UnsignedInt
    {
        NewParticlePlacedInNewRandomPosition = 1,
        NewParticlePlacedInPositionDeterminedFromPositionOfFormerReactantParticle = 2
    };
    TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles TypeOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles = TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInNewRandomPosition;
public:
    enum class TypesOfSychronizationfSimulationExecutedInThreads : UnsignedInt
    {
        SynchronizeSimulationExecutedInThreadsByOneGlobalBarrier = 1,
        SynchronizeSimulationExecutedInThreadsByLocalBarriersOnWallsBetweenThreads = 2,
        SynchronizeSimulationExecutedInThreadsByConditionalVariableWithTwoMutexes = 3,
        SynchronizeSimulationExecutedInThreadsByConditionalVariableWithOneMutex = 4
    };
    TypesOfSychronizationfSimulationExecutedInThreads TypeOfSychronizationfSimulationExecutedInThreads = TypesOfSychronizationfSimulationExecutedInThreads::SynchronizeSimulationExecutedInThreadsByOneGlobalBarrier;
public:
    enum class TypesOfSychronizationfSimulationExecutedInMPIProcesses : UnsignedInt
    {
        SynchronizeSimulationExecutedInMPIProcessesSymmetrical = 1,
        SynchronizeSimulationExecutedInMPIProcessesNotSymmetrical = 2,
    };
    TypesOfSychronizationfSimulationExecutedInMPIProcesses TypeOfSychronizationfSimulationExecutedInMPIProcesses = TypesOfSychronizationfSimulationExecutedInMPIProcesses::SynchronizeSimulationExecutedInMPIProcessesNotSymmetrical;
public:
    int NumberOfStepsInSimulationOutside = 1;
    int NumberOfStepsInSimulationInside = 1;
    enum class TypesOfSimulation : UnsignedInt
    {
        BothReactionsAndDiffusion = 1,
        OnlyReactions = 2,
        OnlyDiffusion = 3
    };
    TypesOfSimulation TypeOfSimulation = TypesOfSimulation::BothReactionsAndDiffusion;
public:
    UnsignedInt NumberOfXParallelTasksInSimulation = 1;
    UnsignedInt NumberOfYParallelTasksInSimulation = 1;
    UnsignedInt NumberOfZParallelTasksInSimulation = 1;
    UnsignedInt NumberOfXSectorsInOneParallelTasksInSimulation = 20;
    UnsignedInt NumberOfYSectorsInOneParallelTasksInSimulation = 20;
    UnsignedInt NumberOfZSectorsInOneParallelTasksInSimulation = 20;
    UnsignedInt SizeOfXInOneParallelTasksInSimulationSpace = 1024;
    UnsignedInt SizeOfYInOneParallelTasksInSimulationSpace = 1024;
    UnsignedInt SizeOfZInOneParallelTasksInSimulationSpace = 1024;
    UnsignedInt SizeOfXInOneSectorInOneParallelTasksInSimulationSpace = 32;
    UnsignedInt SizeOfYInOneSectorInOneParallelTasksInSimulationSpace = 32;
    UnsignedInt SizeOfZInOneSectorInOneParallelTasksInSimulationSpace = 32;
public:
    UnsignedInt StepToChangeSpaceDivisionForThreads = 2;
public:
    enum class TypesOfExchangeOfParticlesBetweenThreads : UnsignedInt
    {
        InMainThread = 0,
        ParallelInsert = 1,
        ParallelExtract = 2,
        NoExchangePhase = 3
    };
    TypesOfExchangeOfParticlesBetweenThreads TypeOfExchangeOfParticlesBetweenThreads = TypesOfExchangeOfParticlesBetweenThreads::ParallelInsert;
public:
    bool CheckOnlyParticlesCenters = true;
public:
    double RadiusOfCellForDNA{};
public:
    enum class SelectedSpaceStartParametersDrawTypes : UnsignedInt
    {
        DrawFromCenter = 1,
        DrawFromCorner = 2
    };
    SelectedSpaceStartParametersDrawTypes SelectedSpaceStartParametersDrawTypesObject = SelectedSpaceStartParametersDrawTypes::DrawFromCenter;
public:
    enum class RandomColorEngineTypes : UnsignedInt
    {
        Rand = 1,
        mt19937 = 2,
        DefaultRandomEngine = 3
    };
    RandomColorEngineTypes RandomColorEngineObject = RandomColorEngineTypes::Rand;
public:
    bool UseMainColorForAllBondsBetweenAtoms = true;
    vmath::vec3 MainColorForAllBondsBetweenAtoms{};
public:
    std::string CellStateFileName;
    std::string CellStateFileNameBackup;
    std::string CellGenomePositionsFileName;
    std::string CellGenomeSequenceFileName;
    std::string CellGenomeSequenceFastaFileName;
    std::string CellGenomeSequenceFastaOneFileName;
public:
    float SpecularPower = 8.0f;
    float SpecularAlbedo = 0.2222f;
public:
    enum class MakeColorsType : UnsignedInt
    {
        DrawColorForEveryAtom = 1,
        DrawColorForEveryParticle = 2,
        DrawRandomColorForEveryParticleKind = 3,
        DrawRandomColorForEveryUniqueParticle = 4
    };
    MakeColorsType MakeColorsTypeObject = MakeColorsType::DrawColorForEveryParticle;
public:
    bool RenderTheWholePickedParticleInOnePickingColorForVoxelSpace = false;
    bool ShowDetailsOfPickedAtomParticle = false;
public:
    bool DrawBondsBetweenAtoms{};
public:
    float CutZ{};
    float Distance{};
    bool RenderZAxWithDensity1 = false;
    UnsignedInt LoadOfAtomsStep{};
    UnsignedInt LoadOfAtomsStepX{};
    UnsignedInt LoadOfAtomsStepY{};
    UnsignedInt LoadOfAtomsStepZ{};
    bool ShowAtomsInEachPartOfTheCellWhenObserverIsFromOutside = false;
public:
    float XLowToDrawInAtomScale{};
    float XHighToDrawInAtomScale{};
    float YLowToDrawInAtomScale{};
    float YHighToDrawInAtomScale{};
    float ZLowToDrawInAtomScale{};
    float ZHighToDrawInAtomScale{};
public:
    enum class SizeOfAtomsDrawingTypes
    {
        AtomSize = 1,
        ParticleSize = 2,
        AutomaticChangeSize = 3
    };
    SizeOfAtomsDrawingTypes SizeOfAtomsDrawingTypesObject = SizeOfAtomsDrawingTypes::AutomaticChangeSize;
public:
    bool RenderCellWithParallelCPUComputing = true;
public:
    bool UseMainSizeOfAtoms = true;
public:
    float SizeOfAtomChangeStep{};
    float MainSizeOfAtom{};
    float SizeOfAtomX{};
    float SizeOfAtomY{};
    float SizeOfAtomZ{};
    float RotationAngle1{};
    float RotationAngle2{};
    float RotationAngle3{};
    float CameraXPosition{};
    float CameraYPosition{};
    float CameraZPosition{};
    float CameraXMoveShortStep{};
    float CameraYMoveShortStep{};
    float CameraZMoveShortStep{};
    float CameraXMoveLongStep{};
    float CameraYMoveLongStep{};
    float CameraZMoveLongStep{};
    float ViewPositionX{};
    float ViewPositionY{};
    float ViewPositionZ{};
    float ViewXMoveShortStep{};
    float ViewYMoveShortStep{};
    float ViewZMoveShortStep{};
    float ViewXMoveLongStep{};
    float ViewYMoveLongStep{};
    float ViewZMoveLongStep{};
public:
    bool ViewChangeUsingLongStep{};
    bool AutomaticChangeOfLoadAtomsStep{};
public:
    UnsignedInt ChosenStructureIndex = 0;
public:
    vmath::vec3 BackgroundColors[4] = { vmath::FromVec4ToVec3(sb7::color::White), vmath::FromVec4ToVec3(sb7::color::White), vmath::FromVec4ToVec3(sb7::color::White), vmath::FromVec4ToVec3(sb7::color::White) };
    UnsignedInt ChosenBackgroundColor{};
public:
    bool ImGuiDemoWindowMenu = false;
    bool ImGuiLightVersion = false;
public:
    int ChosenShapeOfAtoms = 1;
    UniqueIdUInt32Type DNAIdentifier{};
    UniqueIdUInt32Type RNAIdentifier{};
    UniqueIdUInt32Type ProteinInBuildingProcessIdentifier{};
    UniqueIdUInt32Type ATP_ID{};
    UniqueIdUInt32Type CTP_ID{};
    UniqueIdUInt32Type GTP_ID{};
    UniqueIdUInt32Type TTP_ID{};
    UniqueIdUInt32Type UTP_ID{};
public:
    bool RNAInOneParticle = true;
public:
    bool ReverseReactantsAndProductsBecauseOfFormerErrorBool = true;
public:
    bool UseNewerAutinNamesToAssociateWithIllinoisNames = false;
};

inline CellEngineConfigData CellEngineConfigDataObject;

#endif
