
#ifndef CELL_ENGINE_CONFIG_DATA_H
#define CELL_ENGINE_CONFIG_DATA_H

// [DIAGNOSTIC COUNTERS 2026-12] The counters which were used to find out why the reactions that walk a chain of nucleic acid did not work are
// kept, because they found three real faults and would find the next one in one run instead of in a day. They are switched OFF here, and then
// they cost NOTHING AT ALL: every one of them sat in a path which runs for every candidate particle of every reaction and for every sector of
// every step, and a counter shared by all threads makes them fight over the same line of cache, which on sixty four threads is paid for in
// every single step. Define the name below to have them counted again.
// #define CELL_ENGINE_DIAGNOSTIC_COUNTERS_OF_REACTIONS_WITH_LINKS

#ifdef CELL_ENGINE_DIAGNOSTIC_COUNTERS_OF_REACTIONS_WITH_LINKS
    #define COUNT_FOR_DIAGNOSIS(InstructionOfCounting) InstructionOfCounting
#else
    #define COUNT_FOR_DIAGNOSIS(InstructionOfCounting)
#endif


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
    // [MISSING STARTING COUNTS 2026-12] NEW: how many copies to give to a kind of particle which is asked for by a reaction but which the data
    // of Illinois leaves with no copies at all. Without any copies such a reaction can never be chosen, because one of the things it needs does
    // not exist anywhere in the cell.
    bool AddStartingCountsForSpeciesMissingFromTheData{ true };
    UnsignedInt NumberOfCopiesForSpeciesMissingFromTheData{ 100 };
    // [PROTEASE 2026-12] NEW: the reactions which break a protein down to single amino acids, one amino acid at a time, done by a real particle
    // of a protease. Switched off by default, exactly like the reactions of transcription and of translation.
    bool AddChemicalReactionsOfDigestionOfProteinsByProtease{ false };
    // [NO NUCLEOTIDE LEFT OUT 2026-12] NEW: how far from its wanted voxel a nucleotide of the chromosome may be put when that voxel is taken.
    // One means only the twenty six voxels which touch it, which is what the program did before and which left about one letter in seventeen
    // MISSING FROM THE CHAIN - and a missing letter makes the sequence itself wrong, not only the picture.
    UnsignedInt MaximalDistanceInVoxelsForPlacingNucleotideOfChromosome{ 3 };
    bool FoldingOfChromosomeKeepsAwayFromTheChainAlreadyLaid{ false };
    bool EveryParticleAlreadyPlacedIsAnObstacleForTheChromosome{ true };
    bool PushTheAxisOfChromosomeOutOfParticlesAlreadyPlaced{ true };
    // [AD 4 2026-12] OFF for this genome, and the reason is measured, not assumed: of the 48 promoters which the table of operons verifies against
    // the genome, exactly ONE carries the consensus box at minus thirty five at the distance where it belongs. Demanding that box would therefore
    // stop transcription at 47 promoters out of 48. The machinery is built and tested and can be switched on for a genome whose promoters do
    // carry such a box - see SequenceOfBox35OfPromoter and the two settings under it.
    // [V26 2026-12] THE NUMBERS OF THE FOUR BUILDING BLOCKS WHICH REACTIONS EAT, GIVEN FOR THE WHOLE CELL.
    //
    // Why they are raised. The data of this organism gives about two thousand copies of each of the four nucleotide triphosphates for the whole
    // cell. The cell has a radius of two hundred nanometres, so its volume is 3.35 x 10^-17 of a litre, and two thousand particles in that volume
    // is a concentration of one tenth of a millimolar. A real bacterium holds adenosine triphosphate at about three millimolar and guanosine
    // triphosphate at about half a millimolar, so the data is roughly five times too thin even for the real molecule, and in the simulation it is
    // far worse than five times: a reaction can only use what lies in its own cube of thirty two voxels, and at that concentration a ribosome has
    // a guanosine triphosphate in its own cube only about one time in five. That is why translation never began in the whole cell although every
    // ingredient existed somewhere - measured, and proved by taking the guanosine triphosphate away from the separated test, which then also
    // stopped starting.
    //
    // Fifty thousand for the whole cell is two and a half millimolar, which is the order of the most plentiful nucleotide of a real bacterium, and
    // it puts about five of them in every cube, so a ribosome and a polymerase can reliably find one. The number is for the WHOLE cell; a test
    // which generates one eighth of it divides every starting count by eight, so the eighth receives six thousand two hundred and fifty of each.
    // [TRANSLATION BEGINS AS IT DOES IN NATURE 2026-12] HOW A RIBOSOME IS ALLOWED TO DECIDE THAT AN RNA CAN BE READ.
    //
    // Until now one single test decided it: did the letters of the RNA begin with an invented marker of eight letters. No RNA of this cell ever
    // begins with it, neither the ones the generation places, which carry the letters of their own gene, nor the ones transcription writes,
    // which carry the complement of the DNA. So translation could never begin at all, however many ribosomes, messengers or building blocks
    // stood together.
    //
    // In its place stand the two ways a real bacterium begins, both of which this organism uses:
    //
    //   WAY ONE, with a leader. Somewhere in front of the first codon of the protein there is a short stretch rich in guanine, called the
    //   sequence of Shine and Dalgarno, which is the mirror image of the tail of the RNA inside the small half of the ribosome, so that the two
    //   hold on to each other. A few letters after it stands the first codon of the protein. Measured on this genome: the stretch really is
    //   there, its guanine rising from 12 per cent in the genome as a whole to 45 per cent eight letters before the codon, and 43 per cent of
    //   the genes carry five or six of the six letters where only 1.4 per cent of random places do.
    //
    //   WAY TWO, without a leader. The RNA simply begins with the first codon of the protein. The whole ribosome then takes hold of that codon
    //   directly. Experiment on such bacteria shows that a start codon at the very first letter is by itself enough and nothing else is needed.
    //
    // The first codon of a protein is AUG in 440 of the 458 genes of this genome, GUG in 12 and UUG in 3, so those three are the ones looked for.
    bool RecognizeStartOfTranslationByShineDalgarnoAndStartCodon{ true };
    std::string SequenceOfShineDalgarno{ "AGGAGG" };
    UnsignedInt SmallestNumberOfLettersOfShineDalgarnoWhichMustFit{ 5 };
    UnsignedInt SmallestDistanceFromShineDalgarnoToStartCodon{ 3 };
    UnsignedInt GreatestDistanceFromShineDalgarnoToStartCodon{ 13 };
    // the search is stopped after this many letters, because the beginning of a protein always stands near the beginning of its messenger and a
    // search without an end would be paid for in every sector of every step
    UnsignedInt GreatestNumberOfLettersToSearchForStartOfTranslation{ 60 };
    // the first amino acid of every protein is carried in by one special transfer RNA, the initiator, which in this organism is M_fmettrna_c.
    // With this switched on, the reaction which begins a translation asks for one of them standing near, takes it away, and writes the first
    // codon of the protein straight away, so that the protein really does begin at its first amino acid.
    // [THE ENDING OF TRANSLATION AS IN THIS ORGANISM 2026-12] WHICH THREE LETTERS TELL A RIBOSOME TO STOP.
    //
    // In almost every living thing three groups of three letters mean "stop reading": UAA, UAG and UGA. Mycoplasma and its relatives, and
    // therefore JCVI-syn3A, are one of the exceptions: in them UGA does NOT mean stop. It names the amino acid tryptophan, and a ribosome which
    // meets it carries on reading and puts a tryptophan into the protein. Only UAA and UAG stop a ribosome of this organism.
    //
    // Reading UGA as a stop would cut short every protein of this cell whose gene happens to contain it, and that is a great many of them,
    // because a genome as rich in A and T as this one contains UGA often.
    //
    // The letters are given in both spellings, with U and with T, because a sequence which came from the DNA carries T where an RNA carries U.
    std::vector<std::string> StopCodonsOfTranslation{ "UAA", "UAG", "TAA", "TAG" };
    bool CodonUGACodesTryptophanAsInThisOrganism{ true };

    bool RequireInitiatorTransferRNAForStartOfTranslation{ true };
    std::string NameOfInitiatorTransferRNA{ "M_fmettrna_c" };
    // The initiator is now an ingredient of the reaction which begins a translation, so it meets exactly the difficulty the guanosine
    // triphosphate met: the data gives 2019 of them for the whole cell, which is a quarter of one in each cube of thirty two voxels, and a
    // ribosome can only use what lies in its own cube. Raised to twenty thousand it is about two and a half in each cube. This is above the
    // share an initiator really has of the whole pool of transfer RNA, and it is a deliberate choice of the logical model: lower it and
    // translation becomes rarer, raise it and it becomes commoner.
    UnsignedInt NumberOfCopiesOfInitiatorTransferRNAForWholeCell{ 20000 };

    bool RaiseStartingCountsOfNucleotideTriphosphates{ true };
    UnsignedInt NumberOfCopiesOfEachNucleotideTriphosphateForWholeCell{ 50000 };

    // [THE PROMOTER STANDS WHERE TRANSCRIPTION BEGINS 2026-12] HOW THE POSITION OF A PROMOTER IS DECIDED.
    //
    // Until now a promoter was made only when the table of operons wrote the six letters of the box at minus ten. That column holds a single
    // dash in 145 of the 209 records, so 145 operons were thrown away before anything was even searched for, and only 48 promoters covering 98
    // genes remained. Yet the table writes the place where transcription begins for 208 of the 209 operons, and that place IS the position at
    // which the polymerase starts. The box was only ever a way of finding that place when it was not known.
    //
    // With this switched on, the place where transcription begins is taken as the position of the promoter for every operon which has one, and
    // the box at minus ten is kept only as a refinement where the table really writes it. Measured: 208 promoters covering 448 genes.
    bool UseTranscriptionStartSiteAsPositionOfPromoter{ true };

    // WHAT TO DO WITH THE RECORDS WHOSE PLACE OF BEGINNING WAS NEVER MEASURED.
    //
    // Of the 209 records only 40 are marked as measured. In the others the place of beginning is simply the operon's own first letter, written
    // in when the table was built because nothing better was known. Taken at face value, the transcript of such an operon would begin exactly on
    // the first codon of its gene, so it would carry no leader at all, and 58 per cent of the messengers of the cell would be leaderless, where
    // a real mycoplasma has about 16 per cent.
    //
    //    0 = take the place of beginning exactly as the table writes it. Simple, and shows what the data alone gives.
    //    1 = for those records only, move the promoter a short way in front of the gene, so that the transcript carries the leader the gene
    //        really has - the stretch rich in guanine which the ribosome holds on to. The 40 measured records keep their measured place.
    UnsignedInt WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasured{ 1 };
    UnsignedInt NumberOfLettersOfLeaderToGiveSuchAnOperon{ 12 };

    bool RecognizePromotersByBothBoxes{ false };
    std::string SequenceOfBox35OfPromoter{ "TTGANA" };
    UnsignedInt NumberOfLettersFromStartOfBox35ToStartOfBox10{ 23 };
    UnsignedInt NumberOfLettersTheDistanceBetweenBoxesMayDifferBy{ 3 };
    double MarginOfAvoidanceOfObstaclesByChromosomeInNm{ 0.0 };
    UnsignedInt DistanceInVoxelsKeptByFoldingFromTheChainAlreadyLaid{ 0 };
    // [LONGER SIGNATURE OF A PROMOTER 2026-12] NEW: how many letters of the genome are taken as the SIGNATURE of a promoter, and how many of
    // them lie before the six letter box.
    //
    // Six letters are far too few to name a place in a genome: one chosen six letter sequence turns up by chance about once in every four
    // thousand positions, which in this genome is about two hundred and sixty five times on the two strands together. A signature must have
    // more than about eleven fully named letters before chance occurrences die out, because four multiplied by itself eleven times is larger
    // than the number of positions in the genome. Twenty letters leaves an enormous margin.
    bool FindPromotersByTheirLongerSignatureInTheGenome{ true };
    UnsignedInt LengthOfSignatureOfPromoterInLetters{ 20 };
    UnsignedInt NumberOfLettersOfSignatureBeforeBox10{ 7 };
    // [PROMOTERS WITHOUT A WRITTEN POSITION 2026-12] NEW: twenty two operons of the table write down the six letters of their box but NOT where
    // the box stands. They do, however, write down where the transcription of that operon begins, and a box of this kind always stands a short
    // way before that place. Searching for the written letters in a small window around that place recovers those promoters as well. The window
    // is small on purpose: in thirty positions a chance match is improbable, and the letters must be exactly the ones written down.
    bool FindPromotersWhosePositionIsNotWrittenByTheirStartSite{ true };
    UnsignedInt MaximalDistanceFromStartSiteToSearchForBox10{ 30 };
    // [WHAT TOUCHES A BIG PARTICLE 2026-12] NEW: whether the particles which really TOUCH a big particle are added to the ones it may react
    // with, beside the particles which merely happen to lie in the same sector.
    //
    // WHY THIS IS NEEDED. Two particles are allowed to react when both their centres fall inside the same sector, which is a cube of a fixed
    // size painted on the space. A ribosome at the finest scale is forty voxels across while a sector is thirty two, so a ribosome never fits
    // inside its own sector, most of the cube is filled by the ribosome itself, and a messenger RNA lying against its surface very often has
    // its centre in the NEXT cube - where it is never looked at together with the ribosome. The cube does not move with the particle; this does.
    bool AddParticlesWhichTouchBigParticlesToProximity{ true };
    UnsignedInt SmallestRadiusInVoxelsOfParticleCountedAsBig{ 3 };
    UnsignedInt ReachInVoxelsAroundBigParticleForProximity{ 2 };

    // [THE PLACE WHERE THE PROTEIN IS BORN 2026-12] How many voxels BEYOND THE SURFACE of the ribosome the program may look for a free place in
    // which to create the particle of the new protein when a translation begins. The looking starts one voxel beyond the surface and walks
    // outwards, in six straight directions and eight corner directions at each distance, and stops at the first free place it finds. Before this
    // was added the places tried were fixed numbers of voxels from the CENTRE of the ribosome, the largest of them 14, while the half-width of a
    // ribosome at the finest scale is close to 20 voxels - so every place tried lay inside the ribosome itself and no protein could ever be born.
    UnsignedInt NumberOfVoxelsBeyondTheSurfaceOfRibosomeToLookForPlaceForProtein{ 6 };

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
