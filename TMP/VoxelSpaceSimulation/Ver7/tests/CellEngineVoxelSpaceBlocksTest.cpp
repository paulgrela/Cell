// Headless test of the parallel simulation of the voxel space in colored blocks (CellEngineSimulationParallelTasksExecutionManager)
// It builds a voxel space with particles of many shapes (1 voxel ... ~24000 voxels), chemical reactions conserving "mass",
// runs the simulation with different numbers of threads and checks:
//   - consistency: every voxel of every particle contains its id, no "ghost" voxels, every particle exists exactly once
//   - conservation of particles (diffusion only) and of mass (reactions + diffusion)
//   - pointers between particles (Prev / Next) still point to the same objects (no copies of particles)
//   - determinism: bitwise identical result (fingerprint) for 1, 2, 3, 4 threads with the same seed
//   - particles really move (mean squared displacement), statistics of deferred work, time
//   - mode "imgui": the ImGui menu of the new algorithm (CellEngineImGuiMenu::SimulationsVoxelSimulationSpaceParametersMenu) is drawn without a window,
//     its buttons and a checkbox are clicked through ImGui input events, images of frames are saved as imgui_menu_*.ppm
//   - mode "fixes": unit tests of the fixes of the 5 errors of the former code (ERROR 1 OF 5 ... ERROR 5 OF 5 in the code)
// Modes: all (default) diffusion reactions determinism nucleic speed block64 odd determined fixes imgui old big

#include <iostream>
#include <cfloat>
#include <fstream>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <map>
#include <random>
#include <string>
#include <chrono>
#include <atomic>
#include <thread>

#include "CellEngineImGuiMenu.h"
#include "CellEngineDataBuilderForVoxelSimulationSpace.h"
#include "CellEngineChemicalReactionsManager.h"
#include "CellEngineParticlesKindsManager.h"
#include "CellEngineSimulationExecutionMeasureTimeStatisticsData.h"

using namespace std;

class TestDataBuilderForVoxelSimulationSpace : public CellEngineDataBuilderForVoxelSimulationSpace
{
public:
    void Start()
    {
        SetStartValues();
    }
    ParticlesContainerInternal<Particle>& MainParticles()
    {
        return Particles[0][0][0];
    }
};

static TestDataBuilderForVoxelSimulationSpace* TestBuilder = nullptr;

static CellEngineVoxelSimulationSpace& Space()
{
    return *CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer;
}

enum KindIds : UniqueIdUInt32Type { KindA = 1, KindB = 2, KindC = 3, KindD = 4, KindE = 5, KindF = 6, KindG = 7 };
static const map<UniqueIdUInt32Type, UnsignedInt> MassOfKind{ { KindA, 1 }, { KindB, 1 }, { KindC, 2 }, { KindD, 1 }, { KindE, 2 }, { KindF, 2 }, { KindG, 0 } };

static ListOfVoxelsType MakeBox(const UnsignedInt SX, const UnsignedInt SY, const UnsignedInt SZ)
{
    ListOfVoxelsType Voxels;
    for (UnsignedInt X = 0; X < SX; X++)
        for (UnsignedInt Y = 0; Y < SY; Y++)
            for (UnsignedInt Z = 0; Z < SZ; Z++)
                Voxels.push_back(vector3_16{ static_cast<PositionUInt16Type>(X), static_cast<PositionUInt16Type>(Y), static_cast<PositionUInt16Type>(Z) });
    return Voxels;
}

static ListOfVoxelsType MakeSphere(const SignedInt R)
{
    ListOfVoxelsType Voxels;
    for (SignedInt X = -R; X <= R; X++)
        for (SignedInt Y = -R; Y <= R; Y++)
            for (SignedInt Z = -R; Z <= R; Z++)
                if (X * X + Y * Y + Z * Z <= R * R)
                    Voxels.push_back(vector3_16{ static_cast<PositionUInt16Type>(X + R), static_cast<PositionUInt16Type>(Y + R), static_cast<PositionUInt16Type>(Z + R) });
    return Voxels;
}

static ListOfVoxelsType MakeCross()
{
    return ListOfVoxelsType{ { 1, 1, 1 }, { 0, 1, 1 }, { 2, 1, 1 }, { 1, 0, 1 }, { 1, 2, 1 }, { 1, 1, 0 }, { 1, 1, 2 } };
}

static void AddKind(const UniqueIdUInt32Type KindId, const string& Name, const ListOfVoxelsType& Voxels, const set<UnsignedInt>& Reactions)
{
    ParticleKind Kind(KindId, Name, Name, Name, 0, 0, "c", 0);
    Kind.ListOfVoxels = Voxels;
    UnsignedInt MaxX = 0, MaxY = 0, MaxZ = 0;
    for (const auto& V : Voxels) { MaxX = max<UnsignedInt>(MaxX, V.X); MaxY = max<UnsignedInt>(MaxY, V.Y); MaxZ = max<UnsignedInt>(MaxZ, V.Z); }
    Kind.XSizeDiv2 = static_cast<RealType>(MaxX / 2); Kind.YSizeDiv2 = static_cast<RealType>(MaxY / 2); Kind.ZSizeDiv2 = static_cast<RealType>(MaxZ / 2);
    Kind.AssociatedChemicalReactions = Reactions;
    ParticlesKindsManagerObject.AddParticleKind(Kind);
    ParticlesKindsManagerObject.GetParticleKind(KindId).ListOfVoxels = Voxels;
    ParticlesKindsManagerObject.GetParticleKind(KindId).AssociatedChemicalReactions = Reactions;
    ParticlesKindsManagerObject.GetParticleKind(KindId).XSizeDiv2 = Kind.XSizeDiv2;
    ParticlesKindsManagerObject.GetParticleKind(KindId).YSizeDiv2 = Kind.YSizeDiv2;
    ParticlesKindsManagerObject.GetParticleKind(KindId).ZSizeDiv2 = Kind.ZSizeDiv2;
}

static std::atomic<UnsignedInt> NumberOfCallsOfSpecialFunction{ 0 };

static void PrepareKindsAndReactions()
{
    AddKind(KindA, "A", MakeBox(1, 1, 1), { 101, 105, 106 });
    AddKind(KindB, "B", MakeBox(2, 2, 2), { 101, 108 });
    AddKind(KindC, "C", MakeBox(3, 3, 3), { 102 });
    AddKind(KindD, "D", MakeCross(), { 103, 106, 108 });
    AddKind(KindE, "E", MakeSphere(4), { 104 });
    AddKind(KindF, "F", MakeBox(1, 1, 20), { 107 });
    AddKind(KindG, "G", MakeSphere(17), { 105 });

    using R = ParticleKindForChemicalReaction;
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(101, "A+B->C", "", { R(KindA, 1, "", true), R(KindB, 1, "", true) }, { R(KindC, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(102, "C->A+B", "", { R(KindC, 1, "", true) }, { R(KindA, 1, "", true), R(KindB, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(103, "D+D->E", "", { R(KindD, 2, "", true) }, { R(KindE, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(104, "E->D+D", "", { R(KindE, 1, "", true) }, { R(KindD, 1, "", true), R(KindD, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(105, "G+A->G+B", "", { R(KindG, 1, "", true), R(KindA, 1, "", true) }, { R(KindG, 1, "", true), R(KindB, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(106, "D+A->F", "", { R(KindD, 1, "", true), R(KindA, 1, "", true) }, { R(KindF, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(107, "F->D+A", "", { R(KindF, 1, "", true) }, { R(KindD, 1, "", true), R(KindA, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(108, "B+D->E special", "", { R(KindB, 1, "", true), R(KindD, 1, "", true) }, { R(KindE, 1, "", true) }, [](CellEngineChemicalReactionsInSimulationSpace*, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>&, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>&, const ChemicalReaction&){ NumberOfCallsOfSpecialFunction++; return true; }));
    // reactions only for the mode "fixes" (not associated with kinds, so random reactions never choose them): G does not fit near the border - cancelled reaction
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(109, "A+A->G test of cancelled reaction", "", { R(KindA, 2, "", true) }, { R(KindG, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(110, "A[B]+D->G test of cancelled reaction", "", { R(KindA, 1, "", true, vector<UniqueIdUInt32Type>{ KindB }), R(KindD, 1, "", true) }, { R(KindG, 1, "", true) }, nullptr));

    ChemicalReactionsManagerObject.PreprocessAllChemicalReactions(false);
}

struct TestConfiguration
{
    UnsignedInt SizeOfSpace = 256;
    UnsignedInt ThreadsX = 2, ThreadsY = 2, ThreadsZ = 1;
    UnsignedInt NumberOfWorkers = 0;
    std::uint64_t SeedOfInitialState = 2026;
    std::uint64_t SeedOfSimulation = 12345;
    UnsignedInt NumberOfSteps = 20;
    CellEngineConfigData::TypesOfSimulation TypeOfSimulation = CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion;
    bool NucleicAcidsInSerialPhase = true;
    UnsignedInt NumberOfLinkedPairs = 50;
    UnsignedInt NumberOfLinkedComplexes = 30;   // [VOXEL THREADS DNA 2026-12] NEW: complexes of 3 particles linked with LinkedParticlesPointersList
    bool TreatParticlesAAsNucleotides = false;  // [VOXEL THREADS DNA 2026-12] NEW: particles A count as DNA - nucleotides in nearly every sector, as in the real cell
    double Crowding = 1.0;
    bool KeepParticlesInBlocksBetweenRuns = false;
    UnsignedInt NumberOfRuns = 1;
    UnsignedInt MinimalSizeOfBlock = 0;
    CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles Placement = CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInNewRandomPosition;
};

struct TestResult
{
    std::uint64_t Fingerprint = 0;
    UnsignedInt ConsistencyErrors = 0;
    UnsignedInt NumberOfParticlesBefore = 0, NumberOfParticlesAfter = 0;
    UnsignedInt MassBefore = 0, MassAfter = 0;
    UnsignedInt NumberOfGBefore = 0, NumberOfGAfter = 0;
    UnsignedInt BrokenLinks = 0;
    UnsignedInt ComplexesTornApart = 0;   // [VOXEL THREADS DNA 2026-12] NEW: pairs of linked particles whose distance changed - diffusion must move a complex as one body
    double MeanSquaredDisplacement = 0;
    double SecondsPerStep = 0;
    VoxelSpaceBlocksExecutionStatistics Statistics;
};

static void ConfigureCellEngine(const TestConfiguration& Configuration)
{
    auto& C = CellEngineConfigDataObject;
    C.TypeOfSpace = CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace;
    C.SizeOfSimulationSpaceInEachDimension = Configuration.SizeOfSpace;
    C.DivisionFactorForSimulationSpace = 1;
    C.NumberOfParticlesSectorsInX = C.NumberOfParticlesSectorsInY = C.NumberOfParticlesSectorsInZ = 1;
    C.NumberOfXParallelTasksInSimulation = Configuration.ThreadsX;
    C.NumberOfYParallelTasksInSimulation = Configuration.ThreadsY;
    C.NumberOfZParallelTasksInSimulation = Configuration.ThreadsZ;
    C.SizeOfXInOneParallelTasksInSimulationSpace = Configuration.SizeOfSpace / Configuration.ThreadsX;
    C.SizeOfYInOneParallelTasksInSimulationSpace = Configuration.SizeOfSpace / Configuration.ThreadsY;
    C.SizeOfZInOneParallelTasksInSimulationSpace = Configuration.SizeOfSpace / Configuration.ThreadsZ;
    C.SizeOfXInOneSectorInOneParallelTasksInSimulationSpace = C.SizeOfYInOneSectorInOneParallelTasksInSimulationSpace = C.SizeOfZInOneSectorInOneParallelTasksInSimulationSpace = 32;
    C.TypeOfSimulation = Configuration.TypeOfSimulation;
    C.FullAtomMPIParallelProcessesExecution = false;
    C.NonParallelProcessesExecution = false;
    C.GatherCancelledParticlesIndexes = false;
    // [VOXEL THREADS DNA 2026-12] NEW: with TreatParticlesAAsNucleotides the particles A (about one third of all particles, spread over the whole space) count as DNA,
    // which is the situation of the real cell of JCVI-syn3A, where nucleotides of the chromosome lie in nearly every sector
    C.DNAIdentifier = Configuration.TreatParticlesAAsNucleotides == true ? KindA : 900000;
    C.RNAIdentifier = 900001;
    C.MultiThreaded = false;
    C.TypeOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles = Configuration.Placement;
}

static vector3_Real32 CenterOf(const Particle& P)
{
    return CellEngineVoxelSimulationSpace::GetCenterOfBoundingBoxOfVoxels(P.ListOfVoxels);
}

static void BuildInitialState(const TestConfiguration& Configuration)
{
    ConfigureCellEngine(Configuration);

    CellEngineDataFileObjectPointer.reset();
    auto NewBuilder = make_unique<TestDataBuilderForVoxelSimulationSpace>();
    TestBuilder = NewBuilder.get();
    CellEngineDataFileObjectPointer = std::move(NewBuilder);
    TestBuilder->Start();

    mt19937_64 Generator(Configuration.SeedOfInitialState);
    const UnsignedInt N = Configuration.SizeOfSpace;
    const double Scale = Configuration.Crowding * static_cast<double>(N * N * N) / (256.0 * 256.0 * 256.0);

    const vector<pair<UniqueIdUInt32Type, UnsignedInt>> NumberOfParticlesOfKinds{ { KindG, static_cast<UnsignedInt>(8 * Scale) }, { KindE, static_cast<UnsignedInt>(3000 * Scale) }, { KindF, static_cast<UnsignedInt>(1000 * Scale) }, { KindC, static_cast<UnsignedInt>(15000 * Scale) }, { KindB, static_cast<UnsignedInt>(30000 * Scale) }, { KindD, static_cast<UnsignedInt>(20000 * Scale) }, { KindA, static_cast<UnsignedInt>(60000 * Scale) } };

    UniqueIdUInt64Type NextUniqueId = 1;
    auto& MainParticles = TestBuilder->MainParticles();

    for (const auto& [KindId, NumberOfParticles] : NumberOfParticlesOfKinds)
    {
        const auto& KindVoxels = ParticlesKindsManagerObject.GetParticleKind(KindId).ListOfVoxels;
        UnsignedInt KindMaxX = 0, KindMaxY = 0, KindMaxZ = 0;
        for (const auto& V : KindVoxels) { KindMaxX = max<UnsignedInt>(KindMaxX, V.X); KindMaxY = max<UnsignedInt>(KindMaxY, V.Y); KindMaxZ = max<UnsignedInt>(KindMaxZ, V.Z); }

        UnsignedInt Placed = 0, Tries = 0;
        while (Placed < NumberOfParticles && Tries < NumberOfParticles * 50)
        {
            Tries++;
            const UnsignedInt X0 = uniform_int_distribution<UnsignedInt>(0, N - 1 - KindMaxX)(Generator);
            const UnsignedInt Y0 = uniform_int_distribution<UnsignedInt>(0, N - 1 - KindMaxY)(Generator);
            const UnsignedInt Z0 = uniform_int_distribution<UnsignedInt>(0, N - 1 - KindMaxZ)(Generator);

            bool Free = true;
            for (const auto& V : KindVoxels)
                if (Space().GetSpaceVoxelForOuterClass(X0 + V.X, Y0 + V.Y, Z0 + V.Z) != 0)
                {
                    Free = false;
                    break;
                }
            if (Free == false)
                continue;

            Particle NewParticle(NextUniqueId, KindId, 1, -1, 1, 0, vector3_16{ 1, 1, 1 });
            for (const auto& V : KindVoxels)
                NewParticle.ListOfVoxels.push_back(vector3_16{ static_cast<PositionUInt16Type>(X0 + V.X), static_cast<PositionUInt16Type>(Y0 + V.Y), static_cast<PositionUInt16Type>(Z0 + V.Z) });
            NewParticle.Center = CenterOf(NewParticle);
            Space().SetAllVoxelsInListOfVoxelsToValueForOuterClass(NewParticle.ListOfVoxels, NextUniqueId);
            MainParticles.Particles.emplace(NextUniqueId, std::move(NewParticle));
            NextUniqueId++;
            Placed++;
        }
    }
    MainParticles.ParticleUniqueIdGenerator.SetLastCounterValue(NextUniqueId);

    // pairs of linked particles A (Prev / Next) - they test that particles are never copied and that linked particles react only in the serial phase
    vector<UniqueIdUInt64Type> ParticlesA;
    for (const auto& [Id, P] : MainParticles.Particles)
        if (P.ParticleKindId == KindA)
            ParticlesA.push_back(Id);
    ranges::sort(ParticlesA);
    for (UnsignedInt PairIndex = 0; PairIndex < Configuration.NumberOfLinkedPairs && 2 * PairIndex + 1 < ParticlesA.size(); PairIndex++)
    {
        Particle& P1 = MainParticles.Particles[ParticlesA[2 * PairIndex]];
        Particle& P2 = MainParticles.Particles[ParticlesA[2 * PairIndex + 1]];
        P1.Next = &P2;
        P2.Prev = &P1;
    }

    // [VOXEL THREADS DNA 2026-12] NEW: complexes of 3 particles linked with LinkedParticlesPointersList in both directions (as a protein - RNA complex) -
    // they test that diffusion moves a whole complex as one body and never tears it apart. A real complex is a body, so its particles must lie NEAR EACH OTHER:
    // they are taken from the same small cell of the space (particles far from each other would be a complex larger than any exclusive region and would never move).
    std::map<std::tuple<UnsignedInt, UnsignedInt, UnsignedInt>, vector<UniqueIdUInt64Type>> ParticlesAInCellsOfSpace;
    for (const auto ParticleUniqueId : ParticlesA)
    {
        const auto& ParticleObject = MainParticles.Particles[ParticleUniqueId];
        ParticlesAInCellsOfSpace[{ static_cast<UnsignedInt>(ParticleObject.Center.X) / 8, static_cast<UnsignedInt>(ParticleObject.Center.Y) / 8, static_cast<UnsignedInt>(ParticleObject.Center.Z) / 8 }].push_back(ParticleUniqueId);
    }

    UnsignedInt NumberOfCreatedComplexes = 0;
    for (const auto& ParticlesInOneCellOfSpace : ParticlesAInCellsOfSpace | views::values)
    {
        if (NumberOfCreatedComplexes >= Configuration.NumberOfLinkedComplexes || ParticlesInOneCellOfSpace.size() < 3)
            continue;

        Particle& P1 = MainParticles.Particles[ParticlesInOneCellOfSpace[0]];
        Particle& P2 = MainParticles.Particles[ParticlesInOneCellOfSpace[1]];
        Particle& P3 = MainParticles.Particles[ParticlesInOneCellOfSpace[2]];
        if (P1.Prev != nullptr || P1.Next != nullptr || P2.Prev != nullptr || P2.Next != nullptr || P3.Prev != nullptr || P3.Next != nullptr)
            continue;

        P1.AddNewLinkToParticle(&P2);
        P2.AddNewLinkToParticle(&P1);
        P2.AddNewLinkToParticle(&P3);
        P3.AddNewLinkToParticle(&P2);
        NumberOfCreatedComplexes++;
    }
}

// particle of a kind with its corner at (X0, Y0, Z0) put directly into the main container and the voxel space (mode "fixes")
static Particle& AddParticleForTest(const UniqueIdUInt64Type ParticleUniqueId, const UniqueIdUInt32Type KindId, const UnsignedInt X0, const UnsignedInt Y0, const UnsignedInt Z0)
{
    Particle NewParticle(ParticleUniqueId, KindId, 1, -1, 1, 0, vector3_16{ 1, 1, 1 });
    for (const auto& V : ParticlesKindsManagerObject.GetParticleKind(KindId).ListOfVoxels)
        NewParticle.ListOfVoxels.push_back(vector3_16{ static_cast<PositionUInt16Type>(X0 + V.X), static_cast<PositionUInt16Type>(Y0 + V.Y), static_cast<PositionUInt16Type>(Z0 + V.Z) });
    NewParticle.Center = CenterOf(NewParticle);
    Space().SetAllVoxelsInListOfVoxelsToValueForOuterClass(NewParticle.ListOfVoxels, ParticleUniqueId);
    auto& MainParticles = TestBuilder->MainParticles();
    MainParticles.ParticleUniqueIdGenerator.SetLastCounterValue(std::max<UnsignedInt>(ParticleUniqueId + 1, 1000));
    return MainParticles.Particles.emplace(ParticleUniqueId, std::move(NewParticle)).first->second;
}

static UnsignedInt NumberOfParticlesOfKind(const UniqueIdUInt32Type KindId)
{
    return static_cast<UnsignedInt>(ranges::count_if(TestBuilder->MainParticles().Particles, [KindId](const auto& IdAndParticle){ return IdAndParticle.second.ParticleKindId == KindId; }));
}

// counters of particle kinds found in proximity are protected - a pointer to member formed in a derived class gives legal access
struct AccessToParticlesFoundInProximity : CellEngineChemicalReactionsInBasicSimulationSpace
{
    static auto PointerToMember() { return &AccessToParticlesFoundInProximity::LocalThreadParticlesInProximityObject; }
};
static UnsignedInt NumberOfFoundParticlesOfKind(const UniqueIdUInt32Type KindId)
{
    CellEngineChemicalReactionsInBasicSimulationSpace& BaseObject = Space();
    const auto& ParticlesKindsFound = (BaseObject.*AccessToParticlesFoundInProximity::PointerToMember()).ParticlesKindsFoundInProximity;
    const auto Iterator = ParticlesKindsFound.find(KindId);
    return Iterator == ParticlesKindsFound.end() ? 0 : Iterator->second;
}

static UnsignedInt CountBrokenLinks()
{
    UnsignedInt Broken = 0;
    auto& MainParticles = TestBuilder->MainParticles().Particles;
    for (auto& [Id, P] : MainParticles)
    {
        if (P.Next != nullptr)
        {
            const auto It = MainParticles.find(P.Next->ParticleUniqueId);
            if (It == MainParticles.end() || &It->second != P.Next || P.Next->Prev != &P)
            {
                Broken++;
                if (getenv("PRINT_BROKEN_LINKS") != nullptr)
                    cout << "BROKEN LINK: particle " << Id << " kind " << P.ParticleKindId << " Next -> " << P.Next << " found = " << (It != MainParticles.end()) << " same address = " << (It != MainParticles.end() && &It->second == P.Next) << " back link = " << (It != MainParticles.end() && It->second.Prev == &P) << endl;
            }
        }
        if (P.Prev != nullptr)
        {
            const auto It = MainParticles.find(P.Prev->ParticleUniqueId);
            if (It == MainParticles.end() || &It->second != P.Prev || P.Prev->Next != &P)
            {
                Broken++;
                if (getenv("PRINT_BROKEN_LINKS") != nullptr)
                    cout << "BROKEN LINK: particle " << Id << " kind " << P.ParticleKindId << " Prev -> " << P.Prev << " found = " << (It != MainParticles.end()) << " same address = " << (It != MainParticles.end() && &It->second == P.Prev) << " back link = " << (It != MainParticles.end() && It->second.Next == &P) << endl;
            }
        }
    }
    return Broken;
}

static void CountMass(UnsignedInt& NumberOfParticles, UnsignedInt& Mass, UnsignedInt& NumberOfG)
{
    NumberOfParticles = Mass = NumberOfG = 0;
    for (const auto& [Id, P] : TestBuilder->MainParticles().Particles)
    {
        NumberOfParticles++;
        Mass += MassOfKind.at(P.ParticleKindId);
        if (P.ParticleKindId == KindG)
            NumberOfG++;
    }
}

static TestResult RunTest(const string& Name, const TestConfiguration& Configuration)
{
    TestResult Result;

    BuildInitialState(Configuration);

    CountMass(Result.NumberOfParticlesBefore, Result.MassBefore, Result.NumberOfGBefore);

    map<UniqueIdUInt64Type, vector3_Real32> InitialCenters;
    for (const auto& [Id, P] : TestBuilder->MainParticles().Particles)
        InitialCenters[Id] = CenterOf(P);

    auto& Options = Space().VoxelSpaceBlocksOptions;
    Options.NumberOfWorkerThreads = Configuration.NumberOfWorkers;
    Options.Seed = Configuration.SeedOfSimulation;
    Options.NucleicAcidsAndLinkedParticlesReactionsInSerialPhase = Configuration.NucleicAcidsInSerialPhase;
    Options.PrintStatistics = false;
    Options.MinimalSizeOfBlock = Configuration.MinimalSizeOfBlock;
    Options.GatherParticlesToMainContainerAfterExecution = !Configuration.KeepParticlesInBlocksBetweenRuns;

    NumberOfCallsOfSpecialFunction = 0;

    const auto StartTime = chrono::steady_clock::now();
    double SimulationSeconds = 0;
    VoxelSpaceBlocksExecutionStatistics Sum{};
    for (UnsignedInt RunIndex = 0; RunIndex < Configuration.NumberOfRuns; RunIndex++)
    {
        if (RunIndex + 1 == Configuration.NumberOfRuns)
            Options.GatherParticlesToMainContainerAfterExecution = true;
        Space().GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(Configuration.NumberOfSteps);
        const auto& S = Space().GetStatisticsOfLastExecutionInVoxelSpaceBlocks();
        SimulationSeconds += S.TimeOfSimulationInSeconds;
        if (RunIndex == 0)
            Sum = S;
        else
        {
            Sum.DiffusionMovesTried += S.DiffusionMovesTried; Sum.DiffusionMovesDone += S.DiffusionMovesDone;
            Sum.ReactionSectorsTried += S.ReactionSectorsTried; Sum.ReactionsExecuted += S.ReactionsExecuted;
            Sum.ReactionsDeferredToSuperBlocks += S.ReactionsDeferredToSuperBlocks; Sum.ReactionsDeferredToSerialPhase += S.ReactionsDeferredToSerialPhase;
            Sum.DiffusionDeferredToSuperBlocks += S.DiffusionDeferredToSuperBlocks; Sum.DiffusionDeferredToSerialPhase += S.DiffusionDeferredToSerialPhase;
            Sum.MigratedParticles += S.MigratedParticles; Sum.FarMigratedParticles += S.FarMigratedParticles; Sum.ErrorsCounter += S.ErrorsCounter;
            Sum.ParticlesNotFoundByUniqueId += S.ParticlesNotFoundByUniqueId; Sum.WritesOutsideExclusiveRegion += S.WritesOutsideExclusiveRegion;
            Sum.StepsWithSuperBlocksPhases += S.StepsWithSuperBlocksPhases; Sum.TimeOfSerialPhasesInSeconds += S.TimeOfSerialPhasesInSeconds;
            Sum.TimeOfSendingParticlesInSeconds += S.TimeOfSendingParticlesInSeconds; Sum.TimeOfGatheringParticlesInSeconds += S.TimeOfGatheringParticlesInSeconds;
        }
    }
    (void)StartTime;
    Result.Statistics = Sum;
    Result.SecondsPerStep = SimulationSeconds / static_cast<double>(Configuration.NumberOfSteps * Configuration.NumberOfRuns);

    Result.ConsistencyErrors = Space().CheckConsistencyOfVoxelSpaceAndParticles(true);
    Result.Fingerprint = Space().ComputeFingerprintOfVoxelSpaceAndParticles();
    CountMass(Result.NumberOfParticlesAfter, Result.MassAfter, Result.NumberOfGAfter);
    Result.BrokenLinks = CountBrokenLinks();

    double SumOfSquares = 0;
    UnsignedInt Counted = 0;
    for (const auto& [Id, P] : TestBuilder->MainParticles().Particles)
        if (const auto It = InitialCenters.find(Id); It != InitialCenters.end())
        {
            const auto Now = CenterOf(P);
            SumOfSquares += pow(Now.X - It->second.X, 2) + pow(Now.Y - It->second.Y, 2) + pow(Now.Z - It->second.Z, 2);
            Counted++;
        }
    Result.MeanSquaredDisplacement = Counted > 0 ? SumOfSquares / static_cast<double>(Counted) : 0;

    // [VOXEL THREADS DNA 2026-12] NEW: every pair of linked particles must keep exactly the same vector between their centers - a complex moves as one body
    for (const auto& [Id, P] : TestBuilder->MainParticles().Particles)
        for (const Particle* PartnerOfParticle : P.LinkedParticlesPointersList)
            if (PartnerOfParticle != nullptr)
                if (const auto ItOfParticle = InitialCenters.find(Id), ItOfPartner = InitialCenters.find(PartnerOfParticle->ParticleUniqueId); ItOfParticle != InitialCenters.end() && ItOfPartner != InitialCenters.end())
                {
                    const auto CenterOfParticleNow = CenterOf(P), CenterOfPartnerNow = CenterOf(*PartnerOfParticle);
                    if (fabs((CenterOfParticleNow.X - CenterOfPartnerNow.X) - (ItOfParticle->second.X - ItOfPartner->second.X)) > 0.001 || fabs((CenterOfParticleNow.Y - CenterOfPartnerNow.Y) - (ItOfParticle->second.Y - ItOfPartner->second.Y)) > 0.001 || fabs((CenterOfParticleNow.Z - CenterOfPartnerNow.Z) - (ItOfParticle->second.Z - ItOfPartner->second.Z)) > 0.001)
                        Result.ComplexesTornApart++;
                }

    const auto& S = Result.Statistics;
    cout << "TEST " << left << setw(46) << Name << right
         << " workers=" << S.NumberOfWorkerThreads << " blocks=" << S.NumberOfBlocks << " superblock=" << S.BlocksInSuperBlockInEachDimension << "^3"
         << " particles " << Result.NumberOfParticlesBefore << "->" << Result.NumberOfParticlesAfter
         << " mass " << Result.MassBefore << "->" << Result.MassAfter
         << " G " << Result.NumberOfGBefore << "->" << Result.NumberOfGAfter
         << " | moves " << S.DiffusionMovesDone << "/" << S.DiffusionMovesTried
         << " reactions " << S.ReactionsExecuted << "/" << S.ReactionSectorsTried
         << " deferred R(super/serial)=" << S.ReactionsDeferredToSuperBlocks << "/" << S.ReactionsDeferredToSerialPhase
         << " D(super/serial)=" << S.DiffusionDeferredToSuperBlocks << "/" << S.DiffusionDeferredToSerialPhase
         << " special=" << NumberOfCallsOfSpecialFunction.load()
         << " migrated=" << S.MigratedParticles << " far=" << S.FarMigratedParticles
         << " | errors=" << S.ErrorsCounter << " consistency=" << Result.ConsistencyErrors << " brokenlinks=" << Result.BrokenLinks
         << " | MSD=" << fixed << setprecision(2) << Result.MeanSquaredDisplacement
         << " ms/step=" << setprecision(1) << Result.SecondsPerStep * 1000.0 << " (serial " << S.TimeOfSerialPhasesInSeconds * 1000.0 << " ms)"
         << " fingerprint=" << hex << Result.Fingerprint << dec << endl;

    return Result;
}


// Draws ImGui draw data into an image without OpenGL (triangles with texture of font, clip rectangles, alpha blending as in the OpenGL3 backend)
// and saves it as PPM - used to look at the menu in the headless test.
static void SaveImGuiDrawDataToPPM(const string& FileName, const unsigned char* FontPixels, const int FontWidth, const int FontHeight)
{
    const ImDrawData* DrawData = ImGui::GetDrawData();
    const int Width = static_cast<int>(DrawData->DisplaySize.x), Height = static_cast<int>(DrawData->DisplaySize.y);
    vector<float> Image(static_cast<size_t>(Width) * Height * 3);
    for (size_t Index = 0; Index < Image.size(); Index += 3)
    {
        Image[Index] = 0.45f; Image[Index + 1] = 0.55f; Image[Index + 2] = 0.60f;
    }

    for (int ListIndex = 0; ListIndex < DrawData->CmdListsCount; ListIndex++)
    {
        const ImDrawList* DrawList = DrawData->CmdLists[ListIndex];
        for (const ImDrawCmd& Command : DrawList->CmdBuffer)
        {
            if (Command.UserCallback != nullptr)
                continue;
            const float ClipX1 = std::max(0.0f, Command.ClipRect.x - DrawData->DisplayPos.x), ClipY1 = std::max(0.0f, Command.ClipRect.y - DrawData->DisplayPos.y);
            const float ClipX2 = std::min(static_cast<float>(Width), Command.ClipRect.z - DrawData->DisplayPos.x), ClipY2 = std::min(static_cast<float>(Height), Command.ClipRect.w - DrawData->DisplayPos.y);
            for (unsigned int Element = 0; Element + 2 < Command.ElemCount; Element += 3)
            {
                const ImDrawVert* V[3];
                for (int K = 0; K < 3; K++)
                    V[K] = &DrawList->VtxBuffer[Command.VtxOffset + DrawList->IdxBuffer[Command.IdxOffset + Element + K]];
                const auto Edge = [](const ImVec2& A, const ImVec2& B, const float PX, const float PY){ return (B.x - A.x) * (PY - A.y) - (B.y - A.y) * (PX - A.x); };
                const float Area = Edge(V[0]->pos, V[1]->pos, V[2]->pos.x, V[2]->pos.y);
                if (std::fabs(Area) < 1e-8f)
                    continue;
                const int X1 = std::max(static_cast<int>(std::floor(std::min({ V[0]->pos.x, V[1]->pos.x, V[2]->pos.x }) - DrawData->DisplayPos.x)), static_cast<int>(ClipX1));
                const int Y1 = std::max(static_cast<int>(std::floor(std::min({ V[0]->pos.y, V[1]->pos.y, V[2]->pos.y }) - DrawData->DisplayPos.y)), static_cast<int>(ClipY1));
                const int X2 = std::min(static_cast<int>(std::ceil(std::max({ V[0]->pos.x, V[1]->pos.x, V[2]->pos.x }) - DrawData->DisplayPos.x)), static_cast<int>(std::ceil(ClipX2)));
                const int Y2 = std::min(static_cast<int>(std::ceil(std::max({ V[0]->pos.y, V[1]->pos.y, V[2]->pos.y }) - DrawData->DisplayPos.y)), static_cast<int>(std::ceil(ClipY2)));
                for (int Y = Y1; Y < Y2; Y++)
                    for (int X = X1; X < X2; X++)
                    {
                        const float PX = static_cast<float>(X) + 0.5f + DrawData->DisplayPos.x, PY = static_cast<float>(Y) + 0.5f + DrawData->DisplayPos.y;
                        const float W0 = Edge(V[1]->pos, V[2]->pos, PX, PY) / Area, W1 = Edge(V[2]->pos, V[0]->pos, PX, PY) / Area, W2 = Edge(V[0]->pos, V[1]->pos, PX, PY) / Area;
                        if (W0 < -1e-5f || W1 < -1e-5f || W2 < -1e-5f)
                            continue;
                        const float U = W0 * V[0]->uv.x + W1 * V[1]->uv.x + W2 * V[2]->uv.x, Vt = W0 * V[0]->uv.y + W1 * V[1]->uv.y + W2 * V[2]->uv.y;
                        const int TX = std::clamp(static_cast<int>(U * FontWidth), 0, FontWidth - 1), TY = std::clamp(static_cast<int>(Vt * FontHeight), 0, FontHeight - 1);
                        const unsigned char* Texel = &FontPixels[(static_cast<size_t>(TY) * FontWidth + TX) * 4];
                        float Color[4];
                        for (int Channel = 0; Channel < 4; Channel++)
                            Color[Channel] = (W0 * ((V[0]->col >> (8 * Channel)) & 0xFF) + W1 * ((V[1]->col >> (8 * Channel)) & 0xFF) + W2 * ((V[2]->col >> (8 * Channel)) & 0xFF)) / 255.0f * (Texel[Channel] / 255.0f);
                        float* Pixel = &Image[(static_cast<size_t>(Y) * Width + X) * 3];
                        for (int Channel = 0; Channel < 3; Channel++)
                            Pixel[Channel] = Color[Channel] * Color[3] + Pixel[Channel] * (1.0f - Color[3]);
                    }
            }
        }
    }

    ofstream File(FileName, ios::binary);
    File << "P6\n" << Width << " " << Height << "\n255\n";
    for (const float Value : Image)
        File.put(static_cast<char>(std::clamp(static_cast<int>(Value * 255.0f + 0.5f), 0, 255)));
}

int main(const int argc, const char** argv)
{
    CellEngineConfigDataObject.PrintLogToConsole = true;
    CellEngineConfigDataObject.PrintLogToFiles = false;
    CellEngineImGuiMenu::InitializeLoggerManagerParameters();
    CellEngineUseful::SwitchOffLogs();

    const string Mode = argc > 1 ? argv[1] : "all";

    TestConfiguration Base;

    // kinds use config of voxel space (sorting products by size) - configure before preparing reactions
    ConfigureCellEngine(Base);
    PrepareKindsAndReactions();

    bool AllPassed = true;
    const auto Check = [&AllPassed](const bool Condition, const string& Text)
    {
        cout << (Condition ? "  PASS: " : "  FAIL: ") << Text << endl;
        if (Condition == false)
            AllPassed = false;
    };

    if (Mode == "all" || Mode == "diffusion")
    {
        TestConfiguration Configuration = Base;
        Configuration.TypeOfSimulation = CellEngineConfigData::TypesOfSimulation::OnlyDiffusion;
        Configuration.NumberOfSteps = 30;
        const auto R = RunTest("diffusion only, 4 workers", Configuration);
        Check(R.ConsistencyErrors == 0 && R.Statistics.ErrorsCounter == 0, "voxels and particles consistent");
        Check(R.NumberOfParticlesBefore == R.NumberOfParticlesAfter, "number of particles conserved");
        Check(R.BrokenLinks == 0, "pointers Prev/Next valid - particles never copied");
        Check(R.MeanSquaredDisplacement > 5.0, "particles move (MSD > 5 voxels^2 after 30 steps)");
        Check(R.Statistics.DiffusionDeferredToSuperBlocks > 0, "big particles (G, extent 35) diffuse in super blocks phases");
        Check(R.ComplexesTornApart == 0, "COMPLEXES OF LINKED PARTICLES MOVE AS ONE BODY (no complex torn apart by diffusion)");
        Check(R.Statistics.ParticlesNotFoundByUniqueId == 0 && R.Statistics.WritesOutsideExclusiveRegion == 0, "no lookup miss and no write refused outside the exclusive region");
    }

    if (Mode == "all" || Mode == "reactions")
    {
        TestConfiguration Configuration = Base;
        Configuration.NumberOfSteps = 30;
        const auto R = RunTest("reactions + diffusion, 4 workers", Configuration);
        Check(R.ConsistencyErrors == 0 && R.Statistics.ErrorsCounter == 0, "voxels and particles consistent (no ghost voxels)");
        Check(R.MassBefore == R.MassAfter, "mass conserved by all reactions");
        Check(R.NumberOfGBefore == R.NumberOfGAfter, "number of big particles G conserved (G + A -> G + B)");
        Check(R.BrokenLinks == 0, "pointers Prev/Next valid");
        Check(R.Statistics.ReactionsExecuted > 1000, "many reactions executed");
        Check(R.Statistics.ReactionsDeferredToSuperBlocks > 0, "reactions with big products / big reactants deferred to super blocks");
        Check(R.Statistics.ReactionsDeferredToSerialPhase > 0 && NumberOfCallsOfSpecialFunction > 0, "special / linked reactions executed in serial phase");
    }

    if (Mode == "all" || Mode == "determinism")
    {
        vector<std::uint64_t> Fingerprints;
        for (const UnsignedInt Workers : { 1, 2, 3, 4 })
        {
            TestConfiguration Configuration = Base;
            Configuration.NumberOfWorkers = Workers;
            Configuration.NumberOfSteps = 15;
            const auto R = RunTest("determinism, workers = " + to_string(Workers), Configuration);
            Check(R.ConsistencyErrors == 0 && R.MassBefore == R.MassAfter, "consistent and mass conserved");
            Fingerprints.push_back(R.Fingerprint);
        }
        Check(ranges::all_of(Fingerprints, [&Fingerprints](const std::uint64_t F){ return F == Fingerprints.front(); }), "IDENTICAL RESULT FOR 1, 2, 3 AND 4 THREADS");

        TestConfiguration Configuration = Base;
        Configuration.NumberOfWorkers = 2;
        Configuration.NumberOfSteps = 5;
        Configuration.NumberOfRuns = 3;
        Configuration.KeepParticlesInBlocksBetweenRuns = true;
        const auto RA = RunTest("3 runs x 5 steps, particles kept in blocks", Configuration);
        Configuration.NumberOfSteps = 15;
        Configuration.NumberOfRuns = 1;
        Configuration.KeepParticlesInBlocksBetweenRuns = false;
        const auto RB = RunTest("1 run x 15 steps", Configuration);
        Check(RA.Fingerprint == RB.Fingerprint && RA.Fingerprint == Fingerprints.front(), "3 runs of 5 steps == 1 run of 15 steps (state between runs is continued exactly)");
    }

    if (Mode == "all" || Mode == "nucleic")
    {
        TestConfiguration Configuration = Base;
        Configuration.NucleicAcidsInSerialPhase = false;
        Configuration.NumberOfSteps = 15;
        const auto R = RunTest("special reactions classified by the function (option false)", Configuration);
        Check(R.ConsistencyErrors == 0 && R.MassBefore == R.MassAfter && R.BrokenLinks == 0, "consistent, mass conserved, links valid");
        // [VOXEL THREADS DNA 2026-12] the rule of the sector is gone - a sector is not sent to the serial phase any more only because it holds a nucleic acid or a linked particle.
        // Only the reaction decides, and the special function of this test is a lambda, which the classification does not know, so it goes to the serial phase (safe side).
        Check(R.Statistics.ReactionsDeferredToSerialPhase > 0 && NumberOfCallsOfSpecialFunction > 0, "special function unknown to the classification goes to the serial phase");
        Check(R.Statistics.ParticlesNotFoundByUniqueId == 0, "no unique id asked for in a block which does not hold it");

        Configuration.NucleicAcidsInSerialPhase = true;
        const auto ROld = RunTest("old conservative rule of the sectors (option true)", Configuration);
        Check(R.Statistics.ReactionsDeferredToSerialPhase < ROld.Statistics.ReactionsDeferredToSerialPhase, "FEWER SECTORS IN THE SERIAL PHASE THAN WITH THE OLD RULE");
        Check(R.Statistics.ReactionsExecuted >= ROld.Statistics.ReactionsExecuted, "not fewer reactions executed than with the old rule");
    }

    // [VOXEL THREADS DNA 2026-12] NEW: THE SITUATION OF THE REAL CELL - nucleotides of DNA in nearly every sector. The old rule sent every such sector to the serial phase,
    // the new rule lets the reactions of these sectors be executed in the parallel phases of the blocks.
    if (Mode == "all" || Mode == "dnacell")
    {
        TestConfiguration Configuration = Base;
        Configuration.NumberOfSteps = 10;
        Configuration.TreatParticlesAAsNucleotides = true;

        Configuration.NucleicAcidsInSerialPhase = true;
        const auto ROld = RunTest("DNA in nearly every sector, OLD rule of sectors", Configuration);
        Configuration.NucleicAcidsInSerialPhase = false;
        const auto RNew = RunTest("DNA in nearly every sector, NEW rule of reactions", Configuration);

        Check(RNew.ConsistencyErrors == 0 && RNew.MassBefore == RNew.MassAfter && RNew.BrokenLinks == 0 && RNew.Statistics.ErrorsCounter == 0, "consistent, mass conserved, links valid");
        Check(RNew.Statistics.ParticlesNotFoundByUniqueId == 0, "no unique id asked for in a block which does not hold it");
        Check(RNew.Statistics.ReactionsDeferredToSerialPhase * 4 < ROld.Statistics.ReactionsDeferredToSerialPhase, "FOUR TIMES FEWER SECTORS IN THE SERIAL PHASE THAN WITH THE OLD RULE");
        Check(RNew.Statistics.TimeOfSerialPhasesInSeconds < ROld.Statistics.TimeOfSerialPhasesInSeconds, "TIME OF THE SERIAL PHASES SHORTER THAN WITH THE OLD RULE");
        // the reactions drawn in the sectors are not the same ones (a sector of the blocks level draws with the seed of its level), so the numbers differ by a few percent
        Check(RNew.Statistics.ReactionsExecuted * 10 > ROld.Statistics.ReactionsExecuted * 9, "as many reactions executed as with the old rule (same physics, different draws)");
    }

    // [VOXEL THREADS DNA 2026-12] NEW: unit tests of the classification of the special reaction functions of DNA and RNA, and of the back pointer of a docked particle
    if (Mode == "all" || Mode == "dna")
    {
        const auto LevelOfSpecialReactionFunction = [](auto SpecialReactionFunctionOfReaction)
        {
            return static_cast<UnsignedInt>(CellEngineSimulationParallelTasksExecutionManager::GetRequiredLevelOfSpecialReactionFunctionForVoxelSpaceBlocks(ChemicalReaction(1, "test of classification", "", {}, {}, SpecialReactionFunctionOfReaction, "")));
        };

        Check(LevelOfSpecialReactionFunction(nullptr) == VoxelSpaceBlocksLevelOfBlocks, "reaction without a special function stays in the blocks level");
        Check(LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::PolymeraseRNATranscriptionContinueEndedByHairpinSpecialReactionFunction) == VoxelSpaceBlocksLevelOfBlocks && LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::PolymeraseRNATranscriptionContinueEndedByCodonStopSpecialReactionFunction) == VoxelSpaceBlocksLevelOfBlocks && LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::RibosomeTranslationContinueSpecialReactionFunction) == VoxelSpaceBlocksLevelOfBlocks, "TRANSCRIPTION AND TRANSLATION STEP BY STEP IN THE BLOCKS LEVEL (fully parallel)");
        Check(LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::PolymeraseRNATranscriptionStartSpecialReactionFunction) == VoxelSpaceBlocksLevelOfSuperBlocks && LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::PolymeraseRNATranscriptionFullStartSpecialReactionFunction) == VoxelSpaceBlocksLevelOfSuperBlocks && LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::RibosomeTranslationStartSpecialReactionFunction) == VoxelSpaceBlocksLevelOfSuperBlocks, "DOCKING TO DNA OR RNA IN THE SUPER BLOCKS LEVEL (parallel, 8 colors of super blocks)");
        Check(LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::CutDNASingleStrandInChosenPlaceSpecialReactionFunction) == VoxelSpaceBlocksLevelOfSerialPhase && LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::CutDNABothStrandsInChosenPlaceSpecialReactionFunction) == VoxelSpaceBlocksLevelOfSerialPhase && LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::LinkDNAInChosenPlaceSpecialReactionFunction) == VoxelSpaceBlocksLevelOfSerialPhase && LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::LinkDNALigaseInChosenPlaceSpecialReactionFunction) == VoxelSpaceBlocksLevelOfSerialPhase && LevelOfSpecialReactionFunction(&CellEngineChemicalReactionsInSimulationSpace::CutDNASingleStrandCrisperInChosenPlaceSpecialReactionFunction) == VoxelSpaceBlocksLevelOfSerialPhase, "CUTTING AND LINKING OF STRANDS IN THE SERIAL PHASE (Prev and Next are changed)");
        Check(LevelOfSpecialReactionFunction([](CellEngineChemicalReactionsInSimulationSpace*, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>&, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>&, const ChemicalReaction&){ return true; }) == VoxelSpaceBlocksLevelOfSerialPhase, "special function unknown to the classification goes to the serial phase (safe side)");

        #ifdef BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA
        Particle NucleotideForTestOfBackPointer(1001, 1, 1, -1, 1, 0, vector3_16{ 1, 1, 1 });
        Particle ProteinForTestOfBackPointer(1002, 1, 1, -1, 1, 0, vector3_16{ 1, 1, 1 });
        Check(NucleotideForTestOfBackPointer.GetParticleDockedToThisParticle() == nullptr, "no particle docked to a new nucleotide");
        ProteinForTestOfBackPointer.AddNewLinkToParticle(&NucleotideForTestOfBackPointer);
        Check(NucleotideForTestOfBackPointer.GetParticleDockedToThisParticle() == &ProteinForTestOfBackPointer && NucleotideForTestOfBackPointer.IsAnyParticleDockedToThisParticle() == true, "BACK POINTER OF THE NUCLEOTIDE POINTS AT THE DOCKED PARTICLE");
        ProteinForTestOfBackPointer.RemoveLastLinkToParticle();
        Check(NucleotideForTestOfBackPointer.GetParticleDockedToThisParticle() == nullptr, "back pointer is cleared when the link is removed");
        #endif
    }

    if (Mode == "all" || Mode == "speed")
    {
        for (const UnsignedInt Workers : { 1, 2 })
        {
            TestConfiguration Configuration = Base;
            Configuration.NumberOfWorkers = Workers;
            Configuration.NumberOfSteps = 20;
            Configuration.NumberOfLinkedPairs = 0;
            RunTest("speed, 256^3, workers = " + to_string(Workers), Configuration);
        }
    }

    if (Mode == "all" || Mode == "block64" || Mode == "odd" || Mode == "determined")
    {
        for (const auto& [Name, Size, Block, Placement] : vector<tuple<string, UnsignedInt, UnsignedInt, CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles>>{
                { "block64", 256, 64, CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInNewRandomPosition },
                { "odd", 200, 0, CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInNewRandomPosition },
                { "determined", 256, 0, CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInPositionDeterminedFromPositionOfFormerReactantParticle } })
        {
            if (Mode != "all" && Mode != Name)
                continue;
            vector<std::uint64_t> Fingerprints;
            for (const UnsignedInt Workers : { 1, 4 })
            {
                TestConfiguration Configuration = Base;
                Configuration.SizeOfSpace = Size;
                Configuration.MinimalSizeOfBlock = Block;
                Configuration.Placement = Placement;
                Configuration.NumberOfWorkers = Workers;
                Configuration.NumberOfSteps = 15;
                // "determined": reactions are cancelled often (product at the center of a reactant), with linked pairs of particles - after the fix
                // of ERROR 4 OF 5 links must stay valid; reactions C -> A + B etc. have more products than reactants (fix of ERROR 3 OF 5)
                const auto R = RunTest(Name + ", workers = " + to_string(Workers), Configuration);
                Check(R.ConsistencyErrors == 0 && R.Statistics.ErrorsCounter == 0 && R.MassBefore == R.MassAfter && R.BrokenLinks == 0, Name + ": consistent, mass conserved, links valid");
                Fingerprints.push_back(R.Fingerprint);
            }
            Check(Fingerprints[0] == Fingerprints[1], Name + ": identical result for 1 and 4 threads");
        }
    }

    if (Mode == "all" || Mode == "fixes")
    {
        // unit tests of the fixes of the 5 errors of the former code, on the main object (one thread), space 64^3 without random particles
        TestConfiguration Configuration = Base;
        Configuration.SizeOfSpace = 64;
        Configuration.Crowding = 0;
        Configuration.NumberOfLinkedPairs = 0;
        Configuration.Placement = CellEngineConfigData::TypesOfReactionsDeterminedByFindingNewPositionForPlacingNewParticles::NewParticlePlacedInPositionDeterminedFromPositionOfFormerReactantParticle;
        const auto Particles = []() -> auto& { return TestBuilder->MainParticles().Particles; };
        const auto TimeOfCancelledReactions = [](){ return CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForMakingCancelledChemicalReactions; };

        // ERROR 1 OF 5: one A and one B in the searched space - every particle counted once (was twice with UpdateNucleotides == true)
        BuildInitialState(Configuration);
        AddParticleForTest(1, KindA, 1, 1, 1);
        AddParticleForTest(2, KindB, 3, 1, 1);
        Space().GenerateOneChosenReactionForSelectedSpace(0, 0, 0, 0, 6, 6, 6);
        Check(NumberOfFoundParticlesOfKind(KindA) == 1 && NumberOfFoundParticlesOfKind(KindB) == 1, "ERROR 1 OF 5: every found particle counted once (1 A, 1 B found)");

        // ERROR 2 OF 5: searched space 4 x 4 x 8 - a particle at Z = 6 is found only when the size in Z is SizeZ (was SizeY = 4)
        BuildInitialState(Configuration);
        AddParticleForTest(1, KindA, 1, 1, 6);
        Space().GenerateOneChosenReactionForSelectedSpace(0, 0, 0, 0, 4, 4, 8);
        Check(NumberOfFoundParticlesOfKind(KindA) == 1, "ERROR 2 OF 5: size in Z of the searched space is SizeZ (particle at Z = 6 in space 4 x 4 x 8 found)");

        // ERROR 3 OF 5: C -> A + B in the determined mode - 1 removed reactant, 2 products: one product at the center of C, the second (no center for it)
        // in a random free position of the searched space (was: Centers[1] read past the end of the vector)
        BuildInitialState(Configuration);
        AddParticleForTest(1, KindC, 10, 10, 10);
        Space().GenerateOneChosenReactionForSelectedSpace(102, 8, 8, 8, 8, 8, 8);
        bool ProductsInSearchedSpace = true;
        for (const auto& [ParticleUniqueId, ParticleObject] : Particles())
            for (const auto& Voxel : ParticleObject.ListOfVoxels)
                ProductsInSearchedSpace = ProductsInSearchedSpace && Voxel.X >= 8 && Voxel.Y >= 8 && Voxel.Z >= 8 && Voxel.X <= 16 && Voxel.Y <= 16 && Voxel.Z <= 16;
        Check(NumberOfParticlesOfKind(KindC) == 0 && NumberOfParticlesOfKind(KindA) == 1 && NumberOfParticlesOfKind(KindB) == 1 && ProductsInSearchedSpace == true && Space().CheckConsistencyOfVoxelSpaceAndParticles(false) == 0, "ERROR 3 OF 5: C -> A + B in determined mode - both products placed in the searched space, voxels consistent");

        // ERROR 4 OF 5 (a): chain A0 - A1 - A2 - A3 (Prev / Next) and A1 paired with A5; A + A -> G chooses A1 and A2, G (radius 17) does not fit
        // 1 voxel from the border - the reaction is cancelled and every link must be exactly as before (restored A1, A2 are at new addresses)
        {
            BuildInitialState(Configuration);
            Particle& A0 = AddParticleForTest(1, KindA, 20, 2, 2);
            Particle& A1 = AddParticleForTest(2, KindA, 1, 1, 1);
            Particle& A2 = AddParticleForTest(3, KindA, 2, 1, 1);
            Particle& A3 = AddParticleForTest(4, KindA, 22, 2, 2);
            Particle& A5 = AddParticleForTest(5, KindA, 24, 2, 2);
            A0.Next = &A1; A1.Prev = &A0; A1.Next = &A2; A2.Prev = &A1; A2.Next = &A3; A3.Prev = &A2;
            A1.PairedNucleotidePtr = &A5; A5.PairedNucleotidePtr = &A1;
            const auto TimeBefore = TimeOfCancelledReactions();
            Space().GenerateOneChosenReactionForSelectedSpace(109, 0, 0, 0, 4, 4, 4);
            const bool Cancelled = TimeOfCancelledReactions() > TimeBefore;
            Particle& A1Now = Particles().at(2);
            Particle& A2Now = Particles().at(3);
            const bool LinksAsBefore = A0.Next == &A1Now && A1Now.Prev == &A0 && A1Now.Next == &A2Now && A2Now.Prev == &A1Now && A2Now.Next == &A3 && A3.Prev == &A2Now && A1Now.PairedNucleotidePtr == &A5 && A5.PairedNucleotidePtr == &A1Now && A2Now.PairedNucleotidePtr == nullptr && A0.Prev == nullptr && A3.Next == nullptr;
            Check(Cancelled == true && NumberOfParticlesOfKind(KindG) == 0 && Particles().size() == 5 && LinksAsBefore == true && CountBrokenLinks() == 0 && Space().CheckConsistencyOfVoxelSpaceAndParticles(false) == 0, "ERROR 4 OF 5: cancelled A + A -> G - chain Prev / Next and paired nucleotide exactly as before");
        }

        // ERROR 4 OF 5 (b): A4 linked with B1 (LinkedParticlesPointersList), B1 has list { B2, nullptr, A4, B3 }; A[B] + D -> G is cancelled - lists must be
        // the same again (DeleteLinkedParticlesPointersList had removed A4 and also the null entry from the list of B1)
        {
            BuildInitialState(Configuration);
            Particle& A4 = AddParticleForTest(1, KindA, 1, 1, 1);
            AddParticleForTest(2, KindD, 3, 1, 1);
            Particle& B1 = AddParticleForTest(3, KindB, 20, 2, 2);
            Particle& B2 = AddParticleForTest(4, KindB, 24, 2, 2);
            Particle& B3 = AddParticleForTest(5, KindB, 28, 2, 2);
            A4.LinkedParticlesPointersList = { &B1 };
            B1.LinkedParticlesPointersList = { &B2, nullptr, &A4, &B3 };
            const auto TimeBefore = TimeOfCancelledReactions();
            Space().GenerateOneChosenReactionForSelectedSpace(110, 0, 0, 0, 8, 8, 8);
            const bool Cancelled = TimeOfCancelledReactions() > TimeBefore;
            Particle& A4Now = Particles().at(1);
            const bool ListsAsBefore = A4Now.LinkedParticlesPointersList == vector<Particle*>{ &B1 } && B1.LinkedParticlesPointersList == vector<Particle*>{ &B2, nullptr, &A4Now, &B3 };
            Check(Cancelled == true && NumberOfParticlesOfKind(KindG) == 0 && Particles().size() == 5 && ListsAsBefore == true && Space().CheckConsistencyOfVoxelSpaceAndParticles(false) == 0, "ERROR 4 OF 5: cancelled A[B] + D -> G - linked lists exactly as before (order and null entry)");
        }

        // ERROR 4 OF 5 (c): the same chain, but G fits - the reaction is executed and partners of erased A1, A2 have no pointers to them
        {
            BuildInitialState(Configuration);
            Particle& A0 = AddParticleForTest(1, KindA, 2, 2, 2);
            Particle& A1 = AddParticleForTest(2, KindA, 31, 31, 31);
            Particle& A2 = AddParticleForTest(3, KindA, 32, 31, 31);
            Particle& A3 = AddParticleForTest(4, KindA, 5, 2, 2);
            Particle& A5 = AddParticleForTest(5, KindA, 8, 2, 2);
            A0.Next = &A1; A1.Prev = &A0; A1.Next = &A2; A2.Prev = &A1; A2.Next = &A3; A3.Prev = &A2;
            A1.PairedNucleotidePtr = &A5; A5.PairedNucleotidePtr = &A1;
            Space().GenerateOneChosenReactionForSelectedSpace(109, 30, 30, 30, 4, 4, 4);
            Check(NumberOfParticlesOfKind(KindG) == 1 && Particles().contains(2) == false && Particles().contains(3) == false && A0.Next == nullptr && A3.Prev == nullptr && A5.PairedNucleotidePtr == nullptr && CountBrokenLinks() == 0 && Space().CheckConsistencyOfVoxelSpaceAndParticles(false) == 0, "ERROR 4 OF 5: executed A + A -> G - links to erased particles cut on both sides");
        }

        // ERROR 5 OF 5: every thread has its own object of time statistics (thread_local) - 8 threads add 1 ns 200000 times each with plain additions,
        // hand their objects over at the end and the main thread joins them after they finish (as the parallel algorithm does): the sum must be exact
        // and the object of the main thread must not be changed by the other threads
        {
            const auto TimeOfMainThreadBefore = CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForFindingParticles;
            vector<CellEngineSimulationExecutionMeasureTimeStatisticsData> ObjectsOfThreads(8);
            {
                vector<jthread> Threads;
                for (UnsignedInt ThreadIndex = 0; ThreadIndex < 8; ThreadIndex++)
                    Threads.emplace_back([&ObjectsOfThreads, ThreadIndex]()
                    {
                        for (UnsignedInt Index = 0; Index < 200000; Index++)
                            CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForFindingParticles += chrono::nanoseconds(1);
                        ObjectsOfThreads[ThreadIndex] = CellEngineExecutionTimeStatisticsObject;
                    });
            }
            CellEngineSimulationExecutionMeasureTimeStatisticsData JoinedObject;
            for (const auto& ObjectOfThread : ObjectsOfThreads)
                JoinedObject.AddMeasureTime(ObjectOfThread);
            const bool ObjectOfMainThreadNotChanged = CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForFindingParticles == TimeOfMainThreadBefore;
            Check(ObjectOfMainThreadNotChanged == true && JoinedObject.ExecutionDurationTimeForFindingParticles.count() == 8 * 200000, "ERROR 5 OF 5: own object of time statistics in every thread - 8 threads x 200000 plain additions joined exactly (1600000 ns), main thread untouched");
        }

        // ERROR 5 OF 5: a run of the parallel algorithm joins the times measured by its worker threads in the object of the thread which started the run
        {
            TestConfiguration ConfigurationOfRun = Base;
            BuildInitialState(ConfigurationOfRun);
            Space().VoxelSpaceBlocksOptions.Seed = 7;
            const auto TimeOfSavingFoundParticlesBefore = CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForSavingFoundParticles;
            Space().GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(2);
            const bool TimesOfWorkersJoined = CellEngineExecutionTimeStatisticsObject.ExecutionDurationTimeForSavingFoundParticles > TimeOfSavingFoundParticlesBefore;
            Check(TimesOfWorkersJoined == true && Space().GetStatisticsOfLastExecutionInVoxelSpaceBlocks().NumberOfWorkerThreads == 4, "ERROR 5 OF 5: times measured by 4 worker threads of the parallel algorithm added to the object of the thread which started the run");
        }
    }

    if (Mode == "all" || Mode == "imgui")
    {
        // the menu of the GUI without a window and without a GPU: ImGui context without backend, frames with SimulationsVoxelSimulationSpaceParametersMenu
        // in a window as in the program, clicks of the mouse are given to ImGui as input events (as the GLFW backend does), so the buttons and checkboxes
        // are really clicked and their lambdas are executed inside the frame. Images of frames are drawn by SaveImGuiDrawDataToPPM.
        TestConfiguration Configuration = Base;
        BuildInitialState(Configuration);
        CellEngineConfigDataObject.NumberOfStepsInSimulationOutside = 2;
        CellEngineConfigDataObject.NumberOfStepsInSimulationInside = 3;

        ImGui::CreateContext();
        ImGuiIO& IO = ImGui::GetIO();
        IO.IniFilename = nullptr;
        IO.DeltaTime = 1.0f / 60.0f;
        unsigned char* Pixels = nullptr;
        int Width = 0, Height = 0;
        IO.Fonts->GetTexDataAsRGBA32(&Pixels, &Width, &Height);

        // window as in the program: "Details Of Cell Drawing" is 560 pixels wide (imgui.ini), string length of buttons in voxel menus = 70
        IO.DisplaySize = ImVec2(560.0f, 1180.0f);
        const auto DrawFrame = [Pixels, Width, Height](const string& ImageFileName = "")
        {
            ImGui::NewFrame();
            ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f));
            ImGui::SetNextWindowSize(ImVec2(560.0f, 1180.0f));
            ImGui::Begin("Details Of Cell Drawing", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize);
            CellEngineImGuiMenu::SimulationsVoxelSimulationSpaceParametersMenu(70);
            ImGui::End();
            ImGui::Render();
            if (ImageFileName.empty() == false)
                SaveImGuiDrawDataToPPM(ImageFileName, Pixels, Width, Height);
            return ImGui::GetDrawData()->TotalVtxCount;
        };
        // click = move, press, release in separate frames (Button is pressed on release over the same item)
        const auto Click = [&IO, &DrawFrame](const float X, const float Y)
        {
            IO.AddMousePosEvent(X, Y);
            DrawFrame();
            IO.AddMouseButtonEvent(0, true);
            DrawFrame();
            IO.AddMouseButtonEvent(0, false);
            DrawFrame();
            IO.AddMousePosEvent(-FLT_MAX, -FLT_MAX);
            DrawFrame();
        };
        // positions of the new controls in this window (the same layout as in the image imgui_menu_*.png)
        constexpr float XOfButtons = 200.0f, XOfCheckboxes = 17.0f;
        constexpr float YOfCheckboxGatherAfterRun = 668.0f, YOfButtonMake = 800.0f, YOfButtonSend = 823.0f, YOfButtonGather = 846.0f, YOfButtonCheck = 869.0f;

        DrawFrame();
        cout << "TEST IMGUI frame 2 vertices = " << DrawFrame() << endl;
        auto& Space = *CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer;
        Space.VoxelSpaceBlocksOptions.Seed = 777;
        const UnsignedInt NumberOfParticlesAtStart = TestBuilder->MainParticles().Particles.size();

        Click(XOfButtons, YOfButtonMake);
        const auto& Statistics = Space.GetStatisticsOfLastExecutionInVoxelSpaceBlocks();
        Check(Statistics.NumberOfSteps == 6 && Statistics.NumberOfParticlesBeforeExecution == NumberOfParticlesAtStart, "click MAKE N STEPS (NEW): one run of 6 steps = outside * inside");
        Check(Space.AreParticlesInVoxelSpaceBlocks() == false && TestBuilder->MainParticles().Particles.size() == Statistics.NumberOfParticlesAfterExecution, "after the run particles are back in main container (gather after every run is on by default)");
        DrawFrame("imgui_menu_after_run.ppm");

        Click(XOfCheckboxes, YOfCheckboxGatherAfterRun);
        Check(Space.VoxelSpaceBlocksOptions.GatherParticlesToMainContainerAfterExecution == false, "click checkbox: gather after every run switched off");

        Click(XOfButtons, YOfButtonSend);
        Check(Space.AreParticlesInVoxelSpaceBlocks() == true && TestBuilder->MainParticles().Particles.empty() == true, "click SEND (NEW): particles in blocks, main container empty");
        DrawFrame("imgui_menu_particles_in_blocks.ppm");

        Click(XOfButtons, YOfButtonMake);
        Check(Space.GetStatisticsOfLastExecutionInVoxelSpaceBlocks().NumberOfSteps == 6 && Space.AreParticlesInVoxelSpaceBlocks() == true, "click MAKE N STEPS (NEW) with gather off: 6 steps, particles stay in blocks");

        Click(XOfButtons, YOfButtonGather);
        Check(Space.AreParticlesInVoxelSpaceBlocks() == false && TestBuilder->MainParticles().Particles.size() == Space.GetStatisticsOfLastExecutionInVoxelSpaceBlocks().NumberOfParticlesAfterExecution, "click GATHER (NEW): all particles back in main container");

        Click(XOfCheckboxes, YOfCheckboxGatherAfterRun);
        Check(Space.VoxelSpaceBlocksOptions.GatherParticlesToMainContainerAfterExecution == true, "click checkbox again: gather after every run switched on (default)");

        Click(XOfButtons, YOfButtonCheck);
        cout << "TEST IMGUI frame after check vertices = " << DrawFrame("imgui_menu_after_gather_and_check.ppm") << endl;
        Check(Space.CheckConsistencyOfVoxelSpaceAndParticles(false) == 0 && CountBrokenLinks() == 0, "voxels and particles consistent, links valid after the clicks");

        ImGui::DestroyContext();
    }

    if (Mode == "old")
    {
        // the FORMER threads version for comparison: FirstSendParticlesForThreads + GenerateNStepsOfSimulationForWholeCellSpaceInThreads + Gather
        TestConfiguration Configuration = Base;
        Configuration.TypeOfSimulation = CellEngineConfigData::TypesOfSimulation::OnlyDiffusion;
        Configuration.NumberOfLinkedPairs = 0;
        BuildInitialState(Configuration);

        map<UniqueIdUInt64Type, vector3_Real32> InitialCenters;
        for (const auto& [Id, P] : TestBuilder->MainParticles().Particles)
            InitialCenters[Id] = CenterOf(P);
        UnsignedInt ParticlesBefore, MassBefore, GBefore;
        CountMass(ParticlesBefore, MassBefore, GBefore);

        const auto StartTime = chrono::steady_clock::now();
        Space().FirstSendParticlesForThreads(false, false);
        Space().GenerateNStepsOfSimulationForWholeCellSpaceInThreads(3, 10);
        Space().GatherParticlesFromThreadsToParticlesInMainThread();
        const double Seconds = chrono::duration<double>(chrono::steady_clock::now() - StartTime).count();

        UnsignedInt ParticlesAfter, MassAfter, GAfter;
        CountMass(ParticlesAfter, MassAfter, GAfter);
        double SumOfSquares = 0;
        UnsignedInt Counted = 0, Moved = 0;
        for (const auto& [Id, P] : TestBuilder->MainParticles().Particles)
            if (const auto It = InitialCenters.find(Id); It != InitialCenters.end())
            {
                const auto Now = CenterOf(P);
                const double D2 = pow(Now.X - It->second.X, 2) + pow(Now.Y - It->second.Y, 2) + pow(Now.Z - It->second.Z, 2);
                SumOfSquares += D2;
                Moved += (D2 > 0);
                Counted++;
            }
        const UnsignedInt Errors = Space().CheckConsistencyOfVoxelSpaceAndParticles(false);
        cout << "TEST FORMER THREADS VERSION (30 steps of diffusion) particles " << ParticlesBefore << "->" << ParticlesAfter << " moved particles = " << Moved << " MSD = " << (Counted ? SumOfSquares / Counted : 0) << " consistency errors = " << Errors << " time = " << Seconds << " s" << endl;
    }

    if (Mode == "big")
    {
        for (const UnsignedInt Workers : { 1, 2 })
        {
            TestConfiguration Configuration = Base;
            Configuration.SizeOfSpace = 512;
            Configuration.NumberOfWorkers = Workers;
            Configuration.NumberOfSteps = 5;
            Configuration.NumberOfLinkedPairs = 0;
            RunTest("speed, 512^3, workers = " + to_string(Workers), Configuration);
        }
    }

    cout << (AllPassed ? "ALL TESTS PASSED" : "SOME TESTS FAILED") << endl;

    CellEngineDataFileObjectPointer.reset();

    return AllPassed ? 0 : 1;
}
