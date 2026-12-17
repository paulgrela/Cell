// Headless test of the parallel simulation of the voxel space in colored blocks (CellEngineSimulationParallelTasksExecutionManager)
// It builds a voxel space with particles of many shapes (1 voxel ... ~24000 voxels), chemical reactions conserving "mass",
// runs the simulation with different numbers of threads and checks:
//   - consistency: every voxel of every particle contains its id, no "ghost" voxels, every particle exists exactly once
//   - conservation of particles (diffusion only) and of mass (reactions + diffusion)
//   - pointers between particles (Prev / Next) still point to the same objects (no copies of particles)
//   - determinism: bitwise identical result (fingerprint) for 1, 2, 3, 4 threads with the same seed
//   - particles really move (mean squared displacement), statistics of deferred work, time

#include <iostream>
#include <iomanip>
#include <map>
#include <random>
#include <string>
#include <chrono>
#include <atomic>

#include "CellEngineImGuiMenu.h"
#include "CellEngineDataBuilderForVoxelSimulationSpace.h"
#include "CellEngineChemicalReactionsManager.h"
#include "CellEngineParticlesKindsManager.h"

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

static void PrepareKindsAndReactions(const bool OnlyReactionsWithNotMoreProductsThanReactants)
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
    if (OnlyReactionsWithNotMoreProductsThanReactants == false)
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(102, "C->A+B", "", { R(KindC, 1, "", true) }, { R(KindA, 1, "", true), R(KindB, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(103, "D+D->E", "", { R(KindD, 2, "", true) }, { R(KindE, 1, "", true) }, nullptr));
    if (OnlyReactionsWithNotMoreProductsThanReactants == false)
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(104, "E->D+D", "", { R(KindE, 1, "", true) }, { R(KindD, 1, "", true), R(KindD, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(105, "G+A->G+B", "", { R(KindG, 1, "", true), R(KindA, 1, "", true) }, { R(KindG, 1, "", true), R(KindB, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(106, "D+A->F", "", { R(KindD, 1, "", true), R(KindA, 1, "", true) }, { R(KindF, 1, "", true) }, nullptr));
    if (OnlyReactionsWithNotMoreProductsThanReactants == false)
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(107, "F->D+A", "", { R(KindF, 1, "", true) }, { R(KindD, 1, "", true), R(KindA, 1, "", true) }, nullptr));
    ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReaction(108, "B+D->E special", "", { R(KindB, 1, "", true), R(KindD, 1, "", true) }, { R(KindE, 1, "", true) }, [](CellEngineChemicalReactionsInSimulationSpace*, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>&, const vector<pair<UniqueIdUInt64Type, UnsignedInt>>&, const ChemicalReaction&){ NumberOfCallsOfSpecialFunction++; return true; }));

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
    double MeanSquaredDisplacement = 0;
    double SecondsPerStep = 0;
    VoxelSpaceBlocksRunStatistics Statistics;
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
    C.DNAIdentifier = 900000;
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
    Options.GatherParticlesToMainContainerAfterRun = !Configuration.KeepParticlesInBlocksBetweenRuns;

    NumberOfCallsOfSpecialFunction = 0;

    const auto StartTime = chrono::steady_clock::now();
    double SimulationSeconds = 0;
    VoxelSpaceBlocksRunStatistics Sum{};
    for (UnsignedInt RunIndex = 0; RunIndex < Configuration.NumberOfRuns; RunIndex++)
    {
        if (RunIndex + 1 == Configuration.NumberOfRuns)
            Options.GatherParticlesToMainContainerAfterRun = true;
        Space().GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(Configuration.NumberOfSteps);
        const auto& S = Space().GetStatisticsOfLastRunInVoxelSpaceBlocks();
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
    PrepareKindsAndReactions(Mode == "determined");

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
        const auto R = RunTest("special reactions in parallel (option false)", Configuration);
        Check(R.ConsistencyErrors == 0 && R.MassBefore == R.MassAfter && R.BrokenLinks == 0, "consistent, mass conserved, links valid");
        Check(R.Statistics.ReactionsDeferredToSerialPhase == 0, "nothing deferred to serial phase");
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
            if (Name == "determined" && Mode != "determined")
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
                // a cancelled reaction puts back a copy of an erased reactant with its OLD links (pre-existing problem of CancelChemicalReaction,
                // independent of threads) - in this mode reactions are cancelled often, so no linked particles here
                if (Name == "determined")
                    Configuration.NumberOfLinkedPairs = 0;
                const auto R = RunTest(Name + ", workers = " + to_string(Workers), Configuration);
                Check(R.ConsistencyErrors == 0 && R.Statistics.ErrorsCounter == 0 && R.MassBefore == R.MassAfter && R.BrokenLinks == 0, Name + ": consistent, mass conserved, links valid");
                Fingerprints.push_back(R.Fingerprint);
            }
            Check(Fingerprints[0] == Fingerprints[1], Name + ": identical result for 1 and 4 threads");
        }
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
