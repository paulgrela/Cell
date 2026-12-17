
// TESTS OF MOLECULAR DYNAMICS ON MANY MPI PROCESSES
//
// Build:   mpicxx -std=c++23 -O3 -pthread CellEngineMolecularDynamicsSimulation{TestsMPI,ParallelExecutionMPI,SystemBuilder,ForceEngine,NeighborList,ParallelExecution,FlexibleMolecules,RigidBodies}.cpp -o MDSTestsMPI
// Run:     mpirun -np 4 ./MDSTestsMPI <directory with 117E.pdb> [threads per process] [number of teams]
//
// What is checked: the positions after dynamics on N processes x M threads are identical BIT BY BIT to the positions computed by one process with one thread,
// both when every process builds the system itself and when one leader sends the system to workers (class MolecularDynamicsProcessTeam).

#include <mpi.h>

#include <cstdio>
#include <chrono>
#include <string>
#include <vector>

#include "CellEngineMolecularDynamicsSimulationRigidBodies.h"
#include "CellEngineMolecularDynamicsSimulationSystemBuilder.h"
#include "CellEngineMolecularDynamicsSimulationFlexibleMolecules.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecutionMPI.h"

using namespace std;
using namespace CellEngineMDS;

namespace
{
    uint64_t HashVectors(const vector<Vector3>& Vectors)
    {
        uint64_t Hash = 1469598103934665603ULL;
        const auto* Bytes = reinterpret_cast<const unsigned char*>(Vectors.data());
        for (UnsignedInt Index = 0; Index < Vectors.size() * sizeof(Vector3); ++Index)
            Hash = (Hash ^ Bytes[Index]) * 1099511628211ULL;
        return Hash;
    }

    int NumberOfFailedChecks = 0;

    void Check(const bool Condition, const string& Text)
    {
        printf("    %s  %s\n", Condition == true ? "PASS" : "FAIL", Text.c_str());
        fflush(stdout);
        if (Condition == false)
            NumberOfFailedChecks++;
    }

    void FillProviderWithTwoChains(InMemoryParticlesProvider& Provider, const string& Directory)
    {
        ParticleInputDescription Description;
        Description.UniqueId = 1; Description.KindId = 100;
        Provider.AddParticle(Description, ReadAtomsFromPDBFile(Directory + "/117E.pdb", true, true, "A"));
        Description.UniqueId = 2; Description.KindId = 101;
        Provider.AddParticle(Description, ReadAtomsFromPDBFile(Directory + "/117E.pdb", true, true, "B"));
    }

    void FillProviderWithCrowdedBodies(InMemoryParticlesProvider& Provider, const string& Directory)
    {
        const vector<AtomInputData> Chain = ReadAtomsFromPDBFile(Directory + "/117E.pdb", true, true, "A");
        Vector3 Center;
        for (const AtomInputData& Atom : Chain)
            Center += Atom.Position;
        Center = Center / static_cast<double>(Chain.size());
        for (UnsignedInt Index = 0; Index < 12; ++Index)
        {
            vector<AtomInputData> Copy = Chain;
            const Vector3 Shift = Vector3{ 46.0 * static_cast<double>(Index % 3), 46.0 * static_cast<double>((Index / 3) % 2), 46.0 * static_cast<double>(Index / 6) } - Center;
            for (AtomInputData& Atom : Copy)
                Atom.Position += Shift;
            ParticleInputDescription Description;
            Description.UniqueId = Index + 1; Description.KindId = 100;
            Provider.AddParticle(Description, Copy);
        }
    }

    constexpr UnsignedInt FlexibleSteps = 300, RigidRelaxationSteps = 40, RigidSteps = 150;

    struct Results
    {
        uint64_t FlexiblePositions{ 0 }, FlexibleVelocities{ 0 }, CoarseGrainedPositions{ 0 }, RigidPositions{ 0 };
        double FlexibleEnergy{ 0 }, FlexibleSeconds{ 0 }, RigidSeconds{ 0 };
    };

    // the same three simulations with any ParallelExecutionContext; collective when the context contains several processes
    Results RunDirectly(const string& Directory, const shared_ptr<ParallelExecutionContext>& Parallel)
    {
        Results Result;
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        {
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            FillProviderWithTwoChains(Provider, Directory);
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, FlexibleSimulationParameters{}, Parallel);
            Simulation.MinimizeEnergy(5);
            Simulation.AssignVelocities();
            const auto Start = chrono::steady_clock::now();
            Simulation.RunSteps(FlexibleSteps);
            Result.FlexibleSeconds = chrono::duration<double>(chrono::steady_clock::now() - Start).count();
            Result.FlexiblePositions = HashVectors(Simulation.GetSystem().Positions);
            Result.FlexibleVelocities = HashVectors(Simulation.GetSystem().Velocities);
            Result.FlexibleEnergy = Simulation.GetStateReport().PotentialEnergy;
        }
        {
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            FillProviderWithTwoChains(Provider, Directory);
            CellEngineCoarseGrainedMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, CellEngineCoarseGrainedMolecularDynamicsSimulation::GetRecommendedParameters(), Parallel);
            Simulation.AssignVelocities();
            Simulation.RunSteps(2000);
            Result.CoarseGrainedPositions = HashVectors(Simulation.GetSystem().Positions);
        }
        {
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            FillProviderWithCrowdedBodies(Provider, Directory);
            CellEngineRigidBodyBrownianDynamicsSimulation Simulation(Provider, Builder, Environment, RigidBodySimulationParameters{}, Parallel);
            Simulation.RelaxOverlaps(RigidRelaxationSteps);
            const auto Start = chrono::steady_clock::now();
            Simulation.RunSteps(RigidSteps);
            Result.RigidSeconds = chrono::duration<double>(chrono::steady_clock::now() - Start).count();
            Result.RigidPositions = HashVectors(Simulation.GetSystem().Positions);
        }
        return Result;
    }
}

int main(int ArgumentsCount, char* Arguments[])
{
    int ProvidedThreadSupport = 0;
    MPI_Init_thread(&ArgumentsCount, &Arguments, MPI_THREAD_FUNNELED, &ProvidedThreadSupport);
    int WorldRank = 0, WorldSize = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &WorldRank);
    MPI_Comm_size(MPI_COMM_WORLD, &WorldSize);
    const string Directory = ArgumentsCount > 1 ? Arguments[1] : ".";
    const UnsignedInt NumberOfThreads = ArgumentsCount > 2 ? stoull(Arguments[2]) : 1;
    const UnsignedInt NumberOfTeams = ArgumentsCount > 3 ? stoull(Arguments[3]) : 1;

    try
    {
        // ---- reference: one process, one thread (computed by process 0 only) ----
        Results Reference;
        if (WorldRank == 0)
        {
            printf("MPI TESTS: %d processes x %llu thread(s), %llu team(s)\n", WorldSize, static_cast<unsigned long long>(NumberOfThreads), static_cast<unsigned long long>(NumberOfTeams));
            Reference = RunDirectly(Directory, ParallelExecutionContext::Create(1));
            printf("  reference (1 process, 1 thread): flexible %016llx, one bead per residue %016llx, rigid %016llx; flexible %.2f s, rigid %.2f s\n", static_cast<unsigned long long>(Reference.FlexiblePositions),
                   static_cast<unsigned long long>(Reference.CoarseGrainedPositions), static_cast<unsigned long long>(Reference.RigidPositions), Reference.FlexibleSeconds, Reference.RigidSeconds);

            // serialization: system -> bytes -> system -> bytes gives the same bytes
            const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            FillProviderWithTwoChains(Provider, Directory);
            const auto System = Builder.BuildSystem(Provider, MoleculeModelKind::StructureBasedAllHeavyAtoms);
            const vector<char> Bytes = SerializeMolecularDynamicsSystem(*System);
            Check(SerializeMolecularDynamicsSystem(*DeserializeMolecularDynamicsSystem(Bytes)) == Bytes, "a system survives sending as bytes unchanged (" + to_string(Bytes.size() / 1024) + " kB for " + to_string(System->GetNumberOfAtoms()) + " atoms)");
            Check(DeserializeCellEnvironment(SerializeCellEnvironment(Environment)).GetDebyeLengthInAngstroms() == Environment.GetDebyeLengthInAngstroms(), "the cell environment survives sending as bytes");
        }

        // ---- 1. all processes of MPI_COMM_WORLD simulate one system together; every process builds the system itself ----
        {
            const auto Parallel = ParallelExecutionContext::Create(NumberOfThreads, make_shared<MPIProcessGroup>(MPI_COMM_WORLD));
            const Results Result = RunDirectly(Directory, Parallel);
            if (WorldRank == 0)
            {
                printf("  all %d processes on one system: flexible %.2f s, rigid %.2f s\n", WorldSize, Result.FlexibleSeconds, Result.RigidSeconds);
                Check(Result.FlexiblePositions == Reference.FlexiblePositions && Result.FlexibleVelocities == Reference.FlexibleVelocities, "all heavy atoms dynamics with thermostat: positions and velocities identical to the reference");
                Check(Result.CoarseGrainedPositions == Reference.CoarseGrainedPositions, "one bead per residue dynamics: positions identical to the reference");
                Check(Result.RigidPositions == Reference.RigidPositions, "rigid body Brownian dynamics: positions identical to the reference");
                Check(fabs(Result.FlexibleEnergy - Reference.FlexibleEnergy) < 1e-6 * fabs(Reference.FlexibleEnergy), "the potential energy summed over processes agrees with the reference");
            }
        }

        // ---- 2. leaders and workers: only the leader of a team has the particles ----
        {
            MPI_Comm TeamCommunicator = CreateTeamCommunicator(MPI_COMM_WORLD, NumberOfTeams);
            {
                MolecularDynamicsProcessTeam Team(TeamCommunicator, NumberOfThreads);
                if (Team.IsLeader() == false)
                    Team.ServeAsWorker();
                else
                {
                    const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
                    MolecularDynamicsSystemBuilder Builder(Environment);
                    uint64_t FlexibleHash = 0, RigidHash = 0;
                    SimulationStateReport FlexibleReport;
                    {
                        InMemoryParticlesProvider Provider;
                        FillProviderWithTwoChains(Provider, Directory);
                        const auto System = Builder.BuildSystem(Provider, MoleculeModelKind::StructureBasedAllHeavyAtoms);
                        Team.StartFlexibleSimulation(System, Environment, FlexibleSimulationParameters{});
                        Team.MinimizeEnergy(5);
                        Team.AssignVelocities();
                        Team.RunSteps(FlexibleSteps);
                        FlexibleReport = Team.GetFlexibleStateReport();
                        FlexibleHash = HashVectors(System->Positions);
                        // the leader has all positions, so it can write them to its particles
                        MolecularDynamicsSystemBuilder::WritePositionsBackToParticles(*System, Provider);
                        Team.FinishSimulation();
                    }
                    {
                        InMemoryParticlesProvider Provider;
                        FillProviderWithCrowdedBodies(Provider, Directory);
                        const auto System = Builder.BuildSystem(Provider, MoleculeModelKind::RigidBody);
                        Team.StartRigidBodiesSimulation(System, Environment, RigidBodySimulationParameters{});
                        Team.RelaxOverlaps(RigidRelaxationSteps);
                        Team.RunSteps(RigidSteps);
                        RigidHash = HashVectors(System->Positions);
                        Team.FinishSimulation();
                    }
                    Team.ShutdownWorkers();
                    // results of the leaders are collected by process 0 (leaders are the first NumberOfTeams processes of MPI_COMM_WORLD)
                    uint64_t Hashes[2]{ FlexibleHash, RigidHash };
                    if (WorldRank != 0)
                        MPI_Send(Hashes, 2, MPI_UINT64_T, 0, 77, MPI_COMM_WORLD);
                    else
                    {
                        bool AllEqual = FlexibleHash == Reference.FlexiblePositions && RigidHash == Reference.RigidPositions;
                        for (UnsignedInt Leader = 1; Leader < NumberOfTeams; ++Leader)
                        {
                            MPI_Recv(Hashes, 2, MPI_UINT64_T, static_cast<int>(Leader), 77, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                            AllEqual = AllEqual && Hashes[0] == Reference.FlexiblePositions && Hashes[1] == Reference.RigidPositions;
                        }
                        printf("  %llu team(s) of %llu process(es): leader sends the system to its workers; temperature after %llu steps %.0f K\n", static_cast<unsigned long long>(NumberOfTeams), static_cast<unsigned long long>(Team.GetNumberOfProcesses()),
                               static_cast<unsigned long long>(FlexibleSteps), FlexibleReport.TemperatureInKelvins);
                        Check(AllEqual, "leader-worker teams: flexible and rigid results of every team identical to the reference");
                    }
                }
            }
            MPI_Comm_free(&TeamCommunicator);
        }
    }
    catch (const exception& Exception)
    {
        printf("EXCEPTION on process %d: %s\n", WorldRank, Exception.what());
        fflush(stdout);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if (WorldRank == 0)
        printf("%s\n", NumberOfFailedChecks == 0 ? "ALL MPI TESTS PASSED" : "SOME MPI TESTS FAILED");
    MPI_Finalize();
    return NumberOfFailedChecks;
}
