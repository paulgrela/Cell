
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_PARALLEL_EXECUTION_MPI_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_PARALLEL_EXECUTION_MPI_H

// MOLECULAR DYNAMICS ON MANY MPI PROCESSES
//
// This is the only file of the module that needs MPI. It contains two things:
//
// 1) MPIProcessGroup - the implementation of IProcessGroup for a group of MPI processes (one communicator). It is all that the simulation classes need:
//    create it, put it into ParallelExecutionContext and call the same functions of the simulation on every process of the group.
//
// 2) MolecularDynamicsProcessTeam - "one leader and many workers". In CellEngine only one process (the process that owns a sector) has the particles.
//    The leader builds the MolecularDynamicsSystem from its particles and calls the functions of the team (StartFlexibleSimulation, RunSteps ...);
//    the team sends the system to the workers and makes them call the same functions. Workers do nothing else than ServeAsWorker().
//    After RunSteps the leader has the positions of ALL atoms and writes them back to its particles.
//
// HOW TO GIVE A SECTOR PROCESS ITS OWN WORKERS (no MPI_Comm_spawn is used - many HPC centers forbid it):
//    start the program with more MPI processes than sectors, for example 64 sector processes + 64 * 15 workers:   mpirun -np 1024 ./CellEngine
//    and call CreateTeamCommunicator(MPI_COMM_WORLD, 64): process r < 64 becomes the leader of team r, process r >= 64 becomes a worker of team (r - 64) % 64.
//    Every team then has 16 processes; each of them can additionally use N threads (ParallelExecutionContext).
//
// HOW FAR DOES IT SCALE (honest numbers): in every step each process of a team receives the positions of all atoms (MPI_Allgatherv, 24 bytes per atom).
// This is simple and exact, but it sets a floor for the time of one step: about 1 ms for 160 000 atoms (a ribosome with all heavy atoms), however many
// processes work. Computing the forces of such a system takes about 100 ms on one core, so adding cores helps up to roughly 100 - 200 cores per system.
// The cheapest cores are threads: they share memory and exchange nothing, so use one process per computer node with all its cores as threads, and
// MPI only between nodes. Thousands of cores are reached by many teams working at the same time on different sectors or machines - which is exactly how
// CellEngine is organized (one team per sector). To put 10^4 cores on ONE system, a spatial domain decomposition with exchange of only the boundary
// atoms would have to replace Allgatherv; only MPIProcessGroup and the division of atoms would change, because the force kernel already computes
// complete forces per owned atom.
//
// MPI AND THREADS: only the main thread of every process calls MPI, so MPI_Init_thread(..., MPI_THREAD_FUNNELED, ...) is the right initialization.

#include <mpi.h>

#include <memory>
#include <string>
#include <vector>

#include "CellEngineMolecularDynamicsSimulationTypes.h"
#include "CellEngineMolecularDynamicsSimulationRigidBodies.h"
#include "CellEngineMolecularDynamicsSimulationFlexibleMolecules.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecution.h"

namespace CellEngineMDS
{
    class MPIProcessGroup final : public IProcessGroup
    {
    public:
        // the communicator is used, not copied and not freed: it must stay valid as long as this object lives
        explicit MPIProcessGroup(MPI_Comm CommunicatorParam);
    public:
        [[nodiscard]] UnsignedInt GetNumberOfProcesses() const override { return NumberOfProcesses; }
        [[nodiscard]] UnsignedInt GetIndexOfThisProcess() const override { return IndexOfThisProcess; }
        void ExchangeOwnedRanges(MDSRealType* Data, UnsignedInt NumberOfRealsPerElement, const std::vector<UnsignedInt>& Boundaries) override;
        [[nodiscard]] MDSRealType MaximumOverProcesses(MDSRealType LocalValue) override;
        void SumOverProcesses(MDSRealType* Values, UnsignedInt NumberOfValues) override;
        [[nodiscard]] MPI_Comm GetCommunicator() const { return Communicator; }
    private:
        MPI_Comm Communicator;
        UnsignedInt NumberOfProcesses{ 1 }, IndexOfThisProcess{ 0 };
        std::vector<int> Counts, Displacements;
    };

    // complete description of a system as one block of bytes (to send it to other processes or to save it to a file) and back
    std::vector<char> SerializeMolecularDynamicsSystem(const MolecularDynamicsSystem& System);
    std::shared_ptr<MolecularDynamicsSystem> DeserializeMolecularDynamicsSystem(const std::vector<char>& Bytes);
    std::vector<char> SerializeCellEnvironment(const CellEnvironment& Environment);
    CellEnvironment DeserializeCellEnvironment(const std::vector<char>& Bytes);

    // Splits World into teams as described at the top of this file. NumberOfLeaders = number of processes that own particles (sector processes).
    // The returned communicator must be freed with MPI_Comm_free. In the team communicator the leader has rank 0.
    MPI_Comm CreateTeamCommunicator(MPI_Comm World, UnsignedInt NumberOfLeaders);

    class MolecularDynamicsProcessTeam
    {
    public:
        // IdlePollingIntervalInMicroseconds: how often a worker without work checks for a new command. 0 = the worker waits actively (fastest reaction, uses 100% of
        // its core while idle - the normal choice on a supercomputer where the cores are reserved anyway); > 0 = the worker sleeps between checks.
        MolecularDynamicsProcessTeam(MPI_Comm TeamCommunicatorParam, UnsignedInt NumberOfThreadsInThisProcess, UnsignedInt IdlePollingIntervalInMicrosecondsParam = 200);
        ~MolecularDynamicsProcessTeam() = default;
        MolecularDynamicsProcessTeam(const MolecularDynamicsProcessTeam&) = delete;
        MolecularDynamicsProcessTeam& operator=(const MolecularDynamicsProcessTeam&) = delete;
    public:
        [[nodiscard]] bool IsLeader() const { return Processes->GetIndexOfThisProcess() == 0; }
        [[nodiscard]] UnsignedInt GetNumberOfProcesses() const { return Processes->GetNumberOfProcesses(); }
        [[nodiscard]] std::shared_ptr<ParallelExecutionContext> GetParallelExecutionContext() const { return Parallel; }
    public:
        // WORKERS: executes the commands of the leader until the leader calls ShutdownWorkers()
        void ServeAsWorker();
    public:
        // LEADER: every function below makes all workers do the same thing at the same time.
        // The system given here is the one that is simulated on the leader: after RunSteps its Positions and Velocities are complete and current.
        void StartFlexibleSimulation(std::shared_ptr<MolecularDynamicsSystem> System, const CellEnvironment& Environment, const FlexibleSimulationParameters& Parameters);
        void StartRigidBodiesSimulation(std::shared_ptr<MolecularDynamicsSystem> System, const CellEnvironment& Environment, const RigidBodySimulationParameters& Parameters);
        void AssignVelocities(MDSRealType TemperatureInKelvins = 0);
        UnsignedInt MinimizeEnergy(UnsignedInt MaximalNumberOfSteps, MDSRealType MaximalForceToStop = 10.0);
        UnsignedInt RelaxOverlaps(UnsignedInt MaximalNumberOfSteps, MDSRealType MaximalForceToStop = 5.0);
        void RunSteps(UnsignedInt NumberOfSteps);
        [[nodiscard]] SimulationStateReport GetFlexibleStateReport();
        [[nodiscard]] RigidBodiesStateReport GetRigidBodiesStateReport();
        void FinishSimulation();
        void ShutdownWorkers();
    public:
        // the simulation objects of this process (nullptr when no such simulation is running)
        [[nodiscard]] FlexibleMoleculesSimulation* GetFlexibleSimulation() const { return FlexibleSimulation.get(); }
        [[nodiscard]] RigidBodiesSimulation* GetRigidBodiesSimulation() const { return RigidBodiesSimulationObject.get(); }
    private:
        enum class CommandKind : std::uint64_t
        {
            StartFlexibleSimulation = 1, StartRigidBodiesSimulation, AssignVelocities, MinimizeEnergy, RelaxOverlaps, RunSteps, GetFlexibleStateReport, GetRigidBodiesStateReport, FinishSimulation, Shutdown
        };
        struct CommandHeader
        {
            CommandKind Kind{ CommandKind::Shutdown };
            std::uint64_t IntegerArgument{ 0 };
            MDSRealType RealArgument{ 0 };
        };
    private:
        void SendCommand(const CommandHeader& Header) const;
        [[nodiscard]] CommandHeader ReceiveCommand() const;
        void BroadcastBytes(std::vector<char>& Bytes) const;
        void ExecuteCommand(const CommandHeader& Header);
        void CheckIsLeader(const char* FunctionName) const;
    private:
        MPI_Comm TeamCommunicator;
        std::shared_ptr<MPIProcessGroup> Processes;
        std::shared_ptr<ParallelExecutionContext> Parallel;
        UnsignedInt IdlePollingIntervalInMicroseconds;
        std::unique_ptr<FlexibleMoleculesSimulation> FlexibleSimulation;
        std::unique_ptr<RigidBodiesSimulation> RigidBodiesSimulationObject;
        // system given by the leader to Start...Simulation (leader) or received from the leader (workers)
        std::shared_ptr<MolecularDynamicsSystem> CurrentSystem;
        UnsignedInt LastIntegerResult{ 0 };
    };
}

#endif
