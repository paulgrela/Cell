
#include <chrono>
#include <thread>
#include <cstring>
#include <stdexcept>
#include <type_traits>

#include "CellEngineMolecularDynamicsSimulationParallelExecutionMPI.h"

using namespace std;

namespace CellEngineMDS
{
    // ---------------------------------------------------------------------------------------------------------------------------------
    // MPIProcessGroup
    // ---------------------------------------------------------------------------------------------------------------------------------

    static_assert(sizeof(MDSRealType) == sizeof(double), "MDSRealType is sent as MPI_DOUBLE");

    MPIProcessGroup::MPIProcessGroup(const MPI_Comm CommunicatorParam) : Communicator(CommunicatorParam)
    {
        int Size = 1, Rank = 0;
        MPI_Comm_size(Communicator, &Size);
        MPI_Comm_rank(Communicator, &Rank);
        NumberOfProcesses = static_cast<UnsignedInt>(Size);
        IndexOfThisProcess = static_cast<UnsignedInt>(Rank);
        Counts.resize(NumberOfProcesses);
        Displacements.resize(NumberOfProcesses);
    }

    // Every process sends the elements it owns and receives the elements of all others directly into the same array ("in place"), in one MPI call.
    void MPIProcessGroup::ExchangeOwnedRanges(MDSRealType* Data, const UnsignedInt NumberOfRealsPerElement, const vector<UnsignedInt>& Boundaries)
    {
        if (NumberOfProcesses == 1)
            return;
        if (Boundaries.size() != NumberOfProcesses + 1)
            throw runtime_error("MPIProcessGroup::ExchangeOwnedRanges: wrong number of boundaries");
        if (Boundaries.back() * NumberOfRealsPerElement > static_cast<UnsignedInt>(numeric_limits<int>::max()))
            throw runtime_error("MPIProcessGroup::ExchangeOwnedRanges: more than 2^31 numbers in one exchange");
        for (UnsignedInt Process = 0; Process < NumberOfProcesses; ++Process)
        {
            Counts[Process] = static_cast<int>((Boundaries[Process + 1] - Boundaries[Process]) * NumberOfRealsPerElement);
            Displacements[Process] = static_cast<int>(Boundaries[Process] * NumberOfRealsPerElement);
        }
        MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, Data, Counts.data(), Displacements.data(), MPI_DOUBLE, Communicator);
    }

    MDSRealType MPIProcessGroup::MaximumOverProcesses(const MDSRealType LocalValue)
    {
        MDSRealType Result = LocalValue;
        if (NumberOfProcesses > 1)
            MPI_Allreduce(&LocalValue, &Result, 1, MPI_DOUBLE, MPI_MAX, Communicator);
        return Result;
    }

    void MPIProcessGroup::SumOverProcesses(MDSRealType* Values, const UnsignedInt NumberOfValues)
    {
        if (NumberOfProcesses > 1)
            MPI_Allreduce(MPI_IN_PLACE, Values, static_cast<int>(NumberOfValues), MPI_DOUBLE, MPI_SUM, Communicator);
    }

    // ---------------------------------------------------------------------------------------------------------------------------------
    // serialization: every array is written as (number of elements, bytes of the elements). All element types are plain structures without pointers.
    // ---------------------------------------------------------------------------------------------------------------------------------

    namespace
    {
        class ByteWriter
        {
        public:
            vector<char> Bytes;

            template <class T>
            void WriteValue(const T& Value)
            {
                static_assert(is_trivially_copyable_v<T>);
                const char* Pointer = reinterpret_cast<const char*>(&Value);
                Bytes.insert(Bytes.end(), Pointer, Pointer + sizeof(T));
            }
            template <class T>
            void WriteVector(const vector<T>& Values)
            {
                static_assert(is_trivially_copyable_v<T>);
                WriteValue<uint64_t>(Values.size());
                const char* Pointer = reinterpret_cast<const char*>(Values.data());
                Bytes.insert(Bytes.end(), Pointer, Pointer + Values.size() * sizeof(T));
            }
            void WriteIndexLists(const IndexLists& Lists)
            {
                WriteVector(Lists.Start);
                WriteVector(Lists.Items);
            }
            void WriteString(const string& Text)
            {
                WriteValue<uint64_t>(Text.size());
                Bytes.insert(Bytes.end(), Text.begin(), Text.end());
            }
        };

        class ByteReader
        {
        public:
            explicit ByteReader(const vector<char>& BytesParam) : Bytes(BytesParam)
            {
            }
            template <class T>
            void ReadValue(T& Value)
            {
                CheckAvailable(sizeof(T));
                memcpy(&Value, Bytes.data() + Position, sizeof(T));
                Position += sizeof(T);
            }
            template <class T>
            void ReadVector(vector<T>& Values)
            {
                uint64_t Size = 0;
                ReadValue(Size);
                CheckAvailable(Size * sizeof(T));
                Values.resize(Size);
                if (Size > 0)
                    memcpy(static_cast<void*>(Values.data()), Bytes.data() + Position, Size * sizeof(T));
                Position += Size * sizeof(T);
            }
            void ReadIndexLists(IndexLists& Lists)
            {
                ReadVector(Lists.Start);
                ReadVector(Lists.Items);
            }
            void ReadString(string& Text)
            {
                uint64_t Size = 0;
                ReadValue(Size);
                CheckAvailable(Size);
                Text.assign(Bytes.data() + Position, Size);
                Position += Size;
            }
        private:
            void CheckAvailable(const uint64_t NumberOfBytes) const
            {
                if (Position + NumberOfBytes > Bytes.size())
                    throw runtime_error("CellEngineMDS: damaged or incomplete serialized data");
            }
        private:
            const vector<char>& Bytes;
            uint64_t Position{ 0 };
        };

        constexpr uint64_t SerializedSystemSignature = 0x314D5344434C4543ULL; // "CELCDSM1"
    }

    vector<char> SerializeMolecularDynamicsSystem(const MolecularDynamicsSystem& System)
    {
        ByteWriter Writer;
        Writer.WriteValue(SerializedSystemSignature);
        Writer.WriteVector(System.Positions);
        Writer.WriteVector(System.Velocities);
        Writer.WriteVector(System.Masses);
        Writer.WriteVector(System.Charges);
        Writer.WriteVector(System.NonbondedTypes);
        Writer.WriteVector(System.Frozen);
        Writer.WriteVector(System.Elements);
        Writer.WriteVector(System.MoleculeOfAtom);
        Writer.WriteVector(System.Sources);
        Writer.WriteVector(System.Molecules);
        Writer.WriteVector(System.ParticlesOfMolecules);
        Writer.WriteVector(System.NonbondedTypesDescriptions);
        Writer.WriteValue<uint64_t>(System.ForceFieldSources.size());
        for (const ForceFieldSourceLennardJonesTable& Source : System.ForceFieldSources)
        {
            Writer.WriteValue(Source.NumberOfTypes);
            Writer.WriteVector(Source.ACoefficients);
            Writer.WriteVector(Source.BCoefficients);
        }
        Writer.WriteVector(System.IntramolecularRepulsionSigma);
        Writer.WriteVector(System.IntramolecularRepulsionEpsilon);
        Writer.WriteVector(System.Bonds);
        Writer.WriteVector(System.Angles);
        Writer.WriteVector(System.PeriodicDihedrals);
        Writer.WriteVector(System.HarmonicDihedrals);
        Writer.WriteVector(System.NativeContacts);
        Writer.WriteVector(System.ScaledPairs);
        Writer.WriteIndexLists(System.Exclusions);
        Writer.WriteIndexLists(System.SourceAtomsOfBeads);
        Writer.WriteVector(System.BeadSourceAtoms);
        Writer.WriteVector(System.PositionsWhenBuilt);
        Writer.WriteValue(System.StructureBasedEnergyUnit);
        return std::move(Writer.Bytes);
    }

    shared_ptr<MolecularDynamicsSystem> DeserializeMolecularDynamicsSystem(const vector<char>& Bytes)
    {
        ByteReader Reader(Bytes);
        uint64_t Signature = 0;
        Reader.ReadValue(Signature);
        if (Signature != SerializedSystemSignature)
            throw runtime_error("CellEngineMDS: the data is not a serialized MolecularDynamicsSystem");
        auto SystemPointer = make_shared<MolecularDynamicsSystem>();
        MolecularDynamicsSystem& System = *SystemPointer;
        Reader.ReadVector(System.Positions);
        Reader.ReadVector(System.Velocities);
        Reader.ReadVector(System.Masses);
        Reader.ReadVector(System.Charges);
        Reader.ReadVector(System.NonbondedTypes);
        Reader.ReadVector(System.Frozen);
        Reader.ReadVector(System.Elements);
        Reader.ReadVector(System.MoleculeOfAtom);
        Reader.ReadVector(System.Sources);
        Reader.ReadVector(System.Molecules);
        Reader.ReadVector(System.ParticlesOfMolecules);
        Reader.ReadVector(System.NonbondedTypesDescriptions);
        uint64_t NumberOfSources = 0;
        Reader.ReadValue(NumberOfSources);
        System.ForceFieldSources.resize(NumberOfSources);
        for (ForceFieldSourceLennardJonesTable& Source : System.ForceFieldSources)
        {
            Reader.ReadValue(Source.NumberOfTypes);
            Reader.ReadVector(Source.ACoefficients);
            Reader.ReadVector(Source.BCoefficients);
        }
        Reader.ReadVector(System.IntramolecularRepulsionSigma);
        Reader.ReadVector(System.IntramolecularRepulsionEpsilon);
        Reader.ReadVector(System.Bonds);
        Reader.ReadVector(System.Angles);
        Reader.ReadVector(System.PeriodicDihedrals);
        Reader.ReadVector(System.HarmonicDihedrals);
        Reader.ReadVector(System.NativeContacts);
        Reader.ReadVector(System.ScaledPairs);
        Reader.ReadIndexLists(System.Exclusions);
        Reader.ReadIndexLists(System.SourceAtomsOfBeads);
        Reader.ReadVector(System.BeadSourceAtoms);
        Reader.ReadVector(System.PositionsWhenBuilt);
        Reader.ReadValue(System.StructureBasedEnergyUnit);
        return SystemPointer;
    }

    vector<char> SerializeCellEnvironment(const CellEnvironment& Environment)
    {
        ByteWriter Writer;
        Writer.WriteString(Environment.Name);
        for (const MDSRealType Value : { Environment.TemperatureInKelvins, Environment.IonicStrengthInMolPerLiter, Environment.pH, Environment.RelativeDielectricConstantOfSolvent, Environment.ViscosityOfWaterInPascalSeconds,
                                         Environment.SolventViscosityRelativeToWaterWhenCrowdersAreExplicit, Environment.ProteinDiffusionSlowdownInCytoplasm, Environment.MacromoleculeConcentrationInGramsPerLiter,
                                         Environment.MacromoleculeVolumeFraction, Environment.FreeMagnesiumInMolPerLiter, Environment.CellDiameterInNanometers })
            Writer.WriteValue(Value);
        return std::move(Writer.Bytes);
    }

    CellEnvironment DeserializeCellEnvironment(const vector<char>& Bytes)
    {
        ByteReader Reader(Bytes);
        CellEnvironment Environment;
        Reader.ReadString(Environment.Name);
        for (MDSRealType* Value : { &Environment.TemperatureInKelvins, &Environment.IonicStrengthInMolPerLiter, &Environment.pH, &Environment.RelativeDielectricConstantOfSolvent, &Environment.ViscosityOfWaterInPascalSeconds,
                                    &Environment.SolventViscosityRelativeToWaterWhenCrowdersAreExplicit, &Environment.ProteinDiffusionSlowdownInCytoplasm, &Environment.MacromoleculeConcentrationInGramsPerLiter,
                                    &Environment.MacromoleculeVolumeFraction, &Environment.FreeMagnesiumInMolPerLiter, &Environment.CellDiameterInNanometers })
            Reader.ReadValue(*Value);
        return Environment;
    }

    // ---------------------------------------------------------------------------------------------------------------------------------
    // teams
    // ---------------------------------------------------------------------------------------------------------------------------------

    MPI_Comm CreateTeamCommunicator(const MPI_Comm World, const UnsignedInt NumberOfLeaders)
    {
        int Rank = 0, Size = 1;
        MPI_Comm_rank(World, &Rank);
        MPI_Comm_size(World, &Size);
        if (NumberOfLeaders == 0 || NumberOfLeaders > static_cast<UnsignedInt>(Size))
            throw runtime_error("CreateTeamCommunicator: the number of leaders must be between 1 and the number of processes");
        const auto Leaders = static_cast<int>(NumberOfLeaders);
        // color = number of the team; key orders the processes inside the team: the leader (key 0) gets rank 0, workers follow in the order of their world ranks
        const int Color = Rank < Leaders ? Rank : (Rank - Leaders) % Leaders;
        const int Key = Rank < Leaders ? 0 : 1 + (Rank - Leaders) / Leaders;
        MPI_Comm Team = MPI_COMM_NULL;
        MPI_Comm_split(World, Color, Key, &Team);
        return Team;
    }

    MolecularDynamicsProcessTeam::MolecularDynamicsProcessTeam(const MPI_Comm TeamCommunicatorParam, const UnsignedInt NumberOfThreadsInThisProcess, const UnsignedInt IdlePollingIntervalInMicrosecondsParam)
        : TeamCommunicator(TeamCommunicatorParam), Processes(make_shared<MPIProcessGroup>(TeamCommunicatorParam)), Parallel(ParallelExecutionContext::Create(NumberOfThreadsInThisProcess, Processes)), IdlePollingIntervalInMicroseconds(IdlePollingIntervalInMicrosecondsParam)
    {
    }

    void MolecularDynamicsProcessTeam::CheckIsLeader(const char* FunctionName) const
    {
        if (IsLeader() == false)
            throw runtime_error(string("MolecularDynamicsProcessTeam::") + FunctionName + " may be called only by the leader (rank 0 of the team); workers call ServeAsWorker()");
    }

    // Commands travel as a non-blocking broadcast (MPI_Ibcast), so that an idle worker can sleep between checks instead of spinning inside MPI_Bcast.
    // (The MPI standard does not allow mixing blocking and non-blocking collective calls, therefore the leader uses MPI_Ibcast too.)
    void MolecularDynamicsProcessTeam::SendCommand(const CommandHeader& Header) const
    {
        CommandHeader Copy = Header;
        MPI_Request Request;
        MPI_Ibcast(&Copy, sizeof(CommandHeader), MPI_BYTE, 0, TeamCommunicator, &Request);
        MPI_Wait(&Request, MPI_STATUS_IGNORE);
    }

    MolecularDynamicsProcessTeam::CommandHeader MolecularDynamicsProcessTeam::ReceiveCommand() const
    {
        CommandHeader Header;
        MPI_Request Request;
        MPI_Ibcast(&Header, sizeof(CommandHeader), MPI_BYTE, 0, TeamCommunicator, &Request);
        if (IdlePollingIntervalInMicroseconds == 0)
            MPI_Wait(&Request, MPI_STATUS_IGNORE);
        else
            for (int Finished = 0; Finished == 0;)
            {
                MPI_Test(&Request, &Finished, MPI_STATUS_IGNORE);
                if (Finished == 0)
                    this_thread::sleep_for(chrono::microseconds(IdlePollingIntervalInMicroseconds));
            }
        return Header;
    }

    // leader: sends Bytes; workers: receive into Bytes
    void MolecularDynamicsProcessTeam::BroadcastBytes(vector<char>& Bytes) const
    {
        uint64_t Size = Bytes.size();
        MPI_Bcast(&Size, 1, MPI_UINT64_T, 0, TeamCommunicator);
        Bytes.resize(Size);
        // sent in pieces smaller than 2^30 bytes because the count of MPI_Bcast is an int
        const uint64_t MaximalPiece = 1ULL << 30;
        for (uint64_t Offset = 0; Offset < Size; Offset += MaximalPiece)
            MPI_Bcast(Bytes.data() + Offset, static_cast<int>(min(MaximalPiece, Size - Offset)), MPI_BYTE, 0, TeamCommunicator);
    }

    static_assert(is_trivially_copyable_v<FlexibleSimulationParameters> && is_trivially_copyable_v<RigidBodySimulationParameters>, "parameters are sent as bytes");

    namespace
    {
        template <class T>
        vector<char> CopyToBytes(const T& Object)
        {
            vector<char> Bytes(sizeof(T));
            memcpy(Bytes.data(), &Object, sizeof(T));
            return Bytes;
        }

        template <class T>
        T CopyFromBytes(const vector<char>& Bytes)
        {
            if (Bytes.size() != sizeof(T))
                throw runtime_error("CellEngineMDS: parameters received from the leader have a wrong size (are all processes the same version of the program?)");
            T Object;
            memcpy(static_cast<void*>(&Object), Bytes.data(), sizeof(T));
            return Object;
        }
    }

    // ---- leader ----

    void MolecularDynamicsProcessTeam::StartFlexibleSimulation(shared_ptr<MolecularDynamicsSystem> System, const CellEnvironment& Environment, const FlexibleSimulationParameters& Parameters)
    {
        CheckIsLeader("StartFlexibleSimulation");
        if (FlexibleSimulation != nullptr || RigidBodiesSimulationObject != nullptr)
            FinishSimulation();
        SendCommand({ CommandKind::StartFlexibleSimulation, 0, 0 });
        vector<char> SystemBytes = SerializeMolecularDynamicsSystem(*System), EnvironmentBytes = SerializeCellEnvironment(Environment), ParametersBytes = CopyToBytes(Parameters);
        BroadcastBytes(SystemBytes);
        BroadcastBytes(EnvironmentBytes);
        BroadcastBytes(ParametersBytes);
        CurrentSystem = std::move(System);
        FlexibleSimulation = make_unique<FlexibleMoleculesSimulation>(CurrentSystem, Environment, Parameters, Parallel);
    }

    void MolecularDynamicsProcessTeam::StartRigidBodiesSimulation(shared_ptr<MolecularDynamicsSystem> System, const CellEnvironment& Environment, const RigidBodySimulationParameters& Parameters)
    {
        CheckIsLeader("StartRigidBodiesSimulation");
        if (FlexibleSimulation != nullptr || RigidBodiesSimulationObject != nullptr)
            FinishSimulation();
        SendCommand({ CommandKind::StartRigidBodiesSimulation, 0, 0 });
        vector<char> SystemBytes = SerializeMolecularDynamicsSystem(*System), EnvironmentBytes = SerializeCellEnvironment(Environment), ParametersBytes = CopyToBytes(Parameters);
        BroadcastBytes(SystemBytes);
        BroadcastBytes(EnvironmentBytes);
        BroadcastBytes(ParametersBytes);
        CurrentSystem = std::move(System);
        RigidBodiesSimulationObject = make_unique<RigidBodiesSimulation>(CurrentSystem, Environment, Parameters, Parallel);
    }

    void MolecularDynamicsProcessTeam::AssignVelocities(const MDSRealType TemperatureInKelvins)
    {
        CheckIsLeader("AssignVelocities");
        const CommandHeader Header{ CommandKind::AssignVelocities, 0, TemperatureInKelvins };
        SendCommand(Header);
        ExecuteCommand(Header);
    }

    UnsignedInt MolecularDynamicsProcessTeam::MinimizeEnergy(const UnsignedInt MaximalNumberOfSteps, const MDSRealType MaximalForceToStop)
    {
        CheckIsLeader("MinimizeEnergy");
        const CommandHeader Header{ CommandKind::MinimizeEnergy, MaximalNumberOfSteps, MaximalForceToStop };
        SendCommand(Header);
        ExecuteCommand(Header);
        return LastIntegerResult;
    }

    UnsignedInt MolecularDynamicsProcessTeam::RelaxOverlaps(const UnsignedInt MaximalNumberOfSteps, const MDSRealType MaximalForceToStop)
    {
        CheckIsLeader("RelaxOverlaps");
        const CommandHeader Header{ CommandKind::RelaxOverlaps, MaximalNumberOfSteps, MaximalForceToStop };
        SendCommand(Header);
        ExecuteCommand(Header);
        return LastIntegerResult;
    }

    void MolecularDynamicsProcessTeam::RunSteps(const UnsignedInt NumberOfSteps)
    {
        CheckIsLeader("RunSteps");
        const CommandHeader Header{ CommandKind::RunSteps, NumberOfSteps, 0 };
        SendCommand(Header);
        ExecuteCommand(Header);
    }

    SimulationStateReport MolecularDynamicsProcessTeam::GetFlexibleStateReport()
    {
        CheckIsLeader("GetFlexibleStateReport");
        if (FlexibleSimulation == nullptr)
            throw runtime_error("MolecularDynamicsProcessTeam::GetFlexibleStateReport: no simulation of flexible molecules is running");
        SendCommand({ CommandKind::GetFlexibleStateReport, 0, 0 });
        return FlexibleSimulation->GetStateReport();
    }

    RigidBodiesStateReport MolecularDynamicsProcessTeam::GetRigidBodiesStateReport()
    {
        CheckIsLeader("GetRigidBodiesStateReport");
        if (RigidBodiesSimulationObject == nullptr)
            throw runtime_error("MolecularDynamicsProcessTeam::GetRigidBodiesStateReport: no simulation of rigid bodies is running");
        SendCommand({ CommandKind::GetRigidBodiesStateReport, 0, 0 });
        return RigidBodiesSimulationObject->GetStateReport();
    }

    void MolecularDynamicsProcessTeam::FinishSimulation()
    {
        CheckIsLeader("FinishSimulation");
        const CommandHeader Header{ CommandKind::FinishSimulation, 0, 0 };
        SendCommand(Header);
        ExecuteCommand(Header);
    }

    void MolecularDynamicsProcessTeam::ShutdownWorkers()
    {
        CheckIsLeader("ShutdownWorkers");
        SendCommand({ CommandKind::Shutdown, 0, 0 });
    }

    // ---- the part executed in the same way by the leader and by every worker ----

    void MolecularDynamicsProcessTeam::ExecuteCommand(const CommandHeader& Header)
    {
        const auto CheckFlexible = [&]{ if (FlexibleSimulation == nullptr) throw runtime_error("MolecularDynamicsProcessTeam: this command needs a running simulation of flexible molecules"); };
        const auto CheckRigid = [&]{ if (RigidBodiesSimulationObject == nullptr) throw runtime_error("MolecularDynamicsProcessTeam: this command needs a running simulation of rigid bodies"); };
        switch (Header.Kind)
        {
            case CommandKind::AssignVelocities:
                CheckFlexible();
                FlexibleSimulation->AssignVelocities(Header.RealArgument);
                break;
            case CommandKind::MinimizeEnergy:
                CheckFlexible();
                LastIntegerResult = FlexibleSimulation->MinimizeEnergy(Header.IntegerArgument, Header.RealArgument);
                break;
            case CommandKind::RelaxOverlaps:
                CheckRigid();
                LastIntegerResult = RigidBodiesSimulationObject->RelaxOverlaps(Header.IntegerArgument, Header.RealArgument);
                break;
            case CommandKind::RunSteps:
                if (FlexibleSimulation != nullptr)
                    FlexibleSimulation->RunSteps(Header.IntegerArgument);
                else
                {
                    CheckRigid();
                    RigidBodiesSimulationObject->RunSteps(Header.IntegerArgument);
                }
                break;
            case CommandKind::FinishSimulation:
                FlexibleSimulation.reset();
                RigidBodiesSimulationObject.reset();
                CurrentSystem.reset();
                break;
            default:
                throw runtime_error("MolecularDynamicsProcessTeam: unknown command");
        }
    }

    // ---- workers ----

    void MolecularDynamicsProcessTeam::ServeAsWorker()
    {
        if (IsLeader() == true)
            throw runtime_error("MolecularDynamicsProcessTeam::ServeAsWorker may not be called by the leader");
        while (true)
        {
            const CommandHeader Header = ReceiveCommand();
            switch (Header.Kind)
            {
                case CommandKind::Shutdown:
                    FlexibleSimulation.reset();
                    RigidBodiesSimulationObject.reset();
                    CurrentSystem.reset();
                    return;
                case CommandKind::StartFlexibleSimulation:
                case CommandKind::StartRigidBodiesSimulation:
                {
                    vector<char> SystemBytes, EnvironmentBytes, ParametersBytes;
                    BroadcastBytes(SystemBytes);
                    BroadcastBytes(EnvironmentBytes);
                    BroadcastBytes(ParametersBytes);
                    CurrentSystem = DeserializeMolecularDynamicsSystem(SystemBytes);
                    const CellEnvironment Environment = DeserializeCellEnvironment(EnvironmentBytes);
                    if (Header.Kind == CommandKind::StartFlexibleSimulation)
                        FlexibleSimulation = make_unique<FlexibleMoleculesSimulation>(CurrentSystem, Environment, CopyFromBytes<FlexibleSimulationParameters>(ParametersBytes), Parallel);
                    else
                        RigidBodiesSimulationObject = make_unique<RigidBodiesSimulation>(CurrentSystem, Environment, CopyFromBytes<RigidBodySimulationParameters>(ParametersBytes), Parallel);
                    break;
                }
                // reports contain sums over all processes, so every worker must take part in computing them; the result is used only by the leader
                case CommandKind::GetFlexibleStateReport:
                    if (FlexibleSimulation != nullptr)
                        (void)FlexibleSimulation->GetStateReport();
                    break;
                case CommandKind::GetRigidBodiesStateReport:
                    if (RigidBodiesSimulationObject != nullptr)
                        (void)RigidBodiesSimulationObject->GetStateReport();
                    break;
                default:
                    ExecuteCommand(Header);
                    break;
            }
        }
    }
}
