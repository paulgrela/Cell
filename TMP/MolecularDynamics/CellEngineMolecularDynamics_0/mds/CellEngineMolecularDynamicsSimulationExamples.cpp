
// EXAMPLES OF USING MOLECULAR DYNAMICS INSIDE CELLENGINE
//
// HOW TO CALL THEM FROM CELLENGINE
//
//   1) Add to the sources in CMakeLists.txt:   mds/CellEngineMolecularDynamicsSimulationExamples.h   mds/CellEngineMolecularDynamicsSimulationExamples.cpp
//
//   2) Anywhere inside class CellEngineFullAtomSimulationSpace (it has the member  ParticlesContainer<Particle>& Particles):
//
//          #include "mds/CellEngineMolecularDynamicsSimulationExamples.h"
//          ...
//          CellEngineMDS::RunExamplesOfMolecularDynamicsInCellEngine(Particles, 8);                       // all examples, 8 threads
//
//      or one example, with a context that is created once and kept (for example as a member of the class):
//
//          static CellEngineMDS::LocalMolecularDynamicsContext Context(8);
//          CellEngineMDS::ExampleAllAtomDynamicsOfSelectedGroupOfParticles(Particles, Context, { ParticleUniqueId1, ParticleUniqueId2 }, 5000);
//          CellEngineMDS::ExampleAllAtomDynamicsOfPartOfParticlesFromChosenSector(Particles, Context, 2, 3, 1, [](const Particle& P){ return P.ParticleKindId == 5; }, 5000);
//
//      From outside the class:   CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer   gives the simulation space object.
//
// WHAT EVERY EXAMPLE DOES - always the same five steps:
//   A) choose particles: pointers to objects of class Particle that live in the maps of the sectors (nothing is copied),
//   B) put the pointers into a provider (dependency injection): mobile particles and, optionally, particles that are a frozen environment,
//   C) create a simulation object from the provider - here the atoms are read from the particles and the interactions are built,
//   D) run,
//   E) write the new positions of atoms back to the particles (their Center and Radius are recomputed) and, if a particle crossed the border of its
//      sector, move it to the map of the new sector.
//
// RULES
//   - While an example runs, no other thread may add, remove or move the particles given to it (the provider keeps pointers to them).
//   - Only particles with atoms (ListOfAtoms not empty) can be simulated; the others are skipped.
//   - Units: positions in angstroms (as in CellEngine), all atom time step 2 fs, one bead per residue 10 fs, rigid bodies 1 ps.

#include <set>
#include <cmath>
#include <cstdio>
#include <algorithm>

#include "CellEngineUseful.h"
#include "CellEngineConfigData.h"
#include "CellEngineParticlesKindsManager.h"

#include "CellEngineMolecularDynamicsSimulationExamples.h"
#include "CellEngineMolecularDynamicsSimulationParticlesProvider.h"
#include "CellEngineMolecularDynamicsSimulationCellEngineIntegration.h"

using namespace std;

namespace CellEngineMDS
{
    // =================================================================================================================================
    // tools
    // =================================================================================================================================

    Particle* FindParticleInAllSectors(ParticlesContainer<Particle>& Particles, const UniqueIdUInt64Type ParticleUniqueId)
    {
        for (auto& ParticlesPlaneYZ : Particles)
            for (auto& ParticlesLineZ : ParticlesPlaneYZ)
                for (auto& ParticlesInSector : ParticlesLineZ)
                    if (const auto ParticleIterator = ParticlesInSector.Particles.find(ParticleUniqueId); ParticleIterator != ParticlesInSector.Particles.end())
                        return &ParticleIterator->second;
        return nullptr;
    }

    vector<Particle*> FindParticlesAroundSelectedParticles(ParticlesContainer<Particle>& Particles, const vector<Particle*>& SelectedParticles, const RealType Distance)
    {
        const set<const Particle*> Selected(SelectedParticles.begin(), SelectedParticles.end());
        set<UniqueIdUInt64Type> FoundUniqueIds;
        vector<Particle*> Found;
        for (const Particle* SelectedParticle : SelectedParticles)
        {
            const SectorPosType SectorPos = CellEngineUseful::GetSectorPos(SelectedParticle->Center.X, SelectedParticle->Center.Y, SelectedParticle->Center.Z);
            if (SectorPos.PosX < 0 || SectorPos.PosY < 0 || SectorPos.PosZ < 0)
                continue;
            for (SignedInt SectorX = max<SignedInt>(SectorPos.PosX - 1, 0); SectorX <= min<SignedInt>(SectorPos.PosX + 1, static_cast<SignedInt>(Particles.size()) - 1); ++SectorX)
                for (SignedInt SectorY = max<SignedInt>(SectorPos.PosY - 1, 0); SectorY <= min<SignedInt>(SectorPos.PosY + 1, static_cast<SignedInt>(Particles[SectorX].size()) - 1); ++SectorY)
                    for (SignedInt SectorZ = max<SignedInt>(SectorPos.PosZ - 1, 0); SectorZ <= min<SignedInt>(SectorPos.PosZ + 1, static_cast<SignedInt>(Particles[SectorX][SectorY].size()) - 1); ++SectorZ)
                        for (auto& [UniqueId, ParticleObject] : Particles[SectorX][SectorY][SectorZ].Particles)
                        {
                            if (ParticleObject.ListOfAtoms.empty() == true || Selected.contains(&ParticleObject) == true || FoundUniqueIds.contains(UniqueId) == true)
                                continue;
                            // the spheres (Center, Radius) of the two particles are closer than Distance
                            if (DistanceOfParticles(*SelectedParticle, ParticleObject) < static_cast<double>(SelectedParticle->Radius) + static_cast<double>(ParticleObject.Radius) + static_cast<double>(Distance))
                            {
                                FoundUniqueIds.insert(UniqueId);
                                Found.push_back(&ParticleObject);
                            }
                        }
        }
        // sorted by unique id: the order in a hash map is accidental and the simulation should be repeatable
        sort(Found.begin(), Found.end(), [](const Particle* Particle1, const Particle* Particle2){ return Particle1->ParticleUniqueId < Particle2->ParticleUniqueId; });
        return Found;
    }

    Vector3 GetMinimumCornerOfSector(const UnsignedInt SectorX, const UnsignedInt SectorY, const UnsignedInt SectorZ)
    {
        // the opposite of CellEngineUseful::GetSectorPos: sector number = floor((position + ShiftCenter) / SizeOfParticlesSector)
        return { static_cast<MDSRealType>(SectorX) * CellEngineConfigDataObject.SizeOfParticlesSectorX - CellEngineConfigDataObject.ShiftCenterX, static_cast<MDSRealType>(SectorY) * CellEngineConfigDataObject.SizeOfParticlesSectorY - CellEngineConfigDataObject.ShiftCenterY, static_cast<MDSRealType>(SectorZ) * CellEngineConfigDataObject.SizeOfParticlesSectorZ - CellEngineConfigDataObject.ShiftCenterZ };
    }

    Vector3 GetMaximumCornerOfSector(const UnsignedInt SectorX, const UnsignedInt SectorY, const UnsignedInt SectorZ)
    {
        return GetMinimumCornerOfSector(SectorX + 1, SectorY + 1, SectorZ + 1);
    }

    vector<ParticleToBeMovedFromOneSectorToAnotherSector> FindParticlesThatLeftTheirSectors(ParticlesContainer<Particle>& Particles, const vector<UniqueIdUInt64Type>& UniqueIdsOfMovedParticles)
    {
        vector<ParticleToBeMovedFromOneSectorToAnotherSector> ListOfParticlesToChangeSectors;
        for (SignedInt SectorX = 0; SectorX < static_cast<SignedInt>(Particles.size()); ++SectorX)
            for (SignedInt SectorY = 0; SectorY < static_cast<SignedInt>(Particles[SectorX].size()); ++SectorY)
                for (SignedInt SectorZ = 0; SectorZ < static_cast<SignedInt>(Particles[SectorX][SectorY].size()); ++SectorZ)
                    for (const UniqueIdUInt64Type UniqueId : UniqueIdsOfMovedParticles)
                        if (const auto ParticleIterator = Particles[SectorX][SectorY][SectorZ].Particles.find(UniqueId); ParticleIterator != Particles[SectorX][SectorY][SectorZ].Particles.end())
                        {
                            const Particle& ParticleObject = ParticleIterator->second;
                            const SectorPosType NewSectorPos = CellEngineUseful::GetSectorPos(ParticleObject.Center.X, ParticleObject.Center.Y, ParticleObject.Center.Z);
                            // a particle whose center left the whole simulation space (-1) stays in its sector, like in the diffusion of CellEngine
                            if (NewSectorPos.PosX < 0 || NewSectorPos.PosY < 0 || NewSectorPos.PosZ < 0)
                                continue;
                            if (NewSectorPos.PosX != SectorX || NewSectorPos.PosY != SectorY || NewSectorPos.PosZ != SectorZ)
                                ListOfParticlesToChangeSectors.emplace_back(ParticleToBeMovedFromOneSectorToAnotherSector{ .ParticleUniqueId = UniqueId, .SenderSectorPos = SectorPosType{ .PosX = SectorX, .PosY = SectorY, .PosZ = SectorZ }, .ReceiverSectorPos = NewSectorPos });
                        }
        return ListOfParticlesToChangeSectors;
    }

    // The same operation as in CellEngineFullAtomSimulationSpace::TransferParticlesFromOneSectorToAnotherSector...: the node of the map is moved, the Particle object
    // itself is not copied. When the two sectors belong to DIFFERENT MPI processes of CellEngine, send the particle with the mechanism that the diffusion uses
    // (VectorOfParticlesToSendToNeighborParallelTasks) instead of calling this function.
    void TransferParticlesBetweenSectors(ParticlesContainer<Particle>& Particles, const vector<ParticleToBeMovedFromOneSectorToAnotherSector>& ListOfParticlesToChangeSectors)
    {
        for (const auto& [ParticleUniqueId, SectorPosSource, SectorPosTarget] : ListOfParticlesToChangeSectors)
            Particles[SectorPosTarget.PosX][SectorPosTarget.PosY][SectorPosTarget.PosZ].Particles.insert(Particles[SectorPosSource.PosX][SectorPosSource.PosY][SectorPosSource.PosZ].Particles.extract(ParticleUniqueId));
    }

    void RegisterNativeStructuresOfKindsOfParticles(MolecularDynamicsSystemBuilder& Builder, const vector<Particle*>& ParticlesPointers)
    {
        // kinds registered earlier are registered again with the same atoms, which changes nothing: structures already remembered by the builder are kept
        set<UniqueIdUInt32Type> KindsDone;
        for (const Particle* ParticlePointer : ParticlesPointers)
            if (KindsDone.insert(ParticlePointer->ParticleKindId).second == true)
                if (const auto KindIterator = ParticlesKindsManagerObject.ParticlesKinds.find(ParticlePointer->ParticleKindId); KindIterator != ParticlesKindsManagerObject.ParticlesKinds.end())
                    if (KindIterator->second.ListOfAtoms.size() == ParticlePointer->ListOfAtoms.size() && KindIterator->second.ListOfAtoms.empty() == false)
                        RegisterNativeStructureOfParticleKind(Builder, ParticlePointer->ParticleKindId, KindIterator->second.ListOfAtoms);
    }

    namespace
    {
        vector<Particle*> GetPointersToParticlesWithAtoms(ParticlesContainer<Particle>& Particles, const vector<UniqueIdUInt64Type>& UniqueIds)
        {
            vector<Particle*> Pointers;
            for (const UniqueIdUInt64Type UniqueId : UniqueIds)
                if (Particle* ParticlePointer = FindParticleInAllSectors(Particles, UniqueId); ParticlePointer != nullptr && ParticlePointer->ListOfAtoms.empty() == false)
                    Pointers.push_back(ParticlePointer);
            return Pointers;
        }

        vector<UniqueIdUInt64Type> GetUniqueIds(const vector<Particle*>& Pointers)
        {
            vector<UniqueIdUInt64Type> UniqueIds;
            for (const Particle* ParticlePointer : Pointers)
                UniqueIds.push_back(ParticlePointer->ParticleUniqueId);
            return UniqueIds;
        }

        // atoms of flexible molecules are kept inside the whole simulation space of CellEngine by soft walls
        ConfinementBox MakeBoxOfWholeSimulationSpace(ParticlesContainer<Particle>& Particles)
        {
            ConfinementBox Box;
            Box.Enabled = true;
            Box.Minimum = GetMinimumCornerOfSector(0, 0, 0);
            Box.Maximum = GetMinimumCornerOfSector(Particles.size(), Particles.empty() == true ? 0 : Particles[0].size(), Particles.empty() == true || Particles[0].empty() == true ? 0 : Particles[0][0].size());
            return Box;
        }

        void SplitParticlesOfSector(ParticlesContainer<Particle>& Particles, const UnsignedInt SectorX, const UnsignedInt SectorY, const UnsignedInt SectorZ, const function<bool(const Particle&)>& IsParticleSelected, vector<Particle*>& SelectedParticles, vector<Particle*>& OtherParticles)
        {
            for (auto& [UniqueId, ParticleObject] : Particles[SectorX][SectorY][SectorZ].Particles)
                if (ParticleObject.ListOfAtoms.empty() == false)
                    (IsParticleSelected(ParticleObject) == true ? SelectedParticles : OtherParticles).push_back(&ParticleObject);
            const auto ByUniqueId = [](const Particle* Particle1, const Particle* Particle2){ return Particle1->ParticleUniqueId < Particle2->ParticleUniqueId; };
            sort(SelectedParticles.begin(), SelectedParticles.end(), ByUniqueId);
            sort(OtherParticles.begin(), OtherParticles.end(), ByUniqueId);
        }
    }

    // =================================================================================================================================
    // EXAMPLE 1 - A SELECTED GROUP OF PARTICLES, ALL HEAVY ATOMS
    //
    // The particles with the given unique ids move with all their atoms (they may be in different sectors). Every other particle closer than
    // DistanceOfFrozenEnvironment to them takes part as a FROZEN environment: it does not move, but the selected particles collide with it and feel its
    // charges - so the selected particles cannot move into their neighbors. Typical use: two particles just before a chemical reaction.
    // NumberOfSteps * 2 fs of simulated time (5000 steps = 10 ps).
    // =================================================================================================================================
    SimulationStateReport ExampleAllAtomDynamicsOfSelectedGroupOfParticles(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, const vector<UniqueIdUInt64Type>& UniqueIdsOfSelectedParticles, const UnsignedInt NumberOfSteps, const RealType DistanceOfFrozenEnvironment)
    {
        // A) pointers to the chosen particles and to the particles around them
        const vector<Particle*> SelectedParticles = GetPointersToParticlesWithAtoms(Particles, UniqueIdsOfSelectedParticles);
        if (SelectedParticles.empty() == true)
            return {};
        const vector<Particle*> ParticlesAround = FindParticlesAroundSelectedParticles(Particles, SelectedParticles, DistanceOfFrozenEnvironment);
        RegisterNativeStructuresOfKindsOfParticles(Context.Builder, SelectedParticles);

        // B) the provider: mobile particles first, then the frozen environment
        ParticlesProviderForCellEngineParticles<Particle> Provider;
        for (Particle* ParticlePointer : SelectedParticles)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::Mobile);
        for (Particle* ParticlePointer : ParticlesAround)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::FrozenEnvironment);

        SimulationStateReport Report;
        {
            // C) the simulation object (dependency injection: particles, builder, environment, parameters and threads come from outside)
            FlexibleSimulationParameters Parameters;
            Parameters.Nonbonded.Confinement = MakeBoxOfWholeSimulationSpace(Particles);
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Context.Builder, Context.Environment, Parameters, Context.Parallel);

            // D) remove bad contacts with the neighbors, give the atoms velocities of 37 C and run
            Simulation.MinimizeEnergy(200);
            Simulation.AssignVelocities();
            Simulation.RunSteps(NumberOfSteps);
            Report = Simulation.GetStateReport();

            // E) new positions of atoms go into the particles of the cell
            Simulation.WriteResultsBackToParticles();
        }
        TransferParticlesBetweenSectors(Particles, FindParticlesThatLeftTheirSectors(Particles, GetUniqueIds(SelectedParticles)));
        return Report;
    }

    // =================================================================================================================================
    // EXAMPLE 2 - A PART OF THE PARTICLES OF ONE CHOSEN SECTOR, ALL HEAVY ATOMS
    //
    // IsParticleSelected decides which particles of the sector move. All other particles of the sector, and particles of the neighboring sectors that are
    // close to the selected ones, are the frozen environment. Examples of conditions:
    //      [](const Particle& P){ return P.ParticleKindId == 1234; }                                   - all particles of one kind
    //      [&](const Particle& P){ return DistanceOfParticleFromPoint(P, Point) < 40.0; }              - all particles closer than 40 A to a point
    //      [&](const Particle& P){ return CellEngineUseful::IsDNA(P.ParticleKindId) == false; }       - everything except DNA
    // =================================================================================================================================
    SimulationStateReport ExampleAllAtomDynamicsOfPartOfParticlesFromChosenSector(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, const UnsignedInt SectorX, const UnsignedInt SectorY, const UnsignedInt SectorZ, const function<bool(const Particle&)>& IsParticleSelected, const UnsignedInt NumberOfSteps)
    {
        vector<Particle*> SelectedParticles, OtherParticlesOfSector;
        SplitParticlesOfSector(Particles, SectorX, SectorY, SectorZ, IsParticleSelected, SelectedParticles, OtherParticlesOfSector);
        if (SelectedParticles.empty() == true)
            return {};
        // frozen environment: the rest of the sector and close particles of other sectors
        vector<Particle*> FrozenParticles = OtherParticlesOfSector;
        for (Particle* ParticlePointer : FindParticlesAroundSelectedParticles(Particles, SelectedParticles, 12.0f))
            if (find(FrozenParticles.begin(), FrozenParticles.end(), ParticlePointer) == FrozenParticles.end())
                FrozenParticles.push_back(ParticlePointer);
        RegisterNativeStructuresOfKindsOfParticles(Context.Builder, SelectedParticles);

        ParticlesProviderForCellEngineParticles<Particle> Provider;
        for (Particle* ParticlePointer : SelectedParticles)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::Mobile);
        for (Particle* ParticlePointer : FrozenParticles)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::FrozenEnvironment);

        SimulationStateReport Report;
        {
            FlexibleSimulationParameters Parameters;
            Parameters.Nonbonded.Confinement = MakeBoxOfWholeSimulationSpace(Particles);
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Context.Builder, Context.Environment, Parameters, Context.Parallel);
            Simulation.MinimizeEnergy(200);
            Simulation.AssignVelocities();
            Simulation.RunSteps(NumberOfSteps);
            Report = Simulation.GetStateReport();
            Simulation.WriteResultsBackToParticles();
        }
        TransferParticlesBetweenSectors(Particles, FindParticlesThatLeftTheirSectors(Particles, GetUniqueIds(SelectedParticles)));
        return Report;
    }

    // =================================================================================================================================
    // EXAMPLE 3 - A PART (OR ALL) OF THE PARTICLES OF ONE CHOSEN SECTOR AS RIGID BODIES WITH ROTATION
    //
    // The selected particles diffuse, ROTATE and collide with their real atomic shapes (Brownian dynamics); the other particles of the sector stand still.
    // With the condition  [](const Particle&){ return true; }  the whole sector moves. The centers of the bodies are kept inside the sector by soft walls.
    // NumberOfSteps * 1 ps of simulated time (1000 steps = 1 ns) - this is the cheap way to simulate a crowded sector for a long time.
    // =================================================================================================================================
    RigidBodiesStateReport ExampleRigidBodyBrownianDynamicsOfPartOfParticlesFromChosenSector(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, const UnsignedInt SectorX, const UnsignedInt SectorY, const UnsignedInt SectorZ, const function<bool(const Particle&)>& IsParticleSelected, const UnsignedInt NumberOfSteps)
    {
        vector<Particle*> SelectedParticles, OtherParticlesOfSector;
        SplitParticlesOfSector(Particles, SectorX, SectorY, SectorZ, IsParticleSelected, SelectedParticles, OtherParticlesOfSector);
        if (SelectedParticles.empty() == true)
            return {};

        ParticlesProviderForCellEngineParticles<Particle> Provider;
        for (Particle* ParticlePointer : SelectedParticles)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::Mobile);
        for (Particle* ParticlePointer : OtherParticlesOfSector)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::FrozenEnvironment);

        RigidBodiesStateReport Report;
        {
            RigidBodySimulationParameters Parameters;
            Parameters.Nonbonded.Confinement.Enabled = true;
            Parameters.Nonbonded.Confinement.Minimum = GetMinimumCornerOfSector(SectorX, SectorY, SectorZ);
            Parameters.Nonbonded.Confinement.Maximum = GetMaximumCornerOfSector(SectorX, SectorY, SectorZ);
            CellEngineRigidBodyBrownianDynamicsSimulation Simulation(Provider, Context.Builder, Context.Environment, Parameters, Context.Parallel);
            // particles placed by the diffusion of CellEngine can overlap a little: they are pushed apart before the thermal motion starts
            Simulation.RelaxOverlaps(500);
            Simulation.RunSteps(NumberOfSteps);
            Report = Simulation.GetStateReport();
            Simulation.WriteResultsBackToParticles();
        }
        // the walls are soft, so a center can end a fraction of an angstrom outside the sector
        TransferParticlesBetweenSectors(Particles, FindParticlesThatLeftTheirSectors(Particles, GetUniqueIds(SelectedParticles)));
        return Report;
    }

    // =================================================================================================================================
    // EXAMPLE 4 - A MOLECULAR MACHINE BUILT FROM SEVERAL PARTICLES, ONE BEAD PER RESIDUE
    //
    // The particles are simulated as ONE molecule: bonds and native contacts are built also BETWEEN the particles, so the machine keeps its shape while
    // its parts move. The order matters for chains: nucleotides of one DNA or RNA chain must be given in the order of the chain.
    // NumberOfSteps * 10 fs of simulated time (100 000 steps = 1 ns). For a machine of a few particles for a short time use
    // CellEngineAllAtomMolecularDynamicsSimulation in the same way (only the name of the class and the parameters change).
    // =================================================================================================================================
    SimulationStateReport ExampleCoarseGrainedDynamicsOfMachineBuiltFromParticles(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, const vector<UniqueIdUInt64Type>& UniqueIdsOfPartsOfMachineInOrder, const UnsignedInt NumberOfSteps)
    {
        const vector<Particle*> PartsOfMachine = GetPointersToParticlesWithAtoms(Particles, UniqueIdsOfPartsOfMachineInOrder);
        if (PartsOfMachine.empty() == true)
            return {};
        const vector<Particle*> ParticlesAround = FindParticlesAroundSelectedParticles(Particles, PartsOfMachine, 12.0f);

        ParticlesProviderForCellEngineParticles<Particle> Provider;
        Provider.AddParticlesAsOneAssembly(PartsOfMachine, ParticleRoleInSimulation::Mobile);
        for (Particle* ParticlePointer : ParticlesAround)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::FrozenEnvironment);

        SimulationStateReport Report;
        {
            FlexibleSimulationParameters Parameters = CellEngineCoarseGrainedMolecularDynamicsSimulation::GetRecommendedParameters();
            Parameters.Nonbonded.Confinement = MakeBoxOfWholeSimulationSpace(Particles);
            CellEngineCoarseGrainedMolecularDynamicsSimulation Simulation(Provider, Context.Builder, Context.Environment, Parameters, Context.Parallel);
            Simulation.MinimizeEnergy(200);
            Simulation.AssignVelocities();
            Simulation.RunSteps(NumberOfSteps);
            Report = Simulation.GetStateReport();
            Simulation.WriteResultsBackToParticles();
        }
        TransferParticlesBetweenSectors(Particles, FindParticlesThatLeftTheirSectors(Particles, GetUniqueIds(PartsOfMachine)));
        return Report;
    }

    // =================================================================================================================================
    // EXAMPLE 5 - EXAMPLE 1 COMPUTED BY MANY MPI PROCESSES
    //
    // Only this process (the LEADER, for example the process that owns the sector) has the particles. It builds the system and the team sends it to the
    // WORKERS; all of them compute forces; after RunSteps the leader has all positions and writes them to its particles.
    //
    // In main(), once, after MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &Provided):
    //
    //     MPI_Comm TeamCommunicator = CellEngineMDS::CreateTeamCommunicator(MPI_COMM_WORLD, NumberOfProcessesThatOwnSectors);
    //     CellEngineMDS::MolecularDynamicsProcessTeam Team(TeamCommunicator, NumberOfThreadsInEveryProcess);
    //     if (Team.IsLeader() == false)
    //     {
    //         Team.ServeAsWorker();          // a worker does only this, until its leader calls Team.ShutdownWorkers()
    //         MPI_Finalize();
    //         return 0;
    //     }
    //     ... the normal CellEngine program of a sector process; it calls this example with Team ... and at the very end:   Team.ShutdownWorkers();
    //
    // Start with more processes than sectors:   mpirun -np <sectors * (1 + workers per sector)> ./CellEngineProject
    // =================================================================================================================================
    SimulationStateReport ExampleAllAtomDynamicsOfSelectedGroupOfParticlesOnManyMPIProcesses(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, MolecularDynamicsProcessTeam& Team, const vector<UniqueIdUInt64Type>& UniqueIdsOfSelectedParticles, const UnsignedInt NumberOfSteps, const RealType DistanceOfFrozenEnvironment)
    {
        const vector<Particle*> SelectedParticles = GetPointersToParticlesWithAtoms(Particles, UniqueIdsOfSelectedParticles);
        if (SelectedParticles.empty() == true)
            return {};
        const vector<Particle*> ParticlesAround = FindParticlesAroundSelectedParticles(Particles, SelectedParticles, DistanceOfFrozenEnvironment);

        ParticlesProviderForCellEngineParticles<Particle> Provider;
        for (Particle* ParticlePointer : SelectedParticles)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::Mobile);
        for (Particle* ParticlePointer : ParticlesAround)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::FrozenEnvironment);

        // the difference to example 1: the system is built here and given to the team instead of to a simulation object
        const shared_ptr<MolecularDynamicsSystem> System = Context.Builder.BuildSystem(Provider, MoleculeModelKind::StructureBasedAllHeavyAtoms);
        FlexibleSimulationParameters Parameters;
        Parameters.Nonbonded.Confinement = MakeBoxOfWholeSimulationSpace(Particles);
        Team.StartFlexibleSimulation(System, Context.Environment, Parameters);
        Team.MinimizeEnergy(200);
        Team.AssignVelocities();
        Team.RunSteps(NumberOfSteps);
        const SimulationStateReport Report = Team.GetFlexibleStateReport();
        MolecularDynamicsSystemBuilder::WritePositionsBackToParticles(*System, Provider);
        Team.FinishSimulation();

        TransferParticlesBetweenSectors(Particles, FindParticlesThatLeftTheirSectors(Particles, GetUniqueIds(SelectedParticles)));
        return Report;
    }

    // =================================================================================================================================
    // ALL EXAMPLES ON THE DATA THAT ARE IN THE CELL NOW
    // =================================================================================================================================
    void RunExamplesOfMolecularDynamicsInCellEngine(ParticlesContainer<Particle>& Particles, const UnsignedInt NumberOfThreads)
    {
        LocalMolecularDynamicsContext Context(NumberOfThreads);

        // the first sector that contains at least two particles with atoms
        for (UnsignedInt SectorX = 0; SectorX < Particles.size(); ++SectorX)
            for (UnsignedInt SectorY = 0; SectorY < Particles[SectorX].size(); ++SectorY)
                for (UnsignedInt SectorZ = 0; SectorZ < Particles[SectorX][SectorY].size(); ++SectorZ)
                {
                    vector<UniqueIdUInt64Type> UniqueIdsInSector;
                    for (const auto& [UniqueId, ParticleObject] : Particles[SectorX][SectorY][SectorZ].Particles)
                        if (ParticleObject.ListOfAtoms.empty() == false)
                            UniqueIdsInSector.push_back(UniqueId);
                    if (UniqueIdsInSector.size() < 2)
                        continue;
                    sort(UniqueIdsInSector.begin(), UniqueIdsInSector.end());
                    printf("Molecular dynamics examples: sector (%llu, %llu, %llu) with %zu particles with atoms, %llu thread(s)\n", static_cast<unsigned long long>(SectorX), static_cast<unsigned long long>(SectorY), static_cast<unsigned long long>(SectorZ), UniqueIdsInSector.size(), static_cast<unsigned long long>(NumberOfThreads));

                    // example 1: the first two particles of the sector, 2 ps
                    const SimulationStateReport Report1 = ExampleAllAtomDynamicsOfSelectedGroupOfParticles(Particles, Context, { UniqueIdsInSector[0], UniqueIdsInSector[1] }, 1000);
                    printf("  example 1 (2 selected particles, all heavy atoms, 2 ps): %llu mobile atoms, temperature %.0f K, potential energy %.1f kcal/mol\n", static_cast<unsigned long long>(Report1.NumberOfMobileAtoms), Report1.TemperatureInKelvins, Report1.PotentialEnergy);

                    // example 2: every second particle of the sector, 1 ps
                    const set<UniqueIdUInt64Type> EverySecond = [&]{ set<UniqueIdUInt64Type> Result; for (UnsignedInt Index = 0; Index < UniqueIdsInSector.size(); Index += 2) Result.insert(UniqueIdsInSector[Index]); return Result; }();
                    const SimulationStateReport Report2 = ExampleAllAtomDynamicsOfPartOfParticlesFromChosenSector(Particles, Context, SectorX, SectorY, SectorZ, [&](const Particle& ParticleObject){ return EverySecond.contains(ParticleObject.ParticleUniqueId); }, 500);
                    printf("  example 2 (every second particle of the sector, all heavy atoms, 1 ps): %llu mobile atoms, temperature %.0f K\n", static_cast<unsigned long long>(Report2.NumberOfMobileAtoms), Report2.TemperatureInKelvins);

                    // example 3: the whole sector as rigid bodies, 0.5 ns
                    const RigidBodiesStateReport Report3 = ExampleRigidBodyBrownianDynamicsOfPartOfParticlesFromChosenSector(Particles, Context, SectorX, SectorY, SectorZ, [](const Particle&){ return true; }, 500);
                    printf("  example 3 (whole sector, rigid bodies with rotation, 0.5 ns): potential energy %.1f kcal/mol, largest force on a body %.2f kcal/mol/A\n", Report3.PotentialEnergy, Report3.LargestForceOnBody);

                    // example 4: the first two particles as one machine, 20 ps
                    const SimulationStateReport Report4 = ExampleCoarseGrainedDynamicsOfMachineBuiltFromParticles(Particles, Context, { UniqueIdsInSector[0], UniqueIdsInSector[1] }, 2000);
                    printf("  example 4 (2 particles as one machine, one bead per residue, 20 ps): %llu beads, temperature %.0f K\n", static_cast<unsigned long long>(Report4.NumberOfMobileAtoms), Report4.TemperatureInKelvins);
                    return;
                }
        printf("Molecular dynamics examples: no sector with at least two particles with atoms was found\n");
    }
}
