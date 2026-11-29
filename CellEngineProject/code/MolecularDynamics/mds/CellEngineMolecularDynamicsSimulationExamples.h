
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_EXAMPLES_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_EXAMPLES_H

// EXAMPLES OF USING MOLECULAR DYNAMICS INSIDE CELLENGINE (see CellEngineMolecularDynamicsSimulationExamples.cpp for the explanations)
//
// Every example works directly on the real container of CellEngine:   ParticlesContainer<Particle>& Particles   = Particles[SectorX][SectorY][SectorZ].Particles[UniqueId]
//
//   Example 1 - a selected group of particles given by their unique ids (all heavy atoms move), the particles around them are a frozen environment
//   Example 2 - a part of the particles of one chosen sector, chosen by any condition (all heavy atoms move), the rest of the sector is frozen
//   Example 3 - a part (or all) of the particles of one chosen sector as rigid bodies with rotation (Brownian dynamics), the rest of the sector is frozen
//   Example 4 - a molecular machine built from several particles, one bead per residue
//   Example 5 - example 1 computed by many MPI processes (leader and workers)
//
// Add CellEngineMolecularDynamicsSimulationExamples.cpp to the sources of CellEngineProject in CMakeLists.txt.

#include <memory>
#include <vector>
#include <functional>

#include "CellEngineTypes.h"
#include "CellEngineParticle.h"

#include "CellEngineMolecularDynamicsSimulationRigidBodies.h"
#include "CellEngineMolecularDynamicsSimulationSystemBuilder.h"
#include "CellEngineMolecularDynamicsSimulationFlexibleMolecules.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecution.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecutionMPI.h"
#include "CellEngineMolecularDynamicsSimulationEnvironmentConstants.h"

namespace CellEngineMDS
{
    // The three objects that every simulation needs. Create ONE object of this class for the whole program (for example as a member of
    // CellEngineFullAtomSimulationSpace): the threads are started once and the native structures of particle kinds are remembered between simulations.
    class LocalMolecularDynamicsContext
    {
    public:
        CellEnvironment Environment;
        MolecularDynamicsSystemBuilder Builder;
        std::shared_ptr<ParallelExecutionContext> Parallel;
    public:
        explicit LocalMolecularDynamicsContext(const UnsignedInt NumberOfThreads, const CellEnvironment& EnvironmentParam = CreateCellEnvironmentOfJCVISyn3A()) : Environment(EnvironmentParam), Builder(EnvironmentParam), Parallel(ParallelExecutionContext::Create(NumberOfThreads))
        {
        }
    };

    // ---- small tools used by the examples (useful also in your own code) ----

    // pointer to the particle with this unique id or nullptr; all sectors are searched because a unique id does not say in which sector the particle is
    [[nodiscard]] Particle* FindParticleInAllSectors(ParticlesContainer<Particle>& Particles, UniqueIdUInt64Type ParticleUniqueId);
    // particles (with atoms) that are not in SelectedParticles and whose surface is closer than Distance [A] to the surface of one of the selected particles;
    // the sectors of the selected particles and the 26 sectors around each of them are searched
    [[nodiscard]] std::vector<Particle*> FindParticlesAroundSelectedParticles(ParticlesContainer<Particle>& Particles, const std::vector<Particle*>& SelectedParticles, RealType Distance);
    // corners of a sector and of the whole simulation space in angstroms
    [[nodiscard]] Vector3 GetMinimumCornerOfSector(UnsignedInt SectorX, UnsignedInt SectorY, UnsignedInt SectorZ);
    [[nodiscard]] Vector3 GetMaximumCornerOfSector(UnsignedInt SectorX, UnsignedInt SectorY, UnsignedInt SectorZ);
    // After a simulation the center of a particle can be in another sector than the one whose map holds the particle. This function finds such particles ...
    [[nodiscard]] std::vector<ParticleToBeMovedFromOneSectorToAnotherSector> FindParticlesThatLeftTheirSectors(ParticlesContainer<Particle>& Particles, const std::vector<UniqueIdUInt64Type>& UniqueIdsOfMovedParticles);
    // ... and this one moves them between the maps of sectors in the same way as the diffusion of CellEngine does (use it when both sectors belong to this process)
    void TransferParticlesBetweenSectors(ParticlesContainer<Particle>& Particles, const std::vector<ParticleToBeMovedFromOneSectorToAnotherSector>& ListOfParticlesToChangeSectors);
    // native structures of the kinds of these particles are taken from ParticlesKindsManagerObject (ParticleKind::ListOfAtoms) when they have the same number of atoms
    void RegisterNativeStructuresOfKindsOfParticles(MolecularDynamicsSystemBuilder& Builder, const std::vector<Particle*>& ParticlesPointers);

    // ---- the examples ----

    SimulationStateReport ExampleAllAtomDynamicsOfSelectedGroupOfParticles(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, const std::vector<UniqueIdUInt64Type>& UniqueIdsOfSelectedParticles, UnsignedInt NumberOfSteps, RealType DistanceOfFrozenEnvironment = 12.0f);

    SimulationStateReport ExampleAllAtomDynamicsOfPartOfParticlesFromChosenSector(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, UnsignedInt SectorX, UnsignedInt SectorY, UnsignedInt SectorZ, const std::function<bool(const Particle&)>& IsParticleSelected, UnsignedInt NumberOfSteps);

    RigidBodiesStateReport ExampleRigidBodyBrownianDynamicsOfPartOfParticlesFromChosenSector(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, UnsignedInt SectorX, UnsignedInt SectorY, UnsignedInt SectorZ, const std::function<bool(const Particle&)>& IsParticleSelected, UnsignedInt NumberOfSteps);

    SimulationStateReport ExampleCoarseGrainedDynamicsOfMachineBuiltFromParticles(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, const std::vector<UniqueIdUInt64Type>& UniqueIdsOfPartsOfMachineInOrder, UnsignedInt NumberOfSteps);

    SimulationStateReport ExampleAllAtomDynamicsOfSelectedGroupOfParticlesOnManyMPIProcesses(ParticlesContainer<Particle>& Particles, LocalMolecularDynamicsContext& Context, MolecularDynamicsProcessTeam& Team, const std::vector<UniqueIdUInt64Type>& UniqueIdsOfSelectedParticles, UnsignedInt NumberOfSteps, RealType DistanceOfFrozenEnvironment = 12.0f);

    // runs examples 1 - 4 on the first sector that contains at least two particles with atoms and prints what happened
    void RunExamplesOfMolecularDynamicsInCellEngine(ParticlesContainer<Particle>& Particles, UnsignedInt NumberOfThreads);
}

#endif
