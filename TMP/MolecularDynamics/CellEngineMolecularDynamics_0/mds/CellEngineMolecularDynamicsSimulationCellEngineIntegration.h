
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_CELL_ENGINE_INTEGRATION_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_CELL_ENGINE_INTEGRATION_H

// HOW CELLENGINE CALLS THE MOLECULAR DYNAMICS - ready functions for the three typical situations.
//
// This is the ONLY file of the module that includes CellEngine headers (CellEngineParticle.h, CellEngineTypes.h). It was compiled against the branch
// FullAtomSimulation. Everything here is short: the functions only connect particles of the cell (by pointers) with the simulation classes.
// Copy and change them freely - they are examples of use, the real work is done by the classes they call.
//
// Objects that should live as long as the program (create them once, for example as members of the simulation space class):
//   CellEnvironment                Environment = CreateCellEnvironmentOfJCVISyn3A();
//   MolecularDynamicsSystemBuilder Builder(Environment);                      // remembers native structures of particle kinds
//   auto                           Parallel = ParallelExecutionContext::Create(NumberOfThreads);   // the threads are created once and reused
//
// IMPORTANT: while one of these functions runs, the particles given to it must not be added, removed or moved by other threads.

#include <memory>
#include <vector>
#include <cstring>

#include "CellEngineTypes.h"
#include "CellEngineParticle.h"

#include "CellEngineMolecularDynamicsSimulationRigidBodies.h"
#include "CellEngineMolecularDynamicsSimulationSystemBuilder.h"
#include "CellEngineMolecularDynamicsSimulationParticlesProvider.h"
#include "CellEngineMolecularDynamicsSimulationFlexibleMolecules.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecution.h"

namespace CellEngineMDS
{
    using CellEngineParticlesProvider = ParticlesProviderForCellEngineParticles<Particle>;

    // The native structure of a particle kind (ParticleKind::ListOfAtoms) - call once for every kind after the kinds are loaded. Without it the first
    // particle of the kind that takes part in a simulation defines the native structure.
    inline void RegisterNativeStructureOfParticleKind(MolecularDynamicsSystemBuilder& Builder, const UnsignedInt ParticleKindId, const ListOfAtomsType& AtomsOfParticleKind)
    {
        std::vector<AtomInputData> Atoms;
        Atoms.reserve(AtomsOfParticleKind.size());
        for (const auto& AtomObject : AtomsOfParticleKind)
        {
            AtomInputData Atom;
            CopyNameToFixedArray(Atom.Name, AtomObject.Name);
            CopyNameToFixedArray(Atom.ResidueName, AtomObject.ResName);
            CopyNameToFixedArray(Atom.Chain, AtomObject.Chain);
            Atom.Position = { static_cast<MDSRealType>(AtomObject.X), static_cast<MDSRealType>(AtomObject.Y), static_cast<MDSRealType>(AtomObject.Z) };
            Atoms.push_back(Atom);
        }
        Builder.RegisterReferenceStructureForParticleKind(ParticleKindId, std::move(Atoms));
    }

    // SITUATION 1 - A WHOLE CROWDED SECTOR (class 3: rigid body Brownian dynamics).
    // All particles of the sector that have atoms diffuse, rotate and collide for NumberOfSteps * 1 ps; their atoms and centers are updated.
    // ParticlesInSector is Particles[SectorX][SectorY][SectorZ].Particles. SectorMinimum / SectorMaximum are the corners of the sector in angstroms.
    // Use it instead of (or after) the random diffusion step when orientations of particles matter, and to remove overlaps after particles were inserted.
    inline RigidBodiesStateReport SimulateSectorWithRigidBodyBrownianDynamics(ParticlesDetailedContainer<Particle>& ParticlesInSector, const Vector3& SectorMinimum, const Vector3& SectorMaximum, MolecularDynamicsSystemBuilder& Builder, const CellEnvironment& Environment, const std::shared_ptr<ParallelExecutionContext>& Parallel, const UnsignedInt NumberOfSteps, const bool RemoveOverlapsFirst = true, RigidBodySimulationParameters Parameters = {})
    {
        CellEngineParticlesProvider Provider;
        Provider.AddAllParticlesFromSector(ParticlesInSector);
        Parameters.Nonbonded.Confinement.Enabled = true;
        Parameters.Nonbonded.Confinement.Minimum = SectorMinimum;
        Parameters.Nonbonded.Confinement.Maximum = SectorMaximum;
        CellEngineRigidBodyBrownianDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
        if (RemoveOverlapsFirst == true)
            Simulation.RelaxOverlaps(500);
        Simulation.RunSteps(NumberOfSteps);
        Simulation.WriteResultsBackToParticles();
        return Simulation.GetStateReport();
    }

    // SITUATION 2 - ONE OR A FEW PARTICLES WITH ALL ATOMS (class 1), for example two particles just before a chemical reaction.
    // MobileParticles move with all their heavy atoms; FrozenNeighbors do not move but push and attract the mobile ones (the rest of the crowd around).
    // NumberOfSteps * 2 fs of dynamics at the temperature of the cell.
    inline SimulationStateReport SimulateParticlesWithAllAtomMolecularDynamics(const std::vector<Particle*>& MobileParticles, const std::vector<Particle*>& FrozenNeighbors, MolecularDynamicsSystemBuilder& Builder, const CellEnvironment& Environment, const std::shared_ptr<ParallelExecutionContext>& Parallel, const UnsignedInt NumberOfSteps, const FlexibleSimulationParameters& Parameters = {})
    {
        CellEngineParticlesProvider Provider;
        for (Particle* ParticlePointer : MobileParticles)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::Mobile);
        for (Particle* ParticlePointer : FrozenNeighbors)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::FrozenEnvironment);
        CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
        Simulation.MinimizeEnergy(200);
        Simulation.AssignVelocities();
        Simulation.RunSteps(NumberOfSteps);
        Simulation.WriteResultsBackToParticles();
        return Simulation.GetStateReport();
    }

    // SITUATION 3 - A LARGE MOLECULAR MACHINE (class 2: one bead per amino acid or nucleotide), for example a ribosome built from many particles.
    // ParticlesOfMachine are simulated as ONE molecule (bonds and native contacts are built also between the particles), in the given order:
    // nucleotides of one chain must follow each other in the order of the chain. NumberOfSteps * 10 fs of dynamics.
    inline SimulationStateReport SimulateMachineWithCoarseGrainedMolecularDynamics(const std::vector<Particle*>& ParticlesOfMachine, const std::vector<Particle*>& FrozenNeighbors, MolecularDynamicsSystemBuilder& Builder, const CellEnvironment& Environment, const std::shared_ptr<ParallelExecutionContext>& Parallel, const UnsignedInt NumberOfSteps)
    {
        CellEngineParticlesProvider Provider;
        Provider.AddParticlesAsOneAssembly(ParticlesOfMachine, ParticleRoleInSimulation::Mobile);
        for (Particle* ParticlePointer : FrozenNeighbors)
            Provider.AddParticle(ParticlePointer, ParticleRoleInSimulation::FrozenEnvironment);
        CellEngineCoarseGrainedMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, CellEngineCoarseGrainedMolecularDynamicsSimulation::GetRecommendedParameters(), Parallel);
        Simulation.MinimizeEnergy(200);
        Simulation.AssignVelocities();
        Simulation.RunSteps(NumberOfSteps);
        Simulation.WriteResultsBackToParticles();
        return Simulation.GetStateReport();
    }

    // FOR THE FUTURE REACTION RULE "critical atoms of two particles must be close": the smallest distance between an atom named AtomName1 of the first
    // particle and an atom named AtomName2 of the second one (for example "OG" of a serine and "PG" of ATP). Returns a negative number when a name is absent.
    inline MDSRealType GetSmallestDistanceBetweenNamedAtomsOfTwoParticles(const Particle& Particle1, const char* AtomName1, const Particle& Particle2, const char* AtomName2)
    {
        MDSRealType SmallestDistanceSquared = -1.0;
        for (const auto& Atom1 : Particle1.ListOfAtoms)
            if (std::strncmp(Atom1.Name, AtomName1, sizeof(Atom1.Name)) == 0)
                for (const auto& Atom2 : Particle2.ListOfAtoms)
                    if (std::strncmp(Atom2.Name, AtomName2, sizeof(Atom2.Name)) == 0)
                    {
                        const MDSRealType DX = Atom1.X - Atom2.X, DY = Atom1.Y - Atom2.Y, DZ = Atom1.Z - Atom2.Z;
                        const MDSRealType DistanceSquared = DX * DX + DY * DY + DZ * DZ;
                        if (SmallestDistanceSquared < 0 || DistanceSquared < SmallestDistanceSquared)
                            SmallestDistanceSquared = DistanceSquared;
                    }
        return SmallestDistanceSquared < 0 ? -1.0 : std::sqrt(SmallestDistanceSquared);
    }
}

#endif
