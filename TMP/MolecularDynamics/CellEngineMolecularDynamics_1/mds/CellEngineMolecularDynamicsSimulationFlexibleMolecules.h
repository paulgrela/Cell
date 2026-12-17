
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_FLEXIBLE_MOLECULES_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_FLEXIBLE_MOLECULES_H

// MOLECULAR DYNAMICS OF FLEXIBLE MOLECULES - classes 1 and 2 of the three simulation classes
//
// CLASS 1: CellEngineAllAtomMolecularDynamicsSimulation - every heavy atom moves.
//   WHEN: one particle or a few particles for picoseconds to nanoseconds, where the positions of single atoms matter:
//     - before a chemical reaction: do the reacting atoms of two particles really come close enough?
//     - relaxation of a particle after it was created, moved or joined with another one by a reaction,
//     - internal motions of one molecular machine.
//   COST: time step 2 fs, so 1 ns = 500 000 steps. A ribosome (about 150 000 heavy atoms) is possible, but only for short times.
//   Particle kinds with a registered force field file (AMBER) have hydrogen atoms and no constraints of bond lengths: use a time step of 1 fs for them.
//
// CLASS 2: CellEngineCoarseGrainedMolecularDynamicsSimulation - one bead per amino acid or nucleotide.
//   WHEN: large machines (ribosome, RNA polymerase with DNA, degradosome) and long times: about 8-20 times fewer particles, 5 times longer time step (10 fs),
//         and smoother motion, together two to three orders of magnitude more simulated time for the same computer time. Atoms are moved together with their bead.
//   WEAK POINT: short double helices of DNA or RNA standing alone (10 base pairs have only 1 native contact per bead; they stay together but fluctuate by 2-3 A).
//         Use class 1 for them.
//
// Both classes are the same engine (FlexibleMoleculesSimulation) working on a MolecularDynamicsSystem built in two different ways.
//
// INTEGRATOR: Langevin dynamics, "BAOAB" splitting of Leimkuhler and Matthews (Appl. Math. Res. Express 2013:34). Water is implicit: its friction and its random
// kicks are the thermostat. With friction 0 the integrator is the velocity Verlet algorithm (constant energy) - used by the tests to check the forces.

#include <memory>

#include "CellEngineMolecularDynamicsSimulationTypes.h"
#include "CellEngineMolecularDynamicsSimulationForceEngine.h"
#include "CellEngineMolecularDynamicsSimulationSystemBuilder.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecution.h"

namespace CellEngineMDS
{
    struct FlexibleSimulationParameters
    {
        MDSRealType TimeStepInPicoseconds{ 0.002 };
        // collision frequency of the Langevin thermostat [1/ps]: 1-5 = fast exploration of shapes (the usual choice with implicit water); about 50 = friction of real water; 0 = no thermostat
        MDSRealType FrictionPerPicosecond{ 2.0 };
        UnsignedInt RandomSeed{ 20261116 };
        NonbondedParameters Nonbonded{};
    };

    struct SimulationStateReport
    {
        UnsignedInt NumberOfStepsDone{ 0 };
        UnsignedInt NumberOfMobileAtoms{ 0 };
        MDSRealType KineticEnergy{ 0 };
        MDSRealType PotentialEnergy{ 0 };
        MDSRealType TemperatureInKelvins{ 0 };
        PotentialEnergyTerms PotentialEnergyTermsValues{};
    };

    class FlexibleMoleculesSimulation
    {
    public:
        FlexibleMoleculesSimulation(std::shared_ptr<MolecularDynamicsSystem> SystemParam, const CellEnvironment& EnvironmentParam, const FlexibleSimulationParameters& ParametersParam, std::shared_ptr<ParallelExecutionContext> ParallelParam);
        virtual ~FlexibleMoleculesSimulation() = default;
    public:
        // All public functions are collective when several processes work together: every process calls the same functions in the same order.

        // random velocities with the Maxwell-Boltzmann distribution of the given temperature (0 = temperature of the cell environment)
        void AssignVelocities(MDSRealType TemperatureInKelvins = 0);
        // removes overlaps of atoms before dynamics (steepest descent with adaptive step); returns the number of steps done
        UnsignedInt MinimizeEnergy(UnsignedInt MaximalNumberOfSteps, MDSRealType MaximalForceToStop = 10.0);
        void RunSteps(UnsignedInt NumberOfSteps);
        [[nodiscard]] SimulationStateReport GetStateReport();
    public:
        [[nodiscard]] const MolecularDynamicsSystem& GetSystem() const { return *System; }
        [[nodiscard]] std::shared_ptr<MolecularDynamicsSystem> GetSystemPointer() const { return System; }
        [[nodiscard]] MolecularDynamicsForceEngine& GetForceEngine() { return *ForceEngine; }
        [[nodiscard]] const std::vector<Vector3>& GetForces() const { return Forces; }
        [[nodiscard]] UnsignedInt GetNumberOfStepsDone() const { return NumberOfStepsDone; }
        // forces at the current positions (builds the lists of neighbors when needed); called automatically by RunSteps
        void ComputeForcesNow();
    private:
        void SynchronizePositionsAndUpdateLists(MDSRealType LocalMaximalDisplacementSquared);
        [[nodiscard]] MDSRealType ComputeLocalMaximalDisplacementSquared() const;
    protected:
        std::shared_ptr<MolecularDynamicsSystem> System;
        CellEnvironment Environment;
        FlexibleSimulationParameters Parameters;
        std::shared_ptr<ParallelExecutionContext> Parallel;
        std::unique_ptr<MolecularDynamicsForceEngine> ForceEngine;
    private:
        std::vector<Vector3> Forces;
        PotentialEnergyTerms EnergiesOfOwnedAtoms{};
        bool ForcesAreCurrent{ false };
        UnsignedInt NumberOfStepsDone{ 0 };
    };

    // CLASS 1. The constructor receives everything from outside (dependency injection): where the particles are (Provider), how topologies are built and remembered
    // (Builder, shared by all simulations of the program), the conditions in the cell, the parameters and the threads / processes to use.
    class CellEngineAllAtomMolecularDynamicsSimulation final : public FlexibleMoleculesSimulation
    {
    public:
        CellEngineAllAtomMolecularDynamicsSimulation(IParticlesProvider& ProviderParam, MolecularDynamicsSystemBuilder& BuilderParam, const CellEnvironment& EnvironmentParam, const FlexibleSimulationParameters& ParametersParam, std::shared_ptr<ParallelExecutionContext> ParallelParam)
            : FlexibleMoleculesSimulation(BuilderParam.BuildSystem(ProviderParam, MoleculeModelKind::StructureBasedAllHeavyAtoms), EnvironmentParam, ParametersParam, std::move(ParallelParam)), Provider(ProviderParam)
        {
        }
        // new positions of atoms go back to the CellEngine particles; the centers of the particles are recomputed
        void WriteResultsBackToParticles()
        {
            MolecularDynamicsSystemBuilder::WritePositionsBackToParticles(*System, Provider);
        }
    private:
        IParticlesProvider& Provider;
    };

    // CLASS 2
    class CellEngineCoarseGrainedMolecularDynamicsSimulation final : public FlexibleMoleculesSimulation
    {
    public:
        CellEngineCoarseGrainedMolecularDynamicsSimulation(IParticlesProvider& ProviderParam, MolecularDynamicsSystemBuilder& BuilderParam, const CellEnvironment& EnvironmentParam, const FlexibleSimulationParameters& ParametersParam, std::shared_ptr<ParallelExecutionContext> ParallelParam)
            : FlexibleMoleculesSimulation(BuilderParam.BuildSystem(ProviderParam, MoleculeModelKind::StructureBasedOneBeadPerResidue), EnvironmentParam, ParametersParam, std::move(ParallelParam)), Provider(ProviderParam)
        {
        }
        void WriteResultsBackToParticles()
        {
            MolecularDynamicsSystemBuilder::WritePositionsBackToParticles(*System, Provider);
        }
        // recommended parameters: 10 fs time step
        static FlexibleSimulationParameters GetRecommendedParameters()
        {
            FlexibleSimulationParameters Parameters;
            Parameters.TimeStepInPicoseconds = 0.010;
            Parameters.FrictionPerPicosecond = 1.0;
            return Parameters;
        }
    private:
        IParticlesProvider& Provider;
    };
}

#endif
