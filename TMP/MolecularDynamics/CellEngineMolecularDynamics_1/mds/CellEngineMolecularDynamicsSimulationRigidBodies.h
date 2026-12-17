
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_RIGID_BODIES_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_RIGID_BODIES_H

// BROWNIAN DYNAMICS OF RIGID BODIES - class 3 of the three simulation classes
//
// CLASS 3: CellEngineRigidBodyBrownianDynamicsSimulation - every particle (or assembly of particles) is one rigid body made of all its atoms.
//   WHEN: a whole crowded sector (or several sectors) with tens to thousands of particles, for nanoseconds to microseconds:
//     - diffusion in the crowd WITH ROTATION: particles move and turn, collide with their real atomic shapes and feel the charges of their neighbors,
//     - bringing two particles together in the right orientation before a reaction (which atoms face each other),
//     - packing and relaxation of a sector after particles were added or removed.
//   WHY IT IS FAST: no internal forces are computed, atoms of one body do not interact, and the time step is about 1 ps - 500 times longer than in all-atom dynamics.
//
// The model is the one used for the cytoplasm of E. coli by McGuffee and Elcock (PLoS Comput. Biol. 6:e1000694, 2010): rigid atomic models of macromolecules,
// screened electrostatics, short range repulsion (optionally with weak attraction), no hydrodynamic interactions.
//
// EQUATIONS (Ermak and McCammon, J. Chem. Phys. 69:1352, 1978, for a rigid body with translation and rotation):
//   shift of the center  = Dt / (kB T) * Force  * dt + random vector with variance 2 Dt dt per axis
//   rotation vector      = Dr / (kB T) * Torque * dt + random vector with variance 2 Dr dt per axis
// Dt and Dr are the Stokes-Einstein diffusion coefficients of a sphere with the hydrodynamic radius of the body in the solvent of the cell.

#include <memory>

#include "CellEngineMolecularDynamicsSimulationTypes.h"
#include "CellEngineMolecularDynamicsSimulationForceEngine.h"
#include "CellEngineMolecularDynamicsSimulationSystemBuilder.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecution.h"

namespace CellEngineMDS
{
    struct RigidBodySimulationParameters
    {
        MDSRealType TimeStepInPicoseconds{ 1.0 };
        UnsignedInt RandomSeed{ 20261116 };
        MDSRealType ViscosityRelativeToWater{ 0.0 };           // 0 = CellEnvironment::SolventViscosityRelativeToWaterWhenCrowdersAreExplicit
        MDSRealType HydrationLayerThickness{ 1.5 };            // hydrodynamic radius = sqrt(5/3) * radius of gyration + this [A]
        MDSRealType MaximalDriftPerStep{ 0.5 };                // [A] the part of the shift caused by forces is limited (strong overlaps are removed gradually instead of exploding)
        MDSRealType MaximalRotationDriftPerStep{ 0.05 };       // [rad]
        bool ThermalMotion{ true };                            // false = only forces move the bodies (used to relax overlaps)
        NonbondedParameters Nonbonded{};

        // In one step of 1 ps an atom on the surface of a body moves about 0.3 A, much more than in molecular dynamics (0.01 A), so the lists of neighbors
        // get a wider margin here; with the 1.5 A used for flexible molecules they would have to be built again in almost every step.
        RigidBodySimulationParameters()
        {
            Nonbonded.NeighborListSkin = 6.0;
        }
    };

    struct RigidBodyState
    {
        Vector3 Center{};
        Quaternion Orientation{};
    };

    static_assert(sizeof(RigidBodyState) == 7 * sizeof(MDSRealType), "RigidBodyState is sent by MPI as 7 real numbers");

    struct RigidBodyProperties
    {
        MDSRealType Mass{ 0 };
        MDSRealType RadiusOfGyration{ 0 };
        MDSRealType HydrodynamicRadius{ 0 };
        MDSRealType TranslationalDiffusionCoefficient{ 0 }; // A^2 / ps
        MDSRealType RotationalDiffusionCoefficient{ 0 };    // rad^2 / ps
    };

    struct RigidBodiesStateReport
    {
        UnsignedInt NumberOfStepsDone{ 0 };
        MDSRealType PotentialEnergy{ 0 };
        PotentialEnergyTerms PotentialEnergyTermsValues{};
        MDSRealType LargestForceOnBody{ 0 };
        UnsignedInt NumberOfLimitedMovesInLastStep{ 0 };
    };

    class RigidBodiesSimulation
    {
    public:
        // the system must be built with the model MoleculeModelKind::RigidBody
        RigidBodiesSimulation(std::shared_ptr<MolecularDynamicsSystem> SystemParam, const CellEnvironment& EnvironmentParam, const RigidBodySimulationParameters& ParametersParam, std::shared_ptr<ParallelExecutionContext> ParallelParam);
        virtual ~RigidBodiesSimulation() = default;
    public:
        // collective functions (see FlexibleMoleculesSimulation)
        void RunSteps(UnsignedInt NumberOfSteps);
        // moves the bodies only by forces until no body is pushed by more than MaximalForceToStop [kcal/mol/A] or the number of steps is reached; returns the number of steps done
        UnsignedInt RelaxOverlaps(UnsignedInt MaximalNumberOfSteps, MDSRealType MaximalForceToStop = 5.0);
        [[nodiscard]] RigidBodiesStateReport GetStateReport();
    public:
        [[nodiscard]] const MolecularDynamicsSystem& GetSystem() const { return *System; }
        [[nodiscard]] std::shared_ptr<MolecularDynamicsSystem> GetSystemPointer() const { return System; }
        [[nodiscard]] const std::vector<RigidBodyState>& GetStates() const { return States; }
        [[nodiscard]] const std::vector<RigidBodyProperties>& GetProperties() const { return Properties; }
        [[nodiscard]] MolecularDynamicsForceEngine& GetForceEngine() { return *ForceEngine; }
        [[nodiscard]] const std::vector<Vector3>& GetForcesOnAtoms() const { return Forces; }
        // total force and torque (around the center) acting on one body, from the current forces on its atoms
        void ComputeForceAndTorqueOnBody(UnsignedInt Body, Vector3& Force, Vector3& Torque) const;
        void ComputeForcesNow();
        // changes the pose of a body directly (for tests and for placing particles); positions of its atoms are updated
        void SetStateOfBody(UnsignedInt Body, const RigidBodyState& NewState);
    private:
        void ComputePositionsOfAtomsOfBody(UnsignedInt Body);
        void SynchronizeStatesAndUpdateLists(MDSRealType LocalMaximalDisplacementSquared);
        [[nodiscard]] std::vector<UnsignedInt> ConvertAtomBoundariesToBodyBoundaries(const std::vector<UnsignedInt>& AtomBoundaries) const;
        void MakeStep(bool ThermalMotion, MDSRealType& LargestForce, UnsignedInt& NumberOfLimitedMoves);
    protected:
        std::shared_ptr<MolecularDynamicsSystem> System;
        CellEnvironment Environment;
        RigidBodySimulationParameters Parameters;
        std::shared_ptr<ParallelExecutionContext> Parallel;
        std::unique_ptr<MolecularDynamicsForceEngine> ForceEngine;
    private:
        std::vector<RigidBodyState> States;
        std::vector<RigidBodyProperties> Properties;
        std::vector<Vector3> CoordinatesInBodyFrames; // for every atom: position relative to the center of mass of its body at orientation (1, 0, 0, 0)
        std::vector<Vector3> Forces;
        PotentialEnergyTerms EnergiesOfOwnedAtoms{};
        bool ForcesAreCurrent{ false };
        UnsignedInt NumberOfStepsDone{ 0 };
        MDSRealType LargestForceInLastStep{ 0 };
        UnsignedInt NumberOfLimitedMovesInLastStep{ 0 };
    };

    // CLASS 3
    class CellEngineRigidBodyBrownianDynamicsSimulation final : public RigidBodiesSimulation
    {
    public:
        CellEngineRigidBodyBrownianDynamicsSimulation(IParticlesProvider& ProviderParam, MolecularDynamicsSystemBuilder& BuilderParam, const CellEnvironment& EnvironmentParam, const RigidBodySimulationParameters& ParametersParam, std::shared_ptr<ParallelExecutionContext> ParallelParam)
            : RigidBodiesSimulation(BuilderParam.BuildSystem(ProviderParam, MoleculeModelKind::RigidBody), EnvironmentParam, ParametersParam, std::move(ParallelParam)), Provider(ProviderParam)
        {
        }
        void WriteResultsBackToParticles()
        {
            MolecularDynamicsSystemBuilder::WritePositionsBackToParticles(*System, Provider);
        }
    private:
        IParticlesProvider& Provider;
    };
}

#endif
