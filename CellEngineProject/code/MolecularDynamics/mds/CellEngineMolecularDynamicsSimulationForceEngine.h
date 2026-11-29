
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_FORCE_ENGINE_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_FORCE_ENGINE_H

// COMPUTATION OF FORCES - the part shared by all three simulation classes.
//
// MolecularDynamicsForceEngine owns: the tables of pair interactions, the lists of neighbors, and the division of atoms between processes and threads.
// For every atom owned by the calling thread it adds up:
//   bonds, angles, dihedral angles, native contacts, 1-4 pairs        - listed explicitly in the MolecularDynamicsSystem,
//   short range repulsion / Lennard-Jones with atoms on the list of neighbors,
//   screened electrostatics with charged atoms on the second list of neighbors (only charged atoms are on it, so its longer cutoff is cheap),
//   the wall of the confinement box.
// All cutoffs are "force shifted": both the energy and the force go smoothly to zero at the cutoff, so energy is conserved.

#include <memory>
#include <vector>

#include "CellEngineMolecularDynamicsSimulationTypes.h"
#include "CellEngineMolecularDynamicsSimulationNeighborList.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecution.h"
#include "CellEngineMolecularDynamicsSimulationForceFieldParameters.h"
#include "CellEngineMolecularDynamicsSimulationEnvironmentConstants.h"

namespace CellEngineMDS
{
    // V(r) = C12 / r^12 - C6 / r^6, shifted so that V and the force are zero at the cutoff; below InnerDistance V continues as a straight line (finite force for overlapping atoms)
    struct PairInteractionEntry
    {
        MDSRealType C12{ 0 }, C6{ 0 };
        MDSRealType Cutoff{ 0 }, CutoffSquared{ 0 };
        MDSRealType EnergyAtCutoff{ 0 }, ForceAtCutoff{ 0 };
        MDSRealType InnerDistance{ 0 }, InnerDistanceSquared{ 0 }, EnergyAtInnerDistance{ 0 }, ForceAtInnerDistance{ 0 };

        // Energy and Force / r (the force on the first atom is ForceDividedByDistance * (Position1 - Position2)); call only when DistanceSquared < CutoffSquared
        void Evaluate(const MDSRealType DistanceSquared, MDSRealType& Energy, MDSRealType& ForceDividedByDistance) const
        {
            const MDSRealType Distance = std::sqrt(DistanceSquared);
            if (DistanceSquared < InnerDistanceSquared)
            {
                Energy = EnergyAtInnerDistance + ForceAtInnerDistance * (InnerDistance - Distance);
                ForceDividedByDistance = ForceAtInnerDistance / (Distance > 1e-6 ? Distance : 1e-6);
                return;
            }
            const MDSRealType Inverse2 = 1.0 / DistanceSquared;
            const MDSRealType Inverse6 = Inverse2 * Inverse2 * Inverse2;
            Energy = (C12 * Inverse6 - C6) * Inverse6 - EnergyAtCutoff + (Distance - Cutoff) * ForceAtCutoff;
            ForceDividedByDistance = (12.0 * C12 * Inverse6 - 6.0 * C6) * Inverse6 * Inverse2 - ForceAtCutoff / Distance;
        }
    };

    PairInteractionEntry MakePairInteractionEntry(MDSRealType C12, MDSRealType C6, MDSRealType Cutoff, MDSRealType InnerDistance, bool ShiftAtCutoff);

    // electrostatic potential of two unit charges u(r) in the implicit solvent
    struct ElectrostaticsEvaluator
    {
        ElectrostaticsModelKind Model{ ElectrostaticsModelKind::None };
        MDSRealType Prefactor{ 0 };            // 332.06 / eps  or  332.06 / slope
        MDSRealType InverseDebyeLength{ 0 };
        MDSRealType Cutoff{ 0 }, CutoffSquared{ 0 };
        MDSRealType PotentialAtCutoff{ 0 }, DerivativeAtCutoff{ 0 };
        MDSRealType MinimalDistance{ 1.0 };

        void ComputeUnitPotential(const MDSRealType Distance, MDSRealType& Potential, MDSRealType& Derivative) const
        {
            const MDSRealType Screening = InverseDebyeLength > 0 ? std::exp(-InverseDebyeLength * Distance) : 1.0;
            if (Model == ElectrostaticsModelKind::DistanceDependentDielectric)
            {
                Potential = Prefactor * Screening / (Distance * Distance);
                Derivative = -Potential * (2.0 / Distance + InverseDebyeLength);
            }
            else
            {
                Potential = Prefactor * Screening / Distance;
                Derivative = -Potential * (1.0 / Distance + InverseDebyeLength);
            }
        }
        // interaction of the charges with the product ChargeProduct, shifted to zero at the cutoff (Shifted = true) or not shifted (1-4 pairs)
        void Evaluate(const MDSRealType ChargeProduct, const MDSRealType DistanceSquared, const bool Shifted, MDSRealType& Energy, MDSRealType& ForceDividedByDistance) const
        {
            MDSRealType Distance = std::sqrt(DistanceSquared);
            if (Distance < MinimalDistance)
                Distance = MinimalDistance;
            MDSRealType Potential, Derivative;
            ComputeUnitPotential(Distance, Potential, Derivative);
            if (Shifted == true)
            {
                Energy = ChargeProduct * (Potential - PotentialAtCutoff - (Distance - Cutoff) * DerivativeAtCutoff);
                ForceDividedByDistance = ChargeProduct * (DerivativeAtCutoff - Derivative) / Distance;
            }
            else
            {
                Energy = ChargeProduct * Potential;
                ForceDividedByDistance = -ChargeProduct * Derivative / Distance;
            }
        }
    };

    class MolecularDynamicsForceEngine
    {
    public:
        // WholeMoleculesBelongToOneThread = true for rigid bodies: a molecule is never divided between threads or processes and atoms of one molecule do not interact
        MolecularDynamicsForceEngine(std::shared_ptr<const MolecularDynamicsSystem> SystemParam, const CellEnvironment& EnvironmentParam, const NonbondedParameters& ParametersParam, std::shared_ptr<ParallelExecutionContext> ParallelParam, bool WholeMoleculesBelongToOneThreadParam, bool ConfineAtomsParam);
    public:
        [[nodiscard]] const std::vector<UnsignedInt>& GetProcessBoundaries() const { return ProcessBoundaries; }
        [[nodiscard]] const std::vector<UnsignedInt>& GetThreadBoundaries() const { return ThreadBoundaries; }
        [[nodiscard]] UnsignedInt GetFirstOwnedAtom() const { return ProcessBoundaries[Parallel->Processes->GetIndexOfThisProcess()]; }
        [[nodiscard]] UnsignedInt GetEndOwnedAtom() const { return ProcessBoundaries[Parallel->Processes->GetIndexOfThisProcess() + 1]; }
        [[nodiscard]] const std::vector<Vector3>& GetPositionsWhenListsWereBuilt() const { return PositionsWhenListsWereBuilt; }
        [[nodiscard]] const ElectrostaticsEvaluator& GetElectrostatics() const { return Electrostatics; }
        [[nodiscard]] MDSRealType GetShortRangeCutoff() const { return ShortRangeCutoff; }
        [[nodiscard]] UnsignedInt GetNumberOfListRebuilds() const { return NumberOfListRebuilds; }
    public:
        // THE NEXT THREE FUNCTIONS ARE COLLECTIVE: every process of the group calls them at the same moment with the same (complete) positions.
        // LocalMaximalDisplacementSquared: the largest squared displacement of an atom owned by this process since the lists were built (any negative number forces a rebuild)
        [[nodiscard]] bool MustNeighborListsBeRebuilt(MDSRealType LocalMaximalDisplacementSquared);
        // new division of atoms between processes balanced by the estimated cost; returns the current division when it is still good enough
        [[nodiscard]] std::vector<UnsignedInt> ComputeNewProcessBoundaries(const std::vector<Vector3>& Positions);
        void RebuildNeighborLists(const std::vector<Vector3>& Positions, const std::vector<UnsignedInt>& NewProcessBoundaries);
    public:
        // forces on the atoms owned by this process (Forces of other atoms are not touched) and the part of the potential energy that belongs to these atoms
        void ComputeForces(const std::vector<Vector3>& Positions, std::vector<Vector3>& Forces, PotentialEnergyTerms& EnergiesOfOwnedAtoms);
        // the same for one continuous range of atoms inside the range of thread ThreadIndex (used by tests and by ComputeForces)
        void ComputeForcesOfThread(UnsignedInt ThreadIndex, const std::vector<Vector3>& Positions, std::vector<Vector3>& Forces, PotentialEnergyTerms& Energies) const;
    private:
        void BuildPairTables();
        void BuildListsOfTermsOfAtoms();
        void BuildGrids(const std::vector<Vector3>& Positions);
    private:
        std::shared_ptr<const MolecularDynamicsSystem> System;
        CellEnvironment Environment;
        NonbondedParameters Parameters;
        std::shared_ptr<ParallelExecutionContext> Parallel;
        bool WholeMoleculesBelongToOneThread;
        bool ConfineAtoms;
    private:
        UnsignedInt NumberOfTypes{ 0 };
        std::vector<PairInteractionEntry> IntermolecularTable;     // NumberOfTypes x NumberOfTypes
        std::vector<PairInteractionEntry> LennardJonesTable;       // used inside molecules described by force field files
        std::vector<PairInteractionEntry> IntramolecularRepulsion; // per molecule (structure based models)
        ElectrostaticsEvaluator Electrostatics;
        MDSRealType ShortRangeCutoff{ 0 };
    private:
        IndexLists BondsOfAtoms, AnglesOfAtoms, PeriodicDihedralsOfAtoms, HarmonicDihedralsOfAtoms, NativeContactsOfAtoms, ScaledPairsOfAtoms;
        struct CosineAndSine
        {
            MDSRealType Cosine, Sine;
        };
        std::vector<CosineAndSine> PeriodicDihedralPhases;         // cos and sin of the phase of every periodic dihedral term
        std::vector<std::uint8_t> IsCharged;
        std::vector<AtomIndexType> ChargedAtoms;
        std::vector<UnsignedInt> AllowedCuts;
    private:
        UniformCellGrid ShortRangeGrid, ElectrostaticsGrid;
        std::vector<UnsignedInt> ProcessBoundaries, ThreadBoundaries;
        std::vector<NeighborListSegment> ShortRangeSegments, ElectrostaticsSegments;
        std::vector<Vector3> PositionsWhenListsWereBuilt;
        std::vector<UnsignedInt> PrefixWeights;
        bool ListsAreValid{ false };
        bool GridsAreCurrent{ false };
        UnsignedInt NumberOfListRebuilds{ 0 };
    };
}

#endif
