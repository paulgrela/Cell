
#include <algorithm>

#include "CellEngineMolecularDynamicsSimulationFlexibleMolecules.h"

using namespace std;

namespace CellEngineMDS
{
    FlexibleMoleculesSimulation::FlexibleMoleculesSimulation(shared_ptr<MolecularDynamicsSystem> SystemParam, const CellEnvironment& EnvironmentParam, const FlexibleSimulationParameters& ParametersParam, shared_ptr<ParallelExecutionContext> ParallelParam)
        : System(std::move(SystemParam)), Environment(EnvironmentParam), Parameters(ParametersParam), Parallel(std::move(ParallelParam))
    {
        ForceEngine = make_unique<MolecularDynamicsForceEngine>(System, Environment, Parameters.Nonbonded, Parallel, false, true);
        Forces.assign(System->GetNumberOfAtoms(), Vector3{});
        if (System->Velocities.size() != System->GetNumberOfAtoms())
            System->Velocities.assign(System->GetNumberOfAtoms(), Vector3{});
    }

    // Every process computes the velocities of ALL atoms: they are a function of (seed, atom number), so all processes get identical values without communication.
    void FlexibleMoleculesSimulation::AssignVelocities(const MDSRealType TemperatureInKelvins)
    {
        const MDSRealType ThermalEnergy = Units::BoltzmannConstantInKcalPerMolPerKelvin * (TemperatureInKelvins > 0 ? TemperatureInKelvins : Environment.TemperatureInKelvins);
        const UnsignedInt NumberOfAtoms = System->GetNumberOfAtoms(), NumberOfThreads = Parallel->Threads->GetNumberOfThreads();
        Parallel->Threads->RunOnAllThreads([&](const UnsignedInt ThreadIndex)
        {
            for (UnsignedInt Atom = NumberOfAtoms * ThreadIndex / NumberOfThreads; Atom < NumberOfAtoms * (ThreadIndex + 1) / NumberOfThreads; ++Atom)
            {
                if (System->Frozen[Atom] != 0)
                {
                    System->Velocities[Atom] = Vector3{};
                    continue;
                }
                MDSRealType G1, G2, G3;
                GenerateThreeGaussianRandomNumbers(Parameters.RandomSeed, Atom, NumberOfStepsDone, 77, G1, G2, G3);
                const MDSRealType Sigma = sqrt(ThermalEnergy * Units::AccelerationFromForceDividedByMass / System->Masses[Atom]);
                System->Velocities[Atom] = { Sigma * G1, Sigma * G2, Sigma * G3 };
            }
        });
    }

    MDSRealType FlexibleMoleculesSimulation::ComputeLocalMaximalDisplacementSquared() const
    {
        const vector<Vector3>& Reference = ForceEngine->GetPositionsWhenListsWereBuilt();
        if (Reference.size() != System->GetNumberOfAtoms())
            return -1.0;
        MDSRealType Maximum = 0;
        for (UnsignedInt Atom = ForceEngine->GetFirstOwnedAtom(); Atom < ForceEngine->GetEndOwnedAtom(); ++Atom)
            Maximum = max(Maximum, LengthSquared(System->Positions[Atom] - Reference[Atom]));
        return Maximum;
    }

    // After the atoms of every process have moved: (1) all processes receive all new positions, (2) if some atom moved too far the lists of neighbors are rebuilt,
    // and at that moment the division of atoms between processes may change - then the velocities of all atoms are exchanged first, using the old division.
    void FlexibleMoleculesSimulation::SynchronizePositionsAndUpdateLists(const MDSRealType LocalMaximalDisplacementSquared)
    {
        Parallel->Processes->ExchangeOwnedRanges(&System->Positions[0].X, 3, ForceEngine->GetProcessBoundaries());
        if (ForceEngine->MustNeighborListsBeRebuilt(LocalMaximalDisplacementSquared) == true)
        {
            const vector<UnsignedInt> NewBoundaries = ForceEngine->ComputeNewProcessBoundaries(System->Positions);
            if (NewBoundaries != ForceEngine->GetProcessBoundaries())
                Parallel->Processes->ExchangeOwnedRanges(&System->Velocities[0].X, 3, ForceEngine->GetProcessBoundaries());
            ForceEngine->RebuildNeighborLists(System->Positions, NewBoundaries);
        }
    }

    void FlexibleMoleculesSimulation::ComputeForcesNow()
    {
        if (System->GetNumberOfAtoms() == 0)
            return;
        SynchronizePositionsAndUpdateLists(ComputeLocalMaximalDisplacementSquared());
        ForceEngine->ComputeForces(System->Positions, Forces, EnergiesOfOwnedAtoms);
        ForcesAreCurrent = true;
    }

    void FlexibleMoleculesSimulation::RunSteps(const UnsignedInt NumberOfSteps)
    {
        if (System->GetNumberOfAtoms() == 0)
            return;
        if (ForcesAreCurrent == false)
            ComputeForcesNow();
        if (NumberOfSteps == 0)
            return;

        const MDSRealType TimeStep = Parameters.TimeStepInPicoseconds, HalfTimeStep = 0.5 * TimeStep;
        const MDSRealType ThermalEnergy = Environment.GetThermalEnergyInKcalPerMol();
        const MDSRealType VelocityDamping = exp(-Parameters.FrictionPerPicosecond * TimeStep);
        const MDSRealType NoiseFactor = sqrt(1.0 - VelocityDamping * VelocityDamping);
        const bool UseThermostat = Parameters.FrictionPerPicosecond > 0.0;
        const UnsignedInt NumberOfThreads = Parallel->Threads->GetNumberOfThreads();
        MolecularDynamicsSystem& S = *System;
        vector<MDSRealType> MaximalDisplacementsOfThreads(NumberOfThreads);
        vector<PotentialEnergyTerms> EnergiesOfThreads(NumberOfThreads);

        for (UnsignedInt Step = 0; Step < NumberOfSteps; ++Step)
        {
            // B A O A : half kick, half drift, thermostat, half drift - for the atoms owned by every thread
            Parallel->Threads->RunOnAllThreads([&](const UnsignedInt ThreadIndex)
            {
                const vector<UnsignedInt>& ThreadBoundaries = ForceEngine->GetThreadBoundaries();
                const vector<Vector3>& Reference = ForceEngine->GetPositionsWhenListsWereBuilt();
                MDSRealType MaximalDisplacement = 0;
                for (UnsignedInt Atom = ThreadBoundaries[ThreadIndex]; Atom < ThreadBoundaries[ThreadIndex + 1]; ++Atom)
                {
                    if (S.Frozen[Atom] != 0)
                        continue;
                    const MDSRealType InverseMass = Units::AccelerationFromForceDividedByMass / S.Masses[Atom];
                    Vector3 Velocity = S.Velocities[Atom] + Forces[Atom] * (HalfTimeStep * InverseMass);
                    Vector3 Position = S.Positions[Atom] + Velocity * HalfTimeStep;
                    if (UseThermostat == true)
                    {
                        MDSRealType G1, G2, G3;
                        GenerateThreeGaussianRandomNumbers(Parameters.RandomSeed, Atom, NumberOfStepsDone, 1, G1, G2, G3);
                        const MDSRealType Sigma = NoiseFactor * sqrt(ThermalEnergy * InverseMass);
                        Velocity = Velocity * VelocityDamping + Vector3{ Sigma * G1, Sigma * G2, Sigma * G3 };
                    }
                    Position += Velocity * HalfTimeStep;
                    S.Velocities[Atom] = Velocity;
                    S.Positions[Atom] = Position;
                    MaximalDisplacement = max(MaximalDisplacement, LengthSquared(Position - Reference[Atom]));
                }
                MaximalDisplacementsOfThreads[ThreadIndex] = MaximalDisplacement;
            });

            SynchronizePositionsAndUpdateLists(*max_element(MaximalDisplacementsOfThreads.begin(), MaximalDisplacementsOfThreads.end()));

            // new forces and the second half kick B
            Parallel->Threads->RunOnAllThreads([&](const UnsignedInt ThreadIndex)
            {
                ForceEngine->ComputeForcesOfThread(ThreadIndex, S.Positions, Forces, EnergiesOfThreads[ThreadIndex]);
                const vector<UnsignedInt>& ThreadBoundaries = ForceEngine->GetThreadBoundaries();
                for (UnsignedInt Atom = ThreadBoundaries[ThreadIndex]; Atom < ThreadBoundaries[ThreadIndex + 1]; ++Atom)
                    if (S.Frozen[Atom] == 0)
                        S.Velocities[Atom] += Forces[Atom] * (HalfTimeStep * Units::AccelerationFromForceDividedByMass / S.Masses[Atom]);
            });
            NumberOfStepsDone++;
        }

        EnergiesOfOwnedAtoms = {};
        for (const PotentialEnergyTerms& Energies : EnergiesOfThreads)
            EnergiesOfOwnedAtoms += Energies;
        // every process leaves with the velocities of all atoms, so that the state in the system is complete (for writing results, for the next call, for the leader process)
        Parallel->Processes->ExchangeOwnedRanges(&S.Velocities[0].X, 3, ForceEngine->GetProcessBoundaries());
    }

    // Steepest descent: all atoms move along their forces, the most loaded atom by StepSize. A step that lowers the energy is accepted and the next one is 20% longer,
    // a step that raises the energy is taken back and the step is halved. Robust for removing overlaps; not meant for finding exact minima.
    UnsignedInt FlexibleMoleculesSimulation::MinimizeEnergy(const UnsignedInt MaximalNumberOfSteps, const MDSRealType MaximalForceToStop)
    {
        if (System->GetNumberOfAtoms() == 0)
            return 0;
        ComputeForcesNow();
        MolecularDynamicsSystem& S = *System;
        const auto GetTotalEnergy = [&]
        {
            MDSRealType Energy = EnergiesOfOwnedAtoms.Total();
            Parallel->Processes->SumOverProcesses(&Energy, 1);
            return Energy;
        };
        const auto GetMaximalForce = [&]
        {
            MDSRealType Maximum = 0;
            for (UnsignedInt Atom = ForceEngine->GetFirstOwnedAtom(); Atom < ForceEngine->GetEndOwnedAtom(); ++Atom)
                if (S.Frozen[Atom] == 0)
                    Maximum = max(Maximum, LengthSquared(Forces[Atom]));
            return sqrt(Parallel->Processes->MaximumOverProcesses(Maximum));
        };

        MDSRealType Energy = GetTotalEnergy(), StepSize = 0.01;
        vector<Vector3> PositionsBackup;
        UnsignedInt Step = 0;
        for (; Step < MaximalNumberOfSteps; ++Step)
        {
            const MDSRealType MaximalForce = GetMaximalForce();
            if (MaximalForce < MaximalForceToStop)
                break;
            PositionsBackup = S.Positions;
            for (UnsignedInt Atom = ForceEngine->GetFirstOwnedAtom(); Atom < ForceEngine->GetEndOwnedAtom(); ++Atom)
                if (S.Frozen[Atom] == 0)
                    S.Positions[Atom] += Forces[Atom] * (StepSize / MaximalForce);
            ComputeForcesNow();
            const MDSRealType NewEnergy = GetTotalEnergy();
            if (NewEnergy < Energy)
            {
                Energy = NewEnergy;
                StepSize = min(StepSize * 1.2, 0.3);
            }
            else
            {
                // the division of atoms between processes could change inside ComputeForcesNow, so the whole state is restored and the forces are computed again
                S.Positions = PositionsBackup;
                StepSize *= 0.5;
                ComputeForcesNow();
                if (StepSize < 1e-7)
                    break;
            }
        }
        return Step;
    }

    SimulationStateReport FlexibleMoleculesSimulation::GetStateReport()
    {
        SimulationStateReport Report;
        Report.NumberOfStepsDone = NumberOfStepsDone;
        if (System->GetNumberOfAtoms() == 0)
            return Report;
        if (ForcesAreCurrent == false)
            ComputeForcesNow();
        MDSRealType Values[PotentialEnergyTerms::NumberOfTerms + 2]{};
        for (UnsignedInt Atom = ForceEngine->GetFirstOwnedAtom(); Atom < ForceEngine->GetEndOwnedAtom(); ++Atom)
            if (System->Frozen[Atom] == 0)
            {
                Values[0] += 0.5 * System->Masses[Atom] * LengthSquared(System->Velocities[Atom]) / Units::AccelerationFromForceDividedByMass;
                Values[1] += 1.0;
            }
        copy_n(reinterpret_cast<const MDSRealType*>(&EnergiesOfOwnedAtoms), PotentialEnergyTerms::NumberOfTerms, Values + 2);
        Parallel->Processes->SumOverProcesses(Values, PotentialEnergyTerms::NumberOfTerms + 2);
        Report.KineticEnergy = Values[0];
        Report.NumberOfMobileAtoms = static_cast<UnsignedInt>(Values[1] + 0.5);
        copy_n(Values + 2, PotentialEnergyTerms::NumberOfTerms, reinterpret_cast<MDSRealType*>(&Report.PotentialEnergyTermsValues));
        Report.PotentialEnergy = Report.PotentialEnergyTermsValues.Total();
        Report.TemperatureInKelvins = Report.NumberOfMobileAtoms > 0 ? 2.0 * Report.KineticEnergy / (3.0 * static_cast<MDSRealType>(Report.NumberOfMobileAtoms) * Units::BoltzmannConstantInKcalPerMolPerKelvin) : 0.0;
        return Report;
    }
}
