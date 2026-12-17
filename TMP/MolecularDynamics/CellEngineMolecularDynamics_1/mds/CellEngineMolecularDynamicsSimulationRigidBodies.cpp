
#include <algorithm>

#include "CellEngineMolecularDynamicsSimulationRigidBodies.h"

using namespace std;

namespace CellEngineMDS
{
    RigidBodiesSimulation::RigidBodiesSimulation(shared_ptr<MolecularDynamicsSystem> SystemParam, const CellEnvironment& EnvironmentParam, const RigidBodySimulationParameters& ParametersParam, shared_ptr<ParallelExecutionContext> ParallelParam)
        : System(std::move(SystemParam)), Environment(EnvironmentParam), Parameters(ParametersParam), Parallel(std::move(ParallelParam))
    {
        ForceEngine = make_unique<MolecularDynamicsForceEngine>(System, Environment, Parameters.Nonbonded, Parallel, true, false);
        const UnsignedInt NumberOfAtoms = System->GetNumberOfAtoms(), NumberOfBodies = System->GetNumberOfMolecules();
        States.resize(NumberOfBodies);
        Properties.resize(NumberOfBodies);
        CoordinatesInBodyFrames.resize(NumberOfAtoms);
        Forces.assign(NumberOfAtoms, Vector3{});

        const MDSRealType ViscosityRatio = Parameters.ViscosityRelativeToWater > 0 ? Parameters.ViscosityRelativeToWater : Environment.SolventViscosityRelativeToWaterWhenCrowdersAreExplicit;
        for (UnsignedInt Body = 0; Body < NumberOfBodies; ++Body)
        {
            const MoleculeDescription& Molecule = System->Molecules[Body];
            Vector3 Center;
            MDSRealType Mass = 0;
            for (AtomIndexType Atom = Molecule.FirstAtom; Atom < Molecule.FirstAtom + Molecule.NumberOfAtoms; ++Atom)
            {
                Center += System->Masses[Atom] * System->Positions[Atom];
                Mass += System->Masses[Atom];
            }
            Center = Center / Mass;
            MDSRealType SumOfSquares = 0;
            for (AtomIndexType Atom = Molecule.FirstAtom; Atom < Molecule.FirstAtom + Molecule.NumberOfAtoms; ++Atom)
            {
                CoordinatesInBodyFrames[Atom] = System->Positions[Atom] - Center;
                SumOfSquares += System->Masses[Atom] * LengthSquared(CoordinatesInBodyFrames[Atom]);
            }
            States[Body].Center = Center;
            States[Body].Orientation = Quaternion{};

            // a sphere with the same radius of gyration has the radius sqrt(5/3) Rg; a thin layer of bound water moves together with the molecule
            RigidBodyProperties& Body_ = Properties[Body];
            Body_.Mass = Mass;
            Body_.RadiusOfGyration = sqrt(SumOfSquares / Mass);
            Body_.HydrodynamicRadius = max(sqrt(5.0 / 3.0) * Body_.RadiusOfGyration + Parameters.HydrationLayerThickness, 2.0);
            Body_.TranslationalDiffusionCoefficient = Environment.GetTranslationalDiffusionCoefficient(Body_.HydrodynamicRadius, ViscosityRatio);
            Body_.RotationalDiffusionCoefficient = Molecule.NumberOfAtoms > 1 ? Environment.GetRotationalDiffusionCoefficient(Body_.HydrodynamicRadius, ViscosityRatio) : 0.0;
        }
    }

    void RigidBodiesSimulation::ComputePositionsOfAtomsOfBody(const UnsignedInt Body)
    {
        const MoleculeDescription& Molecule = System->Molecules[Body];
        const RigidBodyState& State = States[Body];
        for (AtomIndexType Atom = Molecule.FirstAtom; Atom < Molecule.FirstAtom + Molecule.NumberOfAtoms; ++Atom)
            System->Positions[Atom] = State.Center + State.Orientation.Rotate(CoordinatesInBodyFrames[Atom]);
    }

    void RigidBodiesSimulation::SetStateOfBody(const UnsignedInt Body, const RigidBodyState& NewState)
    {
        States[Body] = NewState;
        States[Body].Orientation.Normalize();
        ComputePositionsOfAtomsOfBody(Body);
        ForcesAreCurrent = false;
    }

    vector<UnsignedInt> RigidBodiesSimulation::ConvertAtomBoundariesToBodyBoundaries(const vector<UnsignedInt>& AtomBoundaries) const
    {
        vector<UnsignedInt> BodyBoundaries(AtomBoundaries.size());
        for (UnsignedInt Index = 0; Index < AtomBoundaries.size(); ++Index)
            BodyBoundaries[Index] = AtomBoundaries[Index] >= System->GetNumberOfAtoms() ? System->GetNumberOfMolecules() : System->MoleculeOfAtom[AtomBoundaries[Index]];
        return BodyBoundaries;
    }

    // Processes exchange only the poses of bodies (7 numbers per body, not the positions of all atoms); every process then computes the atoms of the bodies it does not own.
    void RigidBodiesSimulation::SynchronizeStatesAndUpdateLists(const MDSRealType LocalMaximalDisplacementSquared)
    {
        if (Parallel->Processes->GetNumberOfProcesses() > 1)
        {
            const vector<UnsignedInt> BodyBoundaries = ConvertAtomBoundariesToBodyBoundaries(ForceEngine->GetProcessBoundaries());
            Parallel->Processes->ExchangeOwnedRanges(&States[0].Center.X, 7, BodyBoundaries);
            const UnsignedInt FirstOwnedBody = BodyBoundaries[Parallel->Processes->GetIndexOfThisProcess()], EndOwnedBody = BodyBoundaries[Parallel->Processes->GetIndexOfThisProcess() + 1];
            const UnsignedInt NumberOfBodies = States.size(), NumberOfThreads = Parallel->Threads->GetNumberOfThreads();
            Parallel->Threads->RunOnAllThreads([&](const UnsignedInt ThreadIndex)
            {
                for (UnsignedInt Body = NumberOfBodies * ThreadIndex / NumberOfThreads; Body < NumberOfBodies * (ThreadIndex + 1) / NumberOfThreads; ++Body)
                    if (Body < FirstOwnedBody || Body >= EndOwnedBody)
                        ComputePositionsOfAtomsOfBody(Body);
            });
        }
        if (ForceEngine->MustNeighborListsBeRebuilt(LocalMaximalDisplacementSquared) == true)
            ForceEngine->RebuildNeighborLists(System->Positions, ForceEngine->ComputeNewProcessBoundaries(System->Positions));
    }

    void RigidBodiesSimulation::ComputeForcesNow()
    {
        if (System->GetNumberOfAtoms() == 0)
            return;
        MDSRealType LocalMaximalDisplacementSquared = -1.0;
        if (const vector<Vector3>& Reference = ForceEngine->GetPositionsWhenListsWereBuilt(); Reference.size() == System->GetNumberOfAtoms())
        {
            LocalMaximalDisplacementSquared = 0;
            for (UnsignedInt Atom = ForceEngine->GetFirstOwnedAtom(); Atom < ForceEngine->GetEndOwnedAtom(); ++Atom)
                LocalMaximalDisplacementSquared = max(LocalMaximalDisplacementSquared, LengthSquared(System->Positions[Atom] - Reference[Atom]));
        }
        SynchronizeStatesAndUpdateLists(LocalMaximalDisplacementSquared);
        ForceEngine->ComputeForces(System->Positions, Forces, EnergiesOfOwnedAtoms);
        ForcesAreCurrent = true;
    }

    void RigidBodiesSimulation::ComputeForceAndTorqueOnBody(const UnsignedInt Body, Vector3& Force, Vector3& Torque) const
    {
        const MoleculeDescription& Molecule = System->Molecules[Body];
        Force = Torque = Vector3{};
        for (AtomIndexType Atom = Molecule.FirstAtom; Atom < Molecule.FirstAtom + Molecule.NumberOfAtoms; ++Atom)
        {
            Force += Forces[Atom];
            Torque += Cross(System->Positions[Atom] - States[Body].Center, Forces[Atom]);
        }
        // the wall of the confinement box acts on the center of the body
        if (const ConfinementBox& Box = Parameters.Nonbonded.Confinement; Box.Enabled == true)
        {
            const Vector3& Center = States[Body].Center;
            const auto GetOutside = [](const MDSRealType Coordinate, const MDSRealType Minimum, const MDSRealType Maximum){ return Coordinate < Minimum ? Coordinate - Minimum : (Coordinate > Maximum ? Coordinate - Maximum : 0.0); };
            Force -= Vector3{ GetOutside(Center.X, Box.Minimum.X, Box.Maximum.X), GetOutside(Center.Y, Box.Minimum.Y, Box.Maximum.Y), GetOutside(Center.Z, Box.Minimum.Z, Box.Maximum.Z) } * (2.0 * Box.ForceConstant);
        }
    }

    void RigidBodiesSimulation::MakeStep(const bool ThermalMotion, MDSRealType& LargestForce, UnsignedInt& NumberOfLimitedMoves)
    {
        if (ForcesAreCurrent == false)
            ComputeForcesNow();

        const MDSRealType TimeStep = Parameters.TimeStepInPicoseconds;
        const MDSRealType InverseThermalEnergy = 1.0 / Environment.GetThermalEnergyInKcalPerMol();
        const UnsignedInt NumberOfThreads = Parallel->Threads->GetNumberOfThreads();
        vector<MDSRealType> MaximalDisplacementsOfThreads(NumberOfThreads, 0.0), LargestForcesOfThreads(NumberOfThreads, 0.0);
        vector<UnsignedInt> LimitedMovesOfThreads(NumberOfThreads, 0);
        MolecularDynamicsSystem& S = *System;

        Parallel->Threads->RunOnAllThreads([&](const UnsignedInt ThreadIndex)
        {
            const vector<UnsignedInt>& ThreadBoundaries = ForceEngine->GetThreadBoundaries();
            const vector<Vector3>& Reference = ForceEngine->GetPositionsWhenListsWereBuilt();
            const UnsignedInt FirstAtom = ThreadBoundaries[ThreadIndex], EndAtom = ThreadBoundaries[ThreadIndex + 1];
            if (FirstAtom >= EndAtom)
                return;
            MDSRealType MaximalDisplacement = 0, LargestForceOfThread = 0;
            UnsignedInt LimitedMoves = 0;
            // threads own whole bodies: the bodies of this thread are those whose first atom lies in the range of the thread
            for (UnsignedInt Body = S.MoleculeOfAtom[FirstAtom]; Body < S.Molecules.size() && S.Molecules[Body].FirstAtom < EndAtom; ++Body)
            {
                const MoleculeDescription& Molecule = S.Molecules[Body];
                if (Molecule.Frozen != 0)
                    continue;
                const RigidBodyProperties& BodyProperties = Properties[Body];
                Vector3 Force, Torque;
                ComputeForceAndTorqueOnBody(Body, Force, Torque);
                LargestForceOfThread = max(LargestForceOfThread, Length(Force));

                Vector3 Shift = Force * (BodyProperties.TranslationalDiffusionCoefficient * InverseThermalEnergy * TimeStep);
                Vector3 Rotation = Torque * (BodyProperties.RotationalDiffusionCoefficient * InverseThermalEnergy * TimeStep);
                if (const MDSRealType ShiftLength = Length(Shift); ShiftLength > Parameters.MaximalDriftPerStep)
                {
                    Shift *= Parameters.MaximalDriftPerStep / ShiftLength;
                    LimitedMoves++;
                }
                if (const MDSRealType RotationLength = Length(Rotation); RotationLength > Parameters.MaximalRotationDriftPerStep)
                    Rotation *= Parameters.MaximalRotationDriftPerStep / RotationLength;
                if (ThermalMotion == true)
                {
                    MDSRealType G1, G2, G3;
                    GenerateThreeGaussianRandomNumbers(Parameters.RandomSeed, Body, NumberOfStepsDone, 11, G1, G2, G3);
                    Shift += Vector3{ G1, G2, G3 } * sqrt(2.0 * BodyProperties.TranslationalDiffusionCoefficient * TimeStep);
                    GenerateThreeGaussianRandomNumbers(Parameters.RandomSeed, Body, NumberOfStepsDone, 12, G1, G2, G3);
                    Rotation += Vector3{ G1, G2, G3 } * sqrt(2.0 * BodyProperties.RotationalDiffusionCoefficient * TimeStep);
                }

                RigidBodyState& State = States[Body];
                State.Center += Shift;
                State.Orientation = Multiply(QuaternionFromRotationVector(Rotation), State.Orientation);
                State.Orientation.Normalize();
                for (AtomIndexType Atom = Molecule.FirstAtom; Atom < Molecule.FirstAtom + Molecule.NumberOfAtoms; ++Atom)
                {
                    S.Positions[Atom] = State.Center + State.Orientation.Rotate(CoordinatesInBodyFrames[Atom]);
                    MaximalDisplacement = max(MaximalDisplacement, LengthSquared(S.Positions[Atom] - Reference[Atom]));
                }
            }
            MaximalDisplacementsOfThreads[ThreadIndex] = MaximalDisplacement;
            LargestForcesOfThreads[ThreadIndex] = LargestForceOfThread;
            LimitedMovesOfThreads[ThreadIndex] = LimitedMoves;
        });

        SynchronizeStatesAndUpdateLists(*max_element(MaximalDisplacementsOfThreads.begin(), MaximalDisplacementsOfThreads.end()));
        ForceEngine->ComputeForces(S.Positions, Forces, EnergiesOfOwnedAtoms);
        NumberOfStepsDone++;

        LargestForce = *max_element(LargestForcesOfThreads.begin(), LargestForcesOfThreads.end());
        NumberOfLimitedMoves = 0;
        for (const UnsignedInt LimitedMoves : LimitedMovesOfThreads)
            NumberOfLimitedMoves += LimitedMoves;
    }

    void RigidBodiesSimulation::RunSteps(const UnsignedInt NumberOfSteps)
    {
        if (System->GetNumberOfAtoms() == 0)
            return;
        for (UnsignedInt Step = 0; Step < NumberOfSteps; ++Step)
            MakeStep(Parameters.ThermalMotion, LargestForceInLastStep, NumberOfLimitedMovesInLastStep);
    }

    UnsignedInt RigidBodiesSimulation::RelaxOverlaps(const UnsignedInt MaximalNumberOfSteps, const MDSRealType MaximalForceToStop)
    {
        if (System->GetNumberOfAtoms() == 0)
            return 0;
        UnsignedInt Step = 0;
        for (; Step < MaximalNumberOfSteps; ++Step)
        {
            MakeStep(false, LargestForceInLastStep, NumberOfLimitedMovesInLastStep);
            if (Parallel->Processes->MaximumOverProcesses(LargestForceInLastStep) < MaximalForceToStop)
                break;
        }
        return Step;
    }

    RigidBodiesStateReport RigidBodiesSimulation::GetStateReport()
    {
        RigidBodiesStateReport Report;
        Report.NumberOfStepsDone = NumberOfStepsDone;
        if (System->GetNumberOfAtoms() == 0)
            return Report;
        if (ForcesAreCurrent == false)
            ComputeForcesNow();
        MDSRealType Values[PotentialEnergyTerms::NumberOfTerms + 1]{};
        copy_n(reinterpret_cast<const MDSRealType*>(&EnergiesOfOwnedAtoms), PotentialEnergyTerms::NumberOfTerms, Values);
        Values[PotentialEnergyTerms::NumberOfTerms] = static_cast<MDSRealType>(NumberOfLimitedMovesInLastStep);
        Parallel->Processes->SumOverProcesses(Values, PotentialEnergyTerms::NumberOfTerms + 1);
        copy_n(Values, PotentialEnergyTerms::NumberOfTerms, reinterpret_cast<MDSRealType*>(&Report.PotentialEnergyTermsValues));
        Report.PotentialEnergy = Report.PotentialEnergyTermsValues.Total();
        Report.NumberOfLimitedMovesInLastStep = static_cast<UnsignedInt>(Values[PotentialEnergyTerms::NumberOfTerms] + 0.5);
        Report.LargestForceOnBody = Parallel->Processes->MaximumOverProcesses(LargestForceInLastStep);
        return Report;
    }
}
