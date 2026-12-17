
#include <numeric>
#include <algorithm>

#include "CellEngineMolecularDynamicsSimulationForceEngine.h"

using namespace std;

namespace CellEngineMDS
{
    PairInteractionEntry MakePairInteractionEntry(const MDSRealType C12, const MDSRealType C6, const MDSRealType Cutoff, const MDSRealType InnerDistance, const bool ShiftAtCutoff)
    {
        PairInteractionEntry Entry;
        if (C12 == 0.0 && C6 == 0.0)
            return Entry;
        Entry.C12 = C12;
        Entry.C6 = C6;
        Entry.Cutoff = Cutoff;
        Entry.CutoffSquared = Cutoff * Cutoff;
        if (ShiftAtCutoff == true)
        {
            const MDSRealType Inverse6 = 1.0 / pow(Cutoff, 6.0);
            Entry.EnergyAtCutoff = (C12 * Inverse6 - C6) * Inverse6;
            Entry.ForceAtCutoff = (12.0 * C12 * Inverse6 - 6.0 * C6) * Inverse6 / Cutoff;
        }
        if (InnerDistance > 0.0 && InnerDistance < Cutoff)
        {
            MDSRealType Energy, ForceDividedByDistance;
            Entry.Evaluate(InnerDistance * InnerDistance, Energy, ForceDividedByDistance);
            if (ForceDividedByDistance > 0.0)
            {
                Entry.InnerDistance = InnerDistance;
                Entry.InnerDistanceSquared = InnerDistance * InnerDistance;
                Entry.EnergyAtInnerDistance = Energy;
                Entry.ForceAtInnerDistance = ForceDividedByDistance * InnerDistance;
            }
        }
        return Entry;
    }

    MolecularDynamicsForceEngine::MolecularDynamicsForceEngine(shared_ptr<const MolecularDynamicsSystem> SystemParam, const CellEnvironment& EnvironmentParam, const NonbondedParameters& ParametersParam, shared_ptr<ParallelExecutionContext> ParallelParam, const bool WholeMoleculesBelongToOneThreadParam, const bool ConfineAtomsParam)
        : System(std::move(SystemParam)), Environment(EnvironmentParam), Parameters(ParametersParam), Parallel(std::move(ParallelParam)), WholeMoleculesBelongToOneThread(WholeMoleculesBelongToOneThreadParam), ConfineAtoms(ConfineAtomsParam)
    {
        const UnsignedInt NumberOfAtoms = System->GetNumberOfAtoms();

        // electrostatics in the implicit solvent
        Electrostatics.Model = Parameters.Electrostatics;
        Electrostatics.MinimalDistance = Parameters.MinimalDistanceForElectrostatics;
        if (Electrostatics.Model != ElectrostaticsModelKind::None)
        {
            const MDSRealType Dielectric = Parameters.DielectricConstantOverride > 0 ? Parameters.DielectricConstantOverride : Environment.RelativeDielectricConstantOfSolvent;
            Electrostatics.Prefactor = Units::CoulombConstantInKcalAngstromPerMolPerChargeSquared / (Electrostatics.Model == ElectrostaticsModelKind::DistanceDependentDielectric ? Parameters.DistanceDependentDielectricSlope : Dielectric);
            const MDSRealType DebyeLength = Environment.GetDebyeLengthInAngstroms();
            Electrostatics.InverseDebyeLength = (Parameters.ScreenChargesByDissolvedIons == true && isfinite(DebyeLength) == true) ? 1.0 / DebyeLength : 0.0;
            if (Parameters.UseCutoffs == false)
                Electrostatics.Cutoff = 1e10;
            else if (Parameters.ElectrostaticsCutoff > 0)
                Electrostatics.Cutoff = Parameters.ElectrostaticsCutoff;
            else
                Electrostatics.Cutoff = Electrostatics.InverseDebyeLength > 0 ? clamp(Parameters.ElectrostaticsCutoffInDebyeLengths / Electrostatics.InverseDebyeLength, 10.0, 40.0) : 16.0;
            Electrostatics.CutoffSquared = Electrostatics.Cutoff * Electrostatics.Cutoff;
            if (Parameters.UseCutoffs == true)
                Electrostatics.ComputeUnitPotential(Electrostatics.Cutoff, Electrostatics.PotentialAtCutoff, Electrostatics.DerivativeAtCutoff);
        }

        IsCharged.assign(NumberOfAtoms, 0);
        for (UnsignedInt Atom = 0; Atom < NumberOfAtoms; ++Atom)
            if (Electrostatics.Model != ElectrostaticsModelKind::None && System->Charges[Atom] != 0.0)
            {
                IsCharged[Atom] = 1;
                ChargedAtoms.push_back(static_cast<AtomIndexType>(Atom));
            }

        if (WholeMoleculesBelongToOneThread == true)
            for (const MoleculeDescription& Molecule : System->Molecules)
                AllowedCuts.push_back(Molecule.FirstAtom);

        BuildPairTables();
        BuildListsOfTermsOfAtoms();
        PeriodicDihedralPhases.resize(System->PeriodicDihedrals.size());
        for (UnsignedInt Term = 0; Term < System->PeriodicDihedrals.size(); ++Term)
        {
            if (System->PeriodicDihedrals[Term].Periodicity < 0 || System->PeriodicDihedrals[Term].Periodicity > 12)
                throw runtime_error("Molecular dynamics: periodicity of a dihedral angle term must be between 0 and 12");
            PeriodicDihedralPhases[Term] = { cos(System->PeriodicDihedrals[Term].Phase), sin(System->PeriodicDihedrals[Term].Phase) };
        }

        // first division: equal numbers of atoms; it is replaced by a division balanced by cost when the lists of neighbors are built for the first time
        PrefixWeights.resize(NumberOfAtoms + 1);
        iota(PrefixWeights.begin(), PrefixWeights.end(), 0);
        ProcessBoundaries = ComputeBalancedBoundaries(PrefixWeights, Parallel->Processes->GetNumberOfProcesses(), AllowedCuts);
        ThreadBoundaries.assign(Parallel->Threads->GetNumberOfThreads() + 1, GetFirstOwnedAtom());
    }

    void MolecularDynamicsForceEngine::BuildPairTables()
    {
        const auto& Types = System->NonbondedTypesDescriptions;
        NumberOfTypes = Types.size();
        const MDSRealType LennardJonesCutoff = Parameters.UseCutoffs == true ? Parameters.LennardJonesCutoff : 1e10;
        IntermolecularTable.assign(NumberOfTypes * NumberOfTypes, {});
        LennardJonesTable.assign(NumberOfTypes * NumberOfTypes, {});

        vector<uint8_t> TypeIsPresent(NumberOfTypes, 0);
        for (const uint16_t Type : System->NonbondedTypes)
            TypeIsPresent[Type] = 1;

        bool LennardJonesTableIsUsed = false;
        IntramolecularRepulsion.assign(System->GetNumberOfMolecules(), {});
        ShortRangeCutoff = 0;
        for (UnsignedInt Molecule = 0; Molecule < System->GetNumberOfMolecules(); ++Molecule)
        {
            if (WholeMoleculesBelongToOneThread == true)
                continue;
            const MDSRealType Sigma = System->IntramolecularRepulsionSigma[Molecule], Epsilon = System->IntramolecularRepulsionEpsilon[Molecule];
            if (Epsilon > 0.0)
            {
                // V = Epsilon (Sigma / r)^12, negligible beyond 1.8 Sigma
                IntramolecularRepulsion[Molecule] = MakePairInteractionEntry(Epsilon * pow(Sigma, 12.0), 0.0, Parameters.UseCutoffs == true ? 1.8 * Sigma : 1e10, Parameters.SoftCoreInnerDistanceFraction * Sigma, Parameters.UseCutoffs);
                ShortRangeCutoff = max(ShortRangeCutoff, IntramolecularRepulsion[Molecule].Cutoff);
            }
            else if (System->Molecules[Molecule].NumberOfAtoms > 1)
                LennardJonesTableIsUsed = true;
        }

        for (UnsignedInt Type1 = 0; Type1 < NumberOfTypes; ++Type1)
            for (UnsignedInt Type2 = 0; Type2 < NumberOfTypes; ++Type2)
            {
                const NonbondedTypeDescription& Description1 = Types[Type1];
                const NonbondedTypeDescription& Description2 = Types[Type2];
                const bool BothGeneric = Description1.ForceFieldSource < 0 && Description2.ForceFieldSource < 0;
                const MDSRealType Sigma = 0.5 * (Description1.Sigma + Description2.Sigma);
                const MDSRealType Epsilon = (Description1.Sigma > 0 && Description2.Sigma > 0) ? sqrt(Description1.Epsilon * Description2.Epsilon) : 0.0;

                // Lennard-Jones coefficients: exact values of the force field file for two types from the same file, Lorentz-Berthelot mixing rule otherwise
                MDSRealType C12 = 4.0 * Epsilon * pow(Sigma, 12.0), C6 = 4.0 * Epsilon * pow(Sigma, 6.0);
                if (Description1.ForceFieldSource >= 0 && Description1.ForceFieldSource == Description2.ForceFieldSource)
                {
                    const ForceFieldSourceLennardJonesTable& Source = System->ForceFieldSources[Description1.ForceFieldSource];
                    C12 = Source.ACoefficients[Description1.LocalTypeInForceFieldSource * Source.NumberOfTypes + Description2.LocalTypeInForceFieldSource];
                    C6 = Source.BCoefficients[Description1.LocalTypeInForceFieldSource * Source.NumberOfTypes + Description2.LocalTypeInForceFieldSource];
                }
                const MDSRealType EffectiveSigma = (C12 > 0 && C6 > 0) ? pow(C12 / C6, 1.0 / 6.0) : 0.0;
                PairInteractionEntry& LennardJonesEntry = LennardJonesTable[Type1 * NumberOfTypes + Type2];
                LennardJonesEntry = MakePairInteractionEntry(C12, C6, LennardJonesCutoff, Parameters.SoftCoreInnerDistanceFraction * EffectiveSigma, Parameters.UseCutoffs);

                PairInteractionEntry& IntermolecularEntry = IntermolecularTable[Type1 * NumberOfTypes + Type2];
                if (BothGeneric == true)
                {
                    const MDSRealType ScaledEpsilon = Epsilon * Parameters.IntermolecularEpsilonScale;
                    const bool Repulsive = Parameters.IntermolecularInteraction == IntermolecularInteractionKind::PurelyRepulsive && Parameters.UseCutoffs == true;
                    // Weeks-Chandler-Andersen: the Lennard-Jones potential cut at its minimum 2^(1/6) sigma and shifted up by epsilon - only the repulsive part remains
                    IntermolecularEntry = MakePairInteractionEntry(4.0 * ScaledEpsilon * pow(Sigma, 12.0), 4.0 * ScaledEpsilon * pow(Sigma, 6.0), Repulsive == true ? pow(2.0, 1.0 / 6.0) * Sigma : LennardJonesCutoff, Parameters.SoftCoreInnerDistanceFraction * Sigma, Parameters.UseCutoffs);
                }
                else
                    IntermolecularEntry = LennardJonesEntry;

                if (TypeIsPresent[Type1] != 0 && TypeIsPresent[Type2] != 0)
                {
                    ShortRangeCutoff = max(ShortRangeCutoff, IntermolecularEntry.Cutoff);
                    if (LennardJonesTableIsUsed == true && Description1.ForceFieldSource >= 0 && Description2.ForceFieldSource >= 0)
                        ShortRangeCutoff = max(ShortRangeCutoff, LennardJonesEntry.Cutoff);
                }
            }
        if (ShortRangeCutoff <= 0.0)
            ShortRangeCutoff = 1.0;
    }

    void MolecularDynamicsForceEngine::BuildListsOfTermsOfAtoms()
    {
        const UnsignedInt NumberOfAtoms = System->GetNumberOfAtoms();
        const auto Build = [&](IndexLists& Lists, const UnsignedInt NumberOfTerms, const auto& GetAtomsOfTerm)
        {
            Lists.Start.assign(NumberOfAtoms + 1, 0);
            for (UnsignedInt Term = 0; Term < NumberOfTerms; ++Term)
                for (const AtomIndexType Atom : GetAtomsOfTerm(Term))
                    Lists.Start[Atom + 1]++;
            partial_sum(Lists.Start.begin(), Lists.Start.end(), Lists.Start.begin());
            Lists.Items.resize(Lists.Start[NumberOfAtoms]);
            vector<UnsignedInt> NextFree(Lists.Start.begin(), Lists.Start.end() - 1);
            for (UnsignedInt Term = 0; Term < NumberOfTerms; ++Term)
                for (const AtomIndexType Atom : GetAtomsOfTerm(Term))
                    Lists.Items[NextFree[Atom]++] = static_cast<AtomIndexType>(Term);
        };
        Build(BondsOfAtoms, System->Bonds.size(), [&](const UnsignedInt Term){ return array<AtomIndexType, 2>{ System->Bonds[Term].Atom1, System->Bonds[Term].Atom2 }; });
        Build(AnglesOfAtoms, System->Angles.size(), [&](const UnsignedInt Term){ return array<AtomIndexType, 3>{ System->Angles[Term].Atom1, System->Angles[Term].Atom2, System->Angles[Term].Atom3 }; });
        Build(PeriodicDihedralsOfAtoms, System->PeriodicDihedrals.size(), [&](const UnsignedInt Term){ return array<AtomIndexType, 4>{ System->PeriodicDihedrals[Term].Atom1, System->PeriodicDihedrals[Term].Atom2, System->PeriodicDihedrals[Term].Atom3, System->PeriodicDihedrals[Term].Atom4 }; });
        Build(HarmonicDihedralsOfAtoms, System->HarmonicDihedrals.size(), [&](const UnsignedInt Term){ return array<AtomIndexType, 4>{ System->HarmonicDihedrals[Term].Atom1, System->HarmonicDihedrals[Term].Atom2, System->HarmonicDihedrals[Term].Atom3, System->HarmonicDihedrals[Term].Atom4 }; });
        Build(NativeContactsOfAtoms, System->NativeContacts.size(), [&](const UnsignedInt Term){ return array<AtomIndexType, 2>{ System->NativeContacts[Term].Atom1, System->NativeContacts[Term].Atom2 }; });
        Build(ScaledPairsOfAtoms, System->ScaledPairs.size(), [&](const UnsignedInt Term){ return array<AtomIndexType, 2>{ System->ScaledPairs[Term].Atom1, System->ScaledPairs[Term].Atom2 }; });
    }

    void MolecularDynamicsForceEngine::BuildGrids(const vector<Vector3>& Positions)
    {
        const UnsignedInt NumberOfAtoms = System->GetNumberOfAtoms();
        ShortRangeGrid.Build(Positions.data(), nullptr, NumberOfAtoms, ShortRangeCutoff + Parameters.NeighborListSkin);
        if (ChargedAtoms.empty() == false)
            ElectrostaticsGrid.Build(Positions.data(), ChargedAtoms.data(), ChargedAtoms.size(), Electrostatics.Cutoff + Parameters.NeighborListSkin);

        // estimated cost of the force on every atom = number of atoms in the cubes around it; identical on all processes because all have the same positions
        vector<UnsignedInt> Weights(NumberOfAtoms);
        const UnsignedInt NumberOfThreads = Parallel->Threads->GetNumberOfThreads();
        Parallel->Threads->RunOnAllThreads([&](const UnsignedInt ThreadIndex)
        {
            for (UnsignedInt Atom = NumberOfAtoms * ThreadIndex / NumberOfThreads; Atom < NumberOfAtoms * (ThreadIndex + 1) / NumberOfThreads; ++Atom)
                Weights[Atom] = System->Frozen[Atom] != 0 ? 0 : 8 + ShortRangeGrid.CountAtomsNear(Positions[Atom]) + (IsCharged[Atom] != 0 ? ElectrostaticsGrid.CountAtomsNear(Positions[Atom]) : 0);
        });
        PrefixWeights.resize(NumberOfAtoms + 1);
        PrefixWeights[0] = 0;
        for (UnsignedInt Atom = 0; Atom < NumberOfAtoms; ++Atom)
            PrefixWeights[Atom + 1] = PrefixWeights[Atom] + Weights[Atom];
        GridsAreCurrent = true;
    }

    bool MolecularDynamicsForceEngine::MustNeighborListsBeRebuilt(const MDSRealType LocalMaximalDisplacementSquared)
    {
        const MDSRealType MaximalDisplacementSquared = Parallel->Processes->MaximumOverProcesses(LocalMaximalDisplacementSquared < 0 ? 1e300 : LocalMaximalDisplacementSquared);
        if (ListsAreValid == false)
            return true;
        if (Parameters.UseCutoffs == false)
            return false;
        return 4.0 * MaximalDisplacementSquared > Parameters.NeighborListSkin * Parameters.NeighborListSkin;
    }

    vector<UnsignedInt> MolecularDynamicsForceEngine::ComputeNewProcessBoundaries(const vector<Vector3>& Positions)
    {
        BuildGrids(Positions);
        const UnsignedInt NumberOfProcesses = Parallel->Processes->GetNumberOfProcesses();
        if (NumberOfProcesses == 1)
            return ProcessBoundaries;
        // the current division is kept while its most loaded process has less than 10% more work than the average: moving atoms between processes is not free
        if (ListsAreValid == true)
        {
            UnsignedInt LargestWeight = 0;
            for (UnsignedInt Process = 0; Process < NumberOfProcesses; ++Process)
                LargestWeight = max(LargestWeight, PrefixWeights[ProcessBoundaries[Process + 1]] - PrefixWeights[ProcessBoundaries[Process]]);
            if (static_cast<MDSRealType>(LargestWeight) * static_cast<MDSRealType>(NumberOfProcesses) <= 1.1 * static_cast<MDSRealType>(PrefixWeights.back()))
                return ProcessBoundaries;
        }
        return ComputeBalancedBoundaries(PrefixWeights, NumberOfProcesses, AllowedCuts);
    }

    void MolecularDynamicsForceEngine::RebuildNeighborLists(const vector<Vector3>& Positions, const vector<UnsignedInt>& NewProcessBoundaries)
    {
        if (GridsAreCurrent == false)
            BuildGrids(Positions);
        ProcessBoundaries = NewProcessBoundaries;

        // division of the atoms of this process between its threads, balanced by the same weights
        const UnsignedInt First = GetFirstOwnedAtom(), End = GetEndOwnedAtom();
        const UnsignedInt NumberOfThreads = Parallel->Threads->GetNumberOfThreads();
        vector<UnsignedInt> LocalPrefixWeights(End - First + 1), LocalAllowedCuts;
        for (UnsignedInt Atom = First; Atom <= End; ++Atom)
            LocalPrefixWeights[Atom - First] = PrefixWeights[Atom] - PrefixWeights[First];
        for (const UnsignedInt Cut : AllowedCuts)
            if (Cut >= First && Cut < End)
                LocalAllowedCuts.push_back(Cut - First);
        ThreadBoundaries = ComputeBalancedBoundaries(LocalPrefixWeights, NumberOfThreads, LocalAllowedCuts);
        for (UnsignedInt& Boundary : ThreadBoundaries)
            Boundary += First;

        NeighborListBuildInput ShortRangeInput;
        ShortRangeInput.Positions = Positions.data();
        ShortRangeInput.MoleculeOfAtom = System->MoleculeOfAtom.data();
        ShortRangeInput.Frozen = System->Frozen.data();
        ShortRangeInput.Exclusions = &System->Exclusions;
        ShortRangeInput.CutoffWithSkin = ShortRangeCutoff + Parameters.NeighborListSkin;
        ShortRangeInput.SkipAllPairsInsideMolecules = WholeMoleculesBelongToOneThread;
        NeighborListBuildInput ElectrostaticsInput = ShortRangeInput;
        ElectrostaticsInput.IsCentralAtom = IsCharged.data();
        ElectrostaticsInput.CutoffWithSkin = Electrostatics.Cutoff + Parameters.NeighborListSkin;

        ShortRangeSegments.resize(NumberOfThreads);
        ElectrostaticsSegments.resize(NumberOfThreads);
        Parallel->Threads->RunOnAllThreads([&](const UnsignedInt ThreadIndex)
        {
            const auto FirstAtom = static_cast<AtomIndexType>(ThreadBoundaries[ThreadIndex]), EndAtom = static_cast<AtomIndexType>(ThreadBoundaries[ThreadIndex + 1]);
            BuildNeighborListSegment(ShortRangeGrid, ShortRangeInput, FirstAtom, EndAtom, ShortRangeSegments[ThreadIndex]);
            if (ChargedAtoms.empty() == false)
                BuildNeighborListSegment(ElectrostaticsGrid, ElectrostaticsInput, FirstAtom, EndAtom, ElectrostaticsSegments[ThreadIndex]);
            else
                ElectrostaticsSegments[ThreadIndex] = {};
        });

        PositionsWhenListsWereBuilt = Positions;
        ListsAreValid = true;
        GridsAreCurrent = false;
        NumberOfListRebuilds++;
    }

    void MolecularDynamicsForceEngine::ComputeForces(const vector<Vector3>& Positions, vector<Vector3>& Forces, PotentialEnergyTerms& EnergiesOfOwnedAtoms)
    {
        const UnsignedInt NumberOfThreads = Parallel->Threads->GetNumberOfThreads();
        vector<PotentialEnergyTerms> EnergiesOfThreads(NumberOfThreads);
        Parallel->Threads->RunOnAllThreads([&](const UnsignedInt ThreadIndex)
        {
            ComputeForcesOfThread(ThreadIndex, Positions, Forces, EnergiesOfThreads[ThreadIndex]);
        });
        EnergiesOfOwnedAtoms = {};
        for (const PotentialEnergyTerms& Energies : EnergiesOfThreads)
            EnergiesOfOwnedAtoms += Energies;
    }

    // THE KERNEL. For every atom of the thread the complete force is computed; an interaction of N atoms gives 1/N of its energy to each of them,
    // so the sum over all atoms of all threads and processes is the total energy.
    void MolecularDynamicsForceEngine::ComputeForcesOfThread(const UnsignedInt ThreadIndex, const vector<Vector3>& Positions, vector<Vector3>& Forces, PotentialEnergyTerms& Energies) const
    {
        const MolecularDynamicsSystem& S = *System;
        const NeighborListSegment& ShortRange = ShortRangeSegments[ThreadIndex];
        const NeighborListSegment& ElectrostaticsList = ElectrostaticsSegments[ThreadIndex];
        const Vector3* X = Positions.data();
        PotentialEnergyTerms E;

        for (UnsignedInt Atom = ThreadBoundaries[ThreadIndex]; Atom < ThreadBoundaries[ThreadIndex + 1]; ++Atom)
        {
            if (S.Frozen[Atom] != 0)
            {
                Forces[Atom] = Vector3{};
                continue;
            }
            const Vector3 Xi = X[Atom];
            Vector3 F{};

            // ---- bonds: V = K (r - r0)^2 ----
            for (UnsignedInt Index = BondsOfAtoms.Begin(Atom); Index < BondsOfAtoms.End(Atom); ++Index)
            {
                const HarmonicBondTerm& Term = S.Bonds[BondsOfAtoms.Items[Index]];
                const Vector3 Delta = Xi - X[Term.Atom1 == Atom ? Term.Atom2 : Term.Atom1];
                const MDSRealType Distance = Length(Delta), Stretch = Distance - Term.EquilibriumLength;
                E.Bonds += 0.5 * Term.ForceConstant * Stretch * Stretch;
                F += Delta * (-2.0 * Term.ForceConstant * Stretch / (Distance > 1e-9 ? Distance : 1e-9));
            }

            // ---- angles: V = K (theta - theta0)^2 ----
            for (UnsignedInt Index = AnglesOfAtoms.Begin(Atom); Index < AnglesOfAtoms.End(Atom); ++Index)
            {
                const HarmonicAngleTerm& Term = S.Angles[AnglesOfAtoms.Items[Index]];
                const Vector3 A = X[Term.Atom1] - X[Term.Atom2], B = X[Term.Atom3] - X[Term.Atom2];
                const MDSRealType LengthA2 = LengthSquared(A), LengthB2 = LengthSquared(B);
                const MDSRealType InverseLengths = 1.0 / sqrt(LengthA2 * LengthB2);
                MDSRealType Cosine = Dot(A, B) * InverseLengths;
                Cosine = Cosine > 1.0 ? 1.0 : (Cosine < -1.0 ? -1.0 : Cosine);
                const MDSRealType Theta = acos(Cosine);
                const MDSRealType Sine = max(sqrt(1.0 - Cosine * Cosine), 1e-8);
                const MDSRealType Deviation = Theta - Term.EquilibriumAngle;
                const MDSRealType Factor = 2.0 * Term.ForceConstant * Deviation / Sine;
                const Vector3 Force1 = (B * InverseLengths - A * (Cosine / LengthA2)) * Factor;
                const Vector3 Force3 = (A * InverseLengths - B * (Cosine / LengthB2)) * Factor;
                E.Angles += Term.ForceConstant * Deviation * Deviation / 3.0;
                if (Term.Atom1 == Atom) F += Force1;
                else if (Term.Atom3 == Atom) F += Force3;
                else F -= Force1 + Force3;
            }

            // ---- dihedral angles (gradients after Blondel and Karplus, J. Comput. Chem. 17:1132, 1996 - no singularity for any angle) ----
            const auto AddDihedralForce = [&](const AtomIndexType Atom1, const AtomIndexType Atom2, const AtomIndexType Atom3, const AtomIndexType Atom4, const bool SwitchOffNearStraightAngles, const auto& ComputeEnergyAndDerivative, MDSRealType& EnergyAccumulator)
            {
                const Vector3 VF = X[Atom1] - X[Atom2], VG = X[Atom2] - X[Atom3], VH = X[Atom4] - X[Atom3];
                const Vector3 VA = Cross(VF, VG), VB = Cross(VH, VG);
                const MDSRealType A2 = LengthSquared(VA), B2 = LengthSquared(VB), G2 = LengthSquared(VG);
                if (A2 < 1e-12 || B2 < 1e-12 || G2 < 1e-12)
                    return;

                // V = S(angle 1-2-3) * S(angle 2-3-4) * f(phi): S = 1 for angles below 160 degrees and falls smoothly to 0 at 175 degrees
                MDSRealType Switch = 1.0;
                Vector3 SwitchGradient{};
                if (SwitchOffNearStraightAngles == true)
                {
                    constexpr MDSRealType CosineOn = -0.9396926207859084, CosineOff = -0.9961946980917455; // cos 160 and cos 175 degrees
                    const auto ComputeSwitch = [](const MDSRealType Cosine, MDSRealType& Value, MDSRealType& DerivativeOverCosine)
                    {
                        if (Cosine >= CosineOn) { Value = 1.0; DerivativeOverCosine = 0.0; return; }
                        if (Cosine <= CosineOff) { Value = 0.0; DerivativeOverCosine = 0.0; return; }
                        const MDSRealType T = (Cosine - CosineOff) / (CosineOn - CosineOff);
                        Value = T * T * (3.0 - 2.0 * T);
                        DerivativeOverCosine = 6.0 * T * (1.0 - T) / (CosineOn - CosineOff);
                    };
                    const MDSRealType F2 = LengthSquared(VF), H2 = LengthSquared(VH);
                    const MDSRealType InverseFG = 1.0 / sqrt(F2 * G2), InverseGH = 1.0 / sqrt(G2 * H2);
                    const MDSRealType Cosine1 = -Dot(VF, VG) * InverseFG, Cosine2 = Dot(VG, VH) * InverseGH;
                    MDSRealType Switch1, Switch2, Derivative1, Derivative2;
                    ComputeSwitch(Cosine1, Switch1, Derivative1);
                    ComputeSwitch(Cosine2, Switch2, Derivative2);
                    Switch = Switch1 * Switch2;
                    if (Switch == 0.0)
                        return;
                    if (Derivative1 != 0.0 || Derivative2 != 0.0)
                    {
                        // gradients of the cosines of the two angles with respect to the position of this atom
                        Vector3 GradientOfCosine1{}, GradientOfCosine2{};
                        const Vector3 Cosine1ByAtom1 = VG * (-InverseFG) - VF * (Cosine1 / F2), Cosine1ByAtom3 = VF * InverseFG + VG * (Cosine1 / G2);
                        const Vector3 Cosine2ByAtom2 = VH * InverseGH - VG * (Cosine2 / G2), Cosine2ByAtom4 = VG * InverseGH - VH * (Cosine2 / H2);
                        if (Atom == Atom1) GradientOfCosine1 = Cosine1ByAtom1;
                        else if (Atom == Atom2) { GradientOfCosine1 = -(Cosine1ByAtom1 + Cosine1ByAtom3); GradientOfCosine2 = Cosine2ByAtom2; }
                        else if (Atom == Atom3) { GradientOfCosine1 = Cosine1ByAtom3; GradientOfCosine2 = -(Cosine2ByAtom2 + Cosine2ByAtom4); }
                        else GradientOfCosine2 = Cosine2ByAtom4;
                        SwitchGradient = GradientOfCosine1 * (Derivative1 * Switch2) + GradientOfCosine2 * (Switch1 * Derivative2);
                    }
                }

                // cosine and sine of the dihedral angle directly from the vectors - no trigonometric function is called for periodic terms
                const MDSRealType LengthG = sqrt(G2), InverseAB = 1.0 / sqrt(A2 * B2);
                const MDSRealType CosinePhi = Dot(VA, VB) * InverseAB, SinePhi = Dot(Cross(VB, VA), VG) * InverseAB / LengthG;
                MDSRealType Energy, Derivative;
                ComputeEnergyAndDerivative(CosinePhi, SinePhi, Energy, Derivative);
                EnergyAccumulator += 0.25 * Energy * Switch;
                Vector3 Gradient;
                if (Atom == Atom1)
                    Gradient = VA * (-LengthG / A2);
                else if (Atom == Atom4)
                    Gradient = VB * (LengthG / B2);
                else
                {
                    const Vector3 Middle = VA * (Dot(VF, VG) / (A2 * LengthG)) - VB * (Dot(VH, VG) / (B2 * LengthG));
                    Gradient = Atom == Atom2 ? VA * (LengthG / A2) + Middle : VB * (-LengthG / B2) - Middle;
                }
                F -= Gradient * (Derivative * Switch) + SwitchGradient * Energy;
            };
            // terms that follow each other and have the same four atoms (several periodicities of one dihedral angle) are computed together: the geometry is computed once
            for (UnsignedInt Index = PeriodicDihedralsOfAtoms.Begin(Atom), ListEnd = PeriodicDihedralsOfAtoms.End(Atom); Index < ListEnd; )
            {
                const PeriodicDihedralTerm& First = S.PeriodicDihedrals[PeriodicDihedralsOfAtoms.Items[Index]];
                UnsignedInt GroupEnd = Index + 1;
                while (GroupEnd < ListEnd)
                {
                    const PeriodicDihedralTerm& Next = S.PeriodicDihedrals[PeriodicDihedralsOfAtoms.Items[GroupEnd]];
                    if (Next.Atom1 != First.Atom1 || Next.Atom2 != First.Atom2 || Next.Atom3 != First.Atom3 || Next.Atom4 != First.Atom4 || Next.SwitchOffNearStraightAngles != First.SwitchOffNearStraightAngles)
                        break;
                    GroupEnd++;
                }
                AddDihedralForce(First.Atom1, First.Atom2, First.Atom3, First.Atom4, First.SwitchOffNearStraightAngles != 0, [&](const MDSRealType CosinePhi, const MDSRealType SinePhi, MDSRealType& Energy, MDSRealType& Derivative)
                {
                    Energy = Derivative = 0;
                    for (UnsignedInt TermIndex = Index; TermIndex < GroupEnd; ++TermIndex)
                    {
                        const AtomIndexType TermNumber = PeriodicDihedralsOfAtoms.Items[TermIndex];
                        const PeriodicDihedralTerm& Term = S.PeriodicDihedrals[TermNumber];
                        // cos(n phi) and sin(n phi) from cos(phi) and sin(phi) by the angle addition formulas
                        MDSRealType CosineN = 1.0, SineN = 0.0;
                        for (int32_t Multiple = 0; Multiple < Term.Periodicity; ++Multiple)
                        {
                            const MDSRealType NewCosine = CosineN * CosinePhi - SineN * SinePhi;
                            SineN = SineN * CosinePhi + CosineN * SinePhi;
                            CosineN = NewCosine;
                        }
                        const MDSRealType CosinePhase = PeriodicDihedralPhases[TermNumber].Cosine, SinePhase = PeriodicDihedralPhases[TermNumber].Sine;
                        Energy += Term.ForceConstant * (1.0 + CosineN * CosinePhase + SineN * SinePhase);
                        Derivative -= Term.ForceConstant * Term.Periodicity * (SineN * CosinePhase - CosineN * SinePhase);
                    }
                }, E.PeriodicDihedrals);
                Index = GroupEnd;
            }
            for (UnsignedInt Index = HarmonicDihedralsOfAtoms.Begin(Atom); Index < HarmonicDihedralsOfAtoms.End(Atom); ++Index)
            {
                const HarmonicDihedralTerm& Term = S.HarmonicDihedrals[HarmonicDihedralsOfAtoms.Items[Index]];
                AddDihedralForce(Term.Atom1, Term.Atom2, Term.Atom3, Term.Atom4, false, [&](const MDSRealType CosinePhi, const MDSRealType SinePhi, MDSRealType& Energy, MDSRealType& Derivative)
                {
                    const MDSRealType Deviation = WrapAngleToMinusPiPlusPi(atan2(SinePhi, CosinePhi) - Term.EquilibriumAngle);
                    Energy = Term.ForceConstant * Deviation * Deviation;
                    Derivative = 2.0 * Term.ForceConstant * Deviation;
                }, E.HarmonicDihedrals);
            }

            // ---- native contacts ----
            for (UnsignedInt Index = NativeContactsOfAtoms.Begin(Atom); Index < NativeContactsOfAtoms.End(Atom); ++Index)
            {
                const NativeContactTerm& Term = S.NativeContacts[NativeContactsOfAtoms.Items[Index]];
                const Vector3 Delta = Xi - X[Term.Atom1 == Atom ? Term.Atom2 : Term.Atom1];
                const MDSRealType Inverse2 = 1.0 / max(LengthSquared(Delta), 1e-6);
                const MDSRealType Ratio2 = Term.EquilibriumDistance * Term.EquilibriumDistance * Inverse2;
                if (Term.Kind == ContactPotentialKind::LennardJones12_6)
                {
                    const MDSRealType Ratio6 = Ratio2 * Ratio2 * Ratio2;
                    E.NativeContacts += 0.5 * Term.WellDepth * (Ratio6 * Ratio6 - 2.0 * Ratio6);
                    F += Delta * (12.0 * Term.WellDepth * (Ratio6 * Ratio6 - Ratio6) * Inverse2);
                }
                else
                {
                    const MDSRealType Ratio10 = Ratio2 * Ratio2 * Ratio2 * Ratio2 * Ratio2, Ratio12 = Ratio10 * Ratio2;
                    E.NativeContacts += 0.5 * Term.WellDepth * (5.0 * Ratio12 - 6.0 * Ratio10);
                    F += Delta * (60.0 * Term.WellDepth * (Ratio12 - Ratio10) * Inverse2);
                }
            }

            // ---- 1-4 pairs of classical force fields ----
            for (UnsignedInt Index = ScaledPairsOfAtoms.Begin(Atom); Index < ScaledPairsOfAtoms.End(Atom); ++Index)
            {
                const ScaledPairTerm& Term = S.ScaledPairs[ScaledPairsOfAtoms.Items[Index]];
                const Vector3 Delta = Xi - X[Term.Atom1 == Atom ? Term.Atom2 : Term.Atom1];
                const MDSRealType Distance2 = max(LengthSquared(Delta), 1e-6);
                const MDSRealType Inverse2 = 1.0 / Distance2, Inverse6 = Inverse2 * Inverse2 * Inverse2;
                MDSRealType Energy = (Term.C12 * Inverse6 - Term.C6) * Inverse6;
                MDSRealType ForceDividedByDistance = (12.0 * Term.C12 * Inverse6 - 6.0 * Term.C6) * Inverse6 * Inverse2;
                if (Term.ChargeProduct != 0.0 && Electrostatics.Model != ElectrostaticsModelKind::None)
                {
                    MDSRealType ElectrostaticEnergy, ElectrostaticForce;
                    Electrostatics.Evaluate(Term.ChargeProduct, Distance2, false, ElectrostaticEnergy, ElectrostaticForce);
                    Energy += ElectrostaticEnergy;
                    ForceDividedByDistance += ElectrostaticForce;
                }
                E.ScaledPairs += 0.5 * Energy;
                F += Delta * ForceDividedByDistance;
            }

            // ---- short range interactions with atoms from the list of neighbors ----
            {
                const UnsignedInt Local = Atom - ShortRange.FirstAtom;
                const uint32_t Molecule = S.MoleculeOfAtom[Atom];
                const UnsignedInt IntramolecularEnd = ShortRange.IntramolecularEnd[Local], ListEnd = ShortRange.Start[Local + 1];
                const PairInteractionEntry* LennardJonesRow = LennardJonesTable.data() + S.NonbondedTypes[Atom] * NumberOfTypes;
                const PairInteractionEntry* IntermolecularRow = IntermolecularTable.data() + S.NonbondedTypes[Atom] * NumberOfTypes;
                const PairInteractionEntry& Repulsion = IntramolecularRepulsion[Molecule];
                const bool UseRepulsion = Repulsion.C12 > 0.0;
                MDSRealType Energy, ForceDividedByDistance, EnergySum = 0;
                for (UnsignedInt Index = ShortRange.Start[Local]; Index < IntramolecularEnd; ++Index)
                {
                    const AtomIndexType Other = ShortRange.Items[Index];
                    const Vector3 Delta = Xi - X[Other];
                    const MDSRealType Distance2 = LengthSquared(Delta);
                    const PairInteractionEntry& Entry = UseRepulsion == true ? Repulsion : LennardJonesRow[S.NonbondedTypes[Other]];
                    if (Distance2 < Entry.CutoffSquared)
                    {
                        Entry.Evaluate(Distance2, Energy, ForceDividedByDistance);
                        EnergySum += Energy;
                        F += Delta * ForceDividedByDistance;
                    }
                }
                // a frozen atom computes nothing, so the whole energy of a pair (mobile atom, frozen atom) is counted by the mobile atom: Frozen = 1 doubles the half
                for (UnsignedInt Index = IntramolecularEnd; Index < ListEnd; ++Index)
                {
                    const AtomIndexType Other = ShortRange.Items[Index];
                    const Vector3 Delta = Xi - X[Other];
                    const MDSRealType Distance2 = LengthSquared(Delta);
                    const PairInteractionEntry& Entry = IntermolecularRow[S.NonbondedTypes[Other]];
                    if (Distance2 < Entry.CutoffSquared)
                    {
                        Entry.Evaluate(Distance2, Energy, ForceDividedByDistance);
                        EnergySum += Energy * (1.0 + S.Frozen[Other]);
                        F += Delta * ForceDividedByDistance;
                    }
                }
                E.ShortRangeNonbonded += 0.5 * EnergySum;
            }

            // ---- screened electrostatics ----
            if (IsCharged[Atom] != 0)
            {
                const UnsignedInt Local = Atom - ElectrostaticsList.FirstAtom;
                const MDSRealType Charge = S.Charges[Atom];
                MDSRealType Energy, ForceDividedByDistance, EnergySum = 0;
                for (UnsignedInt Index = ElectrostaticsList.Start[Local]; Index < ElectrostaticsList.Start[Local + 1]; ++Index)
                {
                    const AtomIndexType Other = ElectrostaticsList.Items[Index];
                    const Vector3 Delta = Xi - X[Other];
                    const MDSRealType Distance2 = LengthSquared(Delta);
                    if (Distance2 < Electrostatics.CutoffSquared)
                    {
                        Electrostatics.Evaluate(Charge * S.Charges[Other], Distance2, Parameters.UseCutoffs, Energy, ForceDividedByDistance);
                        EnergySum += Energy * (1.0 + S.Frozen[Other]);
                        F += Delta * ForceDividedByDistance;
                    }
                }
                E.Electrostatics += 0.5 * EnergySum;
            }

            // ---- walls of the confinement box ----
            if (ConfineAtoms == true && Parameters.Confinement.Enabled == true)
            {
                const ConfinementBox& Box = Parameters.Confinement;
                const auto AddWall = [&](const MDSRealType Coordinate, const MDSRealType Minimum, const MDSRealType Maximum, MDSRealType& ForceComponent)
                {
                    const MDSRealType Outside = Coordinate < Minimum ? Coordinate - Minimum : (Coordinate > Maximum ? Coordinate - Maximum : 0.0);
                    E.Confinement += Box.ForceConstant * Outside * Outside;
                    ForceComponent -= 2.0 * Box.ForceConstant * Outside;
                };
                AddWall(Xi.X, Box.Minimum.X, Box.Maximum.X, F.X);
                AddWall(Xi.Y, Box.Minimum.Y, Box.Maximum.Y, F.Y);
                AddWall(Xi.Z, Box.Minimum.Z, Box.Maximum.Z, F.Z);
            }

            Forces[Atom] = F;
        }
        Energies = E;
    }
}
