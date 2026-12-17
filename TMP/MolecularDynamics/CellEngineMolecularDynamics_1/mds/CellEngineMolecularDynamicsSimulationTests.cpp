
// TESTS OF THE MOLECULAR DYNAMICS MODULE (no MPI needed; the MPI tests are in CellEngineMolecularDynamicsSimulationTestsMPI.cpp)
//
// Build:   g++ -std=c++23 -O3 -pthread CellEngineMolecularDynamicsSimulation{Tests,SystemBuilder,ForceEngine,NeighborList,ParallelExecution,FlexibleMolecules,RigidBodies}.cpp -o MDSTests
// Run:     ./MDSTests <directory with 117E.pdb, dna.pdb, dna-rna.pdb> <directory with peptide.prmtop ...> [number of threads] [names of tests ...]
//
// Every test prints the numbers it measured and PASS or FAIL. The program returns the number of failed checks.

#include <map>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <functional>
#include <unordered_map>

#include "CellEngineMolecularDynamicsSimulationTypes.h"
#include "CellEngineMolecularDynamicsSimulationRigidBodies.h"
#include "CellEngineMolecularDynamicsSimulationSystemBuilder.h"
#include "CellEngineMolecularDynamicsSimulationParticlesProvider.h"
#include "CellEngineMolecularDynamicsSimulationFlexibleMolecules.h"
#include "CellEngineMolecularDynamicsSimulationParallelExecution.h"
#include "CellEngineMolecularDynamicsSimulationEnvironmentConstants.h"

using namespace std;
using namespace CellEngineMDS;

namespace
{
    string StructuresDirectory = ".", ForceFieldDirectory = ".";
    UnsignedInt NumberOfThreadsForTests = 2;
    int NumberOfFailedChecks = 0;

    void Check(const bool Condition, const string& Text)
    {
        printf("    %s  %s\n", Condition == true ? "PASS" : "FAIL", Text.c_str());
        if (Condition == false)
            NumberOfFailedChecks++;
        fflush(stdout);
    }

    string Scientific(const double Value)
    {
        char Buffer[32];
        snprintf(Buffer, sizeof(Buffer), "%.1e", Value);
        return Buffer;
    }

    double GetSecondsSince(const chrono::steady_clock::time_point Start)
    {
        return chrono::duration<double>(chrono::steady_clock::now() - Start).count();
    }

    // small reproducible generator of random numbers for the tests
    struct TestRandom
    {
        uint64_t State;
        explicit TestRandom(const uint64_t Seed) : State(Seed) {}
        double Uniform() { State = MixBits64(State); return UniformRandomNumberFromBits(State); }
        Quaternion RandomRotation()
        {
            Quaternion Q{ Uniform() - 0.5, Uniform() - 0.5, Uniform() - 0.5, Uniform() - 0.5 };
            Q.Normalize();
            return Q;
        }
    };

    Vector3 ComputeCentroid(const vector<AtomInputData>& Atoms)
    {
        Vector3 Sum;
        for (const AtomInputData& Atom : Atoms)
            Sum += Atom.Position;
        return Sum / static_cast<double>(Atoms.size());
    }

    // rotates the atoms around their centroid and puts the centroid at NewCenter
    vector<AtomInputData> PlaceAtoms(vector<AtomInputData> Atoms, const Quaternion& Rotation, const Vector3& NewCenter)
    {
        const Vector3 Center = ComputeCentroid(Atoms);
        for (AtomInputData& Atom : Atoms)
            Atom.Position = NewCenter + Rotation.Rotate(Atom.Position - Center);
        return Atoms;
    }

    vector<Vector3> GetPositions(const vector<AtomInputData>& Atoms)
    {
        vector<Vector3> Positions;
        for (const AtomInputData& Atom : Atoms)
            Positions.push_back(Atom.Position);
        return Positions;
    }

    double ComputeRMSDAfterSuperposition(const vector<Vector3>& A, const vector<Vector3>& B)
    {
        Quaternion Rotation;
        Vector3 CenterFrom, CenterTo;
        return ComputeBestSuperposition(A, B, Rotation, CenterFrom, CenterTo);
    }

    uint64_t HashPositions(const vector<Vector3>& Positions)
    {
        uint64_t Hash = 1469598103934665603ULL;
        const auto* Bytes = reinterpret_cast<const unsigned char*>(Positions.data());
        for (UnsignedInt Index = 0; Index < Positions.size() * sizeof(Vector3); ++Index)
            Hash = (Hash ^ Bytes[Index]) * 1099511628211ULL;
        return Hash;
    }

    ParticleInputDescription MakeDescription(const UnsignedInt UniqueId, const UnsignedInt KindId, const UnsignedInt AssemblyId = 0, const ParticleRoleInSimulation Role = ParticleRoleInSimulation::Mobile)
    {
        ParticleInputDescription Description;
        Description.UniqueId = UniqueId;
        Description.KindId = KindId;
        Description.AssemblyId = AssemblyId;
        Description.Role = Role;
        return Description;
    }

    const vector<AtomInputData>& GetChain(const string& FileName, const string& Chain)
    {
        static map<string, vector<AtomInputData>> Cache;
        const string Key = FileName + ":" + Chain;
        if (Cache.find(Key) == Cache.end())
        {
            Cache[Key] = ReadAtomsFromPDBFile(StructuresDirectory + "/" + FileName, true, true, Chain);
            if (Cache[Key].empty() == true)
                throw runtime_error("no atoms read from " + StructuresDirectory + "/" + FileName + " chain " + Chain);
        }
        return Cache[Key];
    }

    // the largest relative difference between the computed forces and the forces obtained by numerical differentiation of the energy
    template <class SimulationType>
    double MeasureLargestGradientError(SimulationType& Simulation, const function<vector<Vector3>()>& GetForces, const UnsignedInt NumberOfSampledAtoms, const uint64_t Seed)
    {
        MolecularDynamicsSystem& System = *Simulation.GetSystemPointer();
        Simulation.ComputeForcesNow();
        const vector<Vector3> Forces = GetForces();
        TestRandom Random(Seed);
        const double Step = 1e-4;
        double LargestError = 0;
        for (UnsignedInt Sample = 0; Sample < NumberOfSampledAtoms; ++Sample)
        {
            UnsignedInt Atom = static_cast<UnsignedInt>(Random.Uniform() * static_cast<double>(System.GetNumberOfAtoms()));
            while (System.Frozen[Atom] != 0)
                Atom = (Atom + 1) % System.GetNumberOfAtoms();
            for (int Axis = 0; Axis < 3; ++Axis)
            {
                double& Coordinate = Axis == 0 ? System.Positions[Atom].X : (Axis == 1 ? System.Positions[Atom].Y : System.Positions[Atom].Z);
                const double Original = Coordinate;
                Coordinate = Original + Step;
                Simulation.ComputeForcesNow();
                const double EnergyPlus = Simulation.GetStateReport().PotentialEnergy;
                Coordinate = Original - Step;
                Simulation.ComputeForcesNow();
                const double EnergyMinus = Simulation.GetStateReport().PotentialEnergy;
                Coordinate = Original;
                const double Numerical = -(EnergyPlus - EnergyMinus) / (2.0 * Step);
                const double Analytical = Axis == 0 ? Forces[Atom].X : (Axis == 1 ? Forces[Atom].Y : Forces[Atom].Z);
                LargestError = max(LargestError, fabs(Numerical - Analytical) / max(1.0, fabs(Analytical)));
            }
        }
        Simulation.ComputeForcesNow();
        return LargestError;
    }

    // =================================================================================================================================
    // 1. forces are exact derivatives of the energy
    // =================================================================================================================================
    void TestGradients()
    {
        printf("TEST gradients: forces compared with numerical derivatives of the energy (relative error must be below 1e-5)\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        const auto Parallel = ParallelExecutionContext::Create(NumberOfThreadsForTests);
        TestRandom Random(11);

        {
            // two protein chains as two separate molecules pushed into each other a little: all bonded terms, native contacts, repulsion between molecules, electrostatics
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            Provider.AddParticle(MakeDescription(1, 100), GetChain("117E.pdb", "A"));
            vector<AtomInputData> ChainB = GetChain("117E.pdb", "B");
            const Vector3 Shift = (ComputeCentroid(GetChain("117E.pdb", "A")) - ComputeCentroid(ChainB)) * 0.08;
            for (AtomInputData& Atom : ChainB)
                Atom.Position += Shift;
            Provider.AddParticle(MakeDescription(2, 101), ChainB);
            FlexibleSimulationParameters Parameters;
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
            // random displacements so that no term sits exactly in its minimum
            for (Vector3& Position : Simulation.GetSystemPointer()->Positions)
                Position += Vector3{ Random.Uniform() - 0.5, Random.Uniform() - 0.5, Random.Uniform() - 0.5 } * 0.3;
            const double Error = MeasureLargestGradientError(Simulation, [&]{ return Simulation.GetForces(); }, 40, 5);
            const SimulationStateReport Report = Simulation.GetStateReport();
            printf("    all heavy atoms, 2 molecules: %llu atoms, energy terms [kcal/mol]: bonds %.1f angles %.1f dihedrals %.1f ring/improper %.1f contacts %.1f short range %.1f electrostatics %.2f\n", static_cast<unsigned long long>(Simulation.GetSystem().GetNumberOfAtoms()),
                   Report.PotentialEnergyTermsValues.Bonds, Report.PotentialEnergyTermsValues.Angles, Report.PotentialEnergyTermsValues.PeriodicDihedrals, Report.PotentialEnergyTermsValues.HarmonicDihedrals, Report.PotentialEnergyTermsValues.NativeContacts, Report.PotentialEnergyTermsValues.ShortRangeNonbonded, Report.PotentialEnergyTermsValues.Electrostatics);
            Check(Error < 1e-5, "all heavy atoms model, largest relative error " + Scientific(Error));
        }
        {
            // the same with attraction between molecules and with a box
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            Provider.AddParticle(MakeDescription(1, 100), GetChain("117E.pdb", "A"));
            Provider.AddParticle(MakeDescription(2, 101), GetChain("117E.pdb", "B"));
            FlexibleSimulationParameters Parameters;
            Parameters.Nonbonded.IntermolecularInteraction = IntermolecularInteractionKind::LennardJones;
            Parameters.Nonbonded.Electrostatics = ElectrostaticsModelKind::DistanceDependentDielectric;
            Parameters.Nonbonded.Confinement.Enabled = true;
            Parameters.Nonbonded.Confinement.Minimum = ComputeCentroid(GetChain("117E.pdb", "A")) - Vector3{ 20, 20, 20 };
            Parameters.Nonbonded.Confinement.Maximum = ComputeCentroid(GetChain("117E.pdb", "A")) + Vector3{ 20, 20, 20 };
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
            for (Vector3& Position : Simulation.GetSystemPointer()->Positions)
                Position += Vector3{ Random.Uniform() - 0.5, Random.Uniform() - 0.5, Random.Uniform() - 0.5 } * 0.3;
            const double Error = MeasureLargestGradientError(Simulation, [&]{ return Simulation.GetForces(); }, 40, 6);
            Check(Error < 1e-5, "Lennard-Jones attraction + distance dependent dielectric + walls of the box, largest relative error " + Scientific(Error));
        }
        {
            // one bead per residue: the dimer with its ions as one assembly
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            Provider.AddParticle(MakeDescription(1, 100, 1), GetChain("117E.pdb", "A"));
            Provider.AddParticle(MakeDescription(2, 101, 1), GetChain("117E.pdb", "B"));
            CellEngineCoarseGrainedMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, CellEngineCoarseGrainedMolecularDynamicsSimulation::GetRecommendedParameters(), Parallel);
            for (Vector3& Position : Simulation.GetSystemPointer()->Positions)
                Position += Vector3{ Random.Uniform() - 0.5, Random.Uniform() - 0.5, Random.Uniform() - 0.5 } * 0.5;
            const double Error = MeasureLargestGradientError(Simulation, [&]{ return Simulation.GetForces(); }, 40, 7);
            printf("    one bead per residue: %llu beads, %llu bonds, %llu native contacts\n", static_cast<unsigned long long>(Simulation.GetSystem().GetNumberOfAtoms()), static_cast<unsigned long long>(Simulation.GetSystem().Bonds.size()), static_cast<unsigned long long>(Simulation.GetSystem().NativeContacts.size()));
            Check(Error < 1e-5, "one bead per residue model, largest relative error " + Scientific(Error));
        }
        {
            // rigid bodies: forces on atoms of two bodies in contact
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            Provider.AddParticle(MakeDescription(1, 100), GetChain("117E.pdb", "A"));
            vector<AtomInputData> ChainB = GetChain("117E.pdb", "B");
            const Vector3 Shift = (ComputeCentroid(GetChain("117E.pdb", "A")) - ComputeCentroid(ChainB)) * 0.05;
            for (AtomInputData& Atom : ChainB)
                Atom.Position += Shift;
            Provider.AddParticle(MakeDescription(2, 101), ChainB);
            RigidBodySimulationParameters Parameters;
            CellEngineRigidBodyBrownianDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
            const double Error = MeasureLargestGradientError(Simulation, [&]{ return Simulation.GetForcesOnAtoms(); }, 40, 8);
            Check(Error < 1e-5, "rigid bodies (forces between atoms of two bodies), largest relative error " + Scientific(Error));
        }
    }

    // =================================================================================================================================
    // 2. integrator: energy conservation without thermostat, temperature with thermostat, stability of the structure
    // =================================================================================================================================
    void TestDynamicsOfOneProtein()
    {
        printf("TEST dynamics: one protein chain (117E chain A), all heavy atoms model\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        const auto Parallel = ParallelExecutionContext::Create(NumberOfThreadsForTests);
        const vector<Vector3> NativePositions = GetPositions(GetChain("117E.pdb", "A"));

        for (const double TimeStep : { 0.001, 0.002 })
        {
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            Provider.AddParticle(MakeDescription(1, 100), GetChain("117E.pdb", "A"));
            FlexibleSimulationParameters Parameters;
            Parameters.TimeStepInPicoseconds = TimeStep;
            Parameters.FrictionPerPicosecond = 0.0;
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
            Simulation.AssignVelocities(Environment.TemperatureInKelvins);
            Simulation.RunSteps(static_cast<UnsignedInt>(1.0 / TimeStep)); // 1 ps: the energy is shared between kinetic and potential
            double MinimalEnergy = 1e300, MaximalEnergy = -1e300, KineticEnergy = 0;
            const UnsignedInt NumberOfBlocks = 20, StepsInBlock = static_cast<UnsignedInt>(0.2 / TimeStep);
            for (UnsignedInt Block = 0; Block < NumberOfBlocks; ++Block)
            {
                Simulation.RunSteps(StepsInBlock);
                const SimulationStateReport Report = Simulation.GetStateReport();
                MinimalEnergy = min(MinimalEnergy, Report.KineticEnergy + Report.PotentialEnergy);
                MaximalEnergy = max(MaximalEnergy, Report.KineticEnergy + Report.PotentialEnergy);
                KineticEnergy = Report.KineticEnergy;
            }
            const double RelativeChange = (MaximalEnergy - MinimalEnergy) / KineticEnergy;
            printf("    no thermostat, time step %.0f fs, 4 ps: total energy between %.3f and %.3f kcal/mol, kinetic energy %.1f\n", TimeStep * 1000, MinimalEnergy, MaximalEnergy, KineticEnergy);
            Check(RelativeChange < 0.01, "total energy is conserved: change / kinetic energy = " + Scientific(RelativeChange));
        }
        {
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            Provider.AddParticle(MakeDescription(1, 100), GetChain("117E.pdb", "A"));
            FlexibleSimulationParameters Parameters;
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
            Simulation.AssignVelocities();
            const auto Start = chrono::steady_clock::now();
            Simulation.RunSteps(2000);
            double SumOfTemperatures = 0;
            const UnsignedInt NumberOfBlocks = 40;
            for (UnsignedInt Block = 0; Block < NumberOfBlocks; ++Block)
            {
                Simulation.RunSteps(100);
                SumOfTemperatures += Simulation.GetStateReport().TemperatureInKelvins;
            }
            const double Seconds = GetSecondsSince(Start), AverageTemperature = SumOfTemperatures / NumberOfBlocks;
            const double RMSD = ComputeRMSDAfterSuperposition(NativePositions, Simulation.GetSystem().Positions);
            printf("    Langevin thermostat, 2 fs, 12 ps: average temperature %.1f K (target %.1f), RMSD from the starting structure %.2f A, %.0f steps/s with %llu thread(s), lists rebuilt %llu times\n", AverageTemperature, Environment.TemperatureInKelvins, RMSD,
                   6000 / Seconds, static_cast<unsigned long long>(NumberOfThreadsForTests), static_cast<unsigned long long>(Simulation.GetForceEngine().GetNumberOfListRebuilds()));
            Check(fabs(AverageTemperature - Environment.TemperatureInKelvins) < 6.0, "the thermostat keeps the temperature of the cell");
            Check(RMSD > 0.2 && RMSD < 2.5, "the molecule fluctuates around its native structure and does not unfold");
            Simulation.WriteResultsBackToParticles();
            Check(ComputeRMSDAfterSuperposition(GetPositions(Provider.Particles[0].Atoms), Simulation.GetSystem().Positions) < 1e-9, "new positions are written back to the particle");
        }
    }

    // =================================================================================================================================
    // 3. a molecular machine: several chains and ions as one assembly, all atoms and one bead per residue; nucleic acids
    // =================================================================================================================================
    void TestMolecularMachines()
    {
        printf("TEST machines: assemblies of several particles simulated as one molecule\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        const auto Parallel = ParallelExecutionContext::Create(NumberOfThreadsForTests);

        const auto RunAssembly = [&](const string& Name, const vector<vector<AtomInputData>>& Parts, const bool CoarseGrained, const UnsignedInt NumberOfSteps, const double MaximalRMSD)
        {
            MolecularDynamicsSystemBuilder Builder(Environment);
            InMemoryParticlesProvider Provider;
            vector<Vector3> StartPositionsOfAtoms;
            for (UnsignedInt Part = 0; Part < Parts.size(); ++Part)
            {
                Provider.AddParticle(MakeDescription(Part + 1, 200 + Part, 1), Parts[Part]);
                for (const AtomInputData& Atom : Parts[Part])
                    StartPositionsOfAtoms.push_back(Atom.Position);
            }
            unique_ptr<FlexibleMoleculesSimulation> Simulation;
            if (CoarseGrained == true)
                Simulation = make_unique<CellEngineCoarseGrainedMolecularDynamicsSimulation>(Provider, Builder, Environment, CellEngineCoarseGrainedMolecularDynamicsSimulation::GetRecommendedParameters(), Parallel);
            else
                Simulation = make_unique<CellEngineAllAtomMolecularDynamicsSimulation>(Provider, Builder, Environment, FlexibleSimulationParameters{}, Parallel);
            const MolecularDynamicsSystem& System = Simulation->GetSystem();
            const vector<Vector3> StartPositions = System.Positions;
            Simulation->AssignVelocities();
            const auto Start = chrono::steady_clock::now();
            Simulation->RunSteps(NumberOfSteps / 2);
            // the temperature of a small system fluctuates strongly (20 beads: +-55 K), so it is averaged over the second half of the run
            double SumOfTemperatures = 0;
            const UnsignedInt NumberOfBlocks = 100;
            for (UnsignedInt Block = 0; Block < NumberOfBlocks; ++Block)
            {
                Simulation->RunSteps(NumberOfSteps / 2 / NumberOfBlocks);
                SumOfTemperatures += Simulation->GetStateReport().TemperatureInKelvins;
            }
            const double Seconds = GetSecondsSince(Start);
            const SimulationStateReport Report = Simulation->GetStateReport();
            const double RMSD = ComputeRMSDAfterSuperposition(StartPositions, System.Positions);
            printf("    %s, %s: %llu simulated particles (%llu atoms in CellEngine), %llu bonds, %llu native contacts, %llu steps = %.1f ps in %.1f s, average T = %.0f K, RMSD %.2f A\n", Name.c_str(), CoarseGrained == true ? "one bead per residue" : "all heavy atoms",
                   static_cast<unsigned long long>(System.GetNumberOfAtoms()), static_cast<unsigned long long>(StartPositionsOfAtoms.size()), static_cast<unsigned long long>(System.Bonds.size()), static_cast<unsigned long long>(System.NativeContacts.size()),
                   static_cast<unsigned long long>(NumberOfSteps), static_cast<double>(NumberOfSteps) * (CoarseGrained == true ? 0.010 : 0.002), Seconds, SumOfTemperatures / static_cast<double>(NumberOfBlocks), RMSD);
            Check(System.GetNumberOfMolecules() == 1, Name + ": the assembly is one molecule");
            Check(isfinite(Report.PotentialEnergy) && RMSD < MaximalRMSD, Name + ": the assembly keeps its structure");
            // atoms of CellEngine follow the simulated particles
            MolecularDynamicsSystemBuilder::WritePositionsBackToParticles(*Simulation->GetSystemPointer(), Provider);
            vector<Vector3> EndPositionsOfAtoms;
            for (const auto& Particle : Provider.Particles)
                for (const AtomInputData& Atom : Particle.Atoms)
                    EndPositionsOfAtoms.push_back(Atom.Position);
            const double RMSDOfAtoms = ComputeRMSDAfterSuperposition(StartPositionsOfAtoms, EndPositionsOfAtoms);
            Check(RMSDOfAtoms > 0.05 && RMSDOfAtoms < MaximalRMSD + 0.5, Name + ": atoms of the CellEngine particles were moved (RMSD of all atoms " + to_string(RMSDOfAtoms) + " A)");
        };

        const vector<vector<AtomInputData>> Dimer{ GetChain("117E.pdb", "A"), GetChain("117E.pdb", "B") };
        RunAssembly("pyrophosphatase dimer with ions", Dimer, false, 2000, 2.5);
        RunAssembly("pyrophosphatase dimer with ions", Dimer, true, 20000, 3.0);

        for (const string FileName : { "dna.pdb", "dna-rna.pdb" })
        {
            // every chain of the nucleic acid is one particle of the assembly
            const vector<AtomInputData> AllAtoms = ReadAtomsFromPDBFile(StructuresDirectory + "/" + FileName, true, true, "");
            vector<vector<AtomInputData>> Chains;
            for (const AtomInputData& Atom : AllAtoms)
            {
                if (Chains.empty() == true || strcmp(Chains.back().back().Chain, Atom.Chain) != 0)
                    Chains.emplace_back();
                Chains.back().push_back(Atom);
            }
            RunAssembly(FileName + " (" + to_string(Chains.size()) + " chains)", Chains, false, 2000, 3.0);
            // a double helix of 10 base pairs has only one native contact per bead: it stays together but fluctuates more than a protein (average RMSD 2.5 A, see the documentation)
            RunAssembly(FileName + " (" + to_string(Chains.size()) + " chains)", Chains, true, 50000, 5.0);
        }
    }

    // =================================================================================================================================
    // 4. the result does not depend on the number of threads
    // =================================================================================================================================
    void TestThreads()
    {
        printf("TEST threads: positions after dynamics must be identical bit by bit for every number of threads\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        vector<uint64_t> HashesFlexible, HashesRigid;
        vector<double> SecondsFlexible;
        const vector<UnsignedInt> ThreadCounts{ 1, 2, 3, 4, 7 };
        for (const UnsignedInt NumberOfThreads : ThreadCounts)
        {
            const auto Parallel = ParallelExecutionContext::Create(NumberOfThreads);
            {
                MolecularDynamicsSystemBuilder Builder(Environment);
                InMemoryParticlesProvider Provider;
                Provider.AddParticle(MakeDescription(1, 100), GetChain("117E.pdb", "A"));
                Provider.AddParticle(MakeDescription(2, 101), GetChain("117E.pdb", "B"));
                CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, FlexibleSimulationParameters{}, Parallel);
                Simulation.AssignVelocities();
                const auto Start = chrono::steady_clock::now();
                Simulation.RunSteps(400);
                SecondsFlexible.push_back(GetSecondsSince(Start));
                HashesFlexible.push_back(HashPositions(Simulation.GetSystem().Positions));
            }
            {
                MolecularDynamicsSystemBuilder Builder(Environment);
                InMemoryParticlesProvider Provider;
                TestRandom Random(3);
                for (UnsignedInt Index = 0; Index < 8; ++Index)
                    Provider.AddParticle(MakeDescription(Index + 1, 100), PlaceAtoms(GetChain("117E.pdb", "A"), Random.RandomRotation(), Vector3{ 45.0 * static_cast<double>(Index % 2), 45.0 * static_cast<double>((Index / 2) % 2), 45.0 * static_cast<double>(Index / 4) }));
                CellEngineRigidBodyBrownianDynamicsSimulation Simulation(Provider, Builder, Environment, RigidBodySimulationParameters{}, Parallel);
                Simulation.RelaxOverlaps(50);
                Simulation.RunSteps(200);
                HashesRigid.push_back(HashPositions(Simulation.GetSystem().Positions));
            }
        }
        for (UnsignedInt Index = 0; Index < ThreadCounts.size(); ++Index)
            printf("    %llu thread(s): flexible %016llx (%.2f s), rigid %016llx\n", static_cast<unsigned long long>(ThreadCounts[Index]), static_cast<unsigned long long>(HashesFlexible[Index]), SecondsFlexible[Index], static_cast<unsigned long long>(HashesRigid[Index]));
        Check(all_of(HashesFlexible.begin(), HashesFlexible.end(), [&](const uint64_t Hash){ return Hash == HashesFlexible[0]; }), "flexible molecules: identical positions for 1, 2, 3, 4 and 7 threads");
        Check(all_of(HashesRigid.begin(), HashesRigid.end(), [&](const uint64_t Hash){ return Hash == HashesRigid[0]; }), "rigid bodies: identical positions for 1, 2, 3, 4 and 7 threads");
    }

    // =================================================================================================================================
    // 5. Brownian dynamics of rigid bodies: free diffusion with rotation agrees with the theory
    // =================================================================================================================================
    void TestFreeDiffusionOfRigidBodies()
    {
        printf("TEST diffusion: 600 copies of a small rigid molecule far from each other; translation and rotation compared with the Stokes-Einstein theory\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        const auto Parallel = ParallelExecutionContext::Create(NumberOfThreadsForTests);
        MolecularDynamicsSystemBuilder Builder(Environment);
        InMemoryParticlesProvider Provider;
        const vector<AtomInputData>& Chain = GetChain("117E.pdb", "A");
        const vector<AtomInputData> Fragment(Chain.begin(), Chain.begin() + 120);
        const UnsignedInt NumberOfBodies = 600;
        for (UnsignedInt Index = 0; Index < NumberOfBodies; ++Index)
            Provider.AddParticle(MakeDescription(Index + 1, 300), PlaceAtoms(Fragment, Quaternion{}, Vector3{ 400.0 * static_cast<double>(Index % 10), 400.0 * static_cast<double>((Index / 10) % 10), 400.0 * static_cast<double>(Index / 100) }));
        RigidBodySimulationParameters Parameters;
        CellEngineRigidBodyBrownianDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
        const vector<RigidBodyState> StartStates = Simulation.GetStates();
        const RigidBodyProperties Properties = Simulation.GetProperties()[0];
        const UnsignedInt NumberOfSteps = 1000;
        Simulation.RunSteps(NumberOfSteps);
        const double Time = static_cast<double>(NumberOfSteps) * Parameters.TimeStepInPicoseconds;
        double SumOfSquaredDisplacements = 0, SumOfCosines = 0;
        for (UnsignedInt Body = 0; Body < NumberOfBodies; ++Body)
        {
            SumOfSquaredDisplacements += LengthSquared(Simulation.GetStates()[Body].Center - StartStates[Body].Center);
            // the X axis of the body after the rotation; <cos> = exp(-2 Dr t)
            SumOfCosines += Simulation.GetStates()[Body].Orientation.Rotate(Vector3{ 1, 0, 0 }).X;
        }
        const double MeasuredDt = SumOfSquaredDisplacements / static_cast<double>(NumberOfBodies) / (6.0 * Time);
        const double MeasuredCosine = SumOfCosines / static_cast<double>(NumberOfBodies), ExpectedCosine = exp(-2.0 * Properties.RotationalDiffusionCoefficient * Time);
        printf("    radius of gyration %.1f A, hydrodynamic radius %.1f A\n", Properties.RadiusOfGyration, Properties.HydrodynamicRadius);
        printf("    translation: D measured %.4f A^2/ps, theory %.4f A^2/ps (= %.0f um^2/s)\n", MeasuredDt, Properties.TranslationalDiffusionCoefficient, Properties.TranslationalDiffusionCoefficient * 1e4);
        printf("    rotation: <cos> measured %.3f, theory exp(-2 Dr t) = %.3f (Dr = %.2e rad^2/ps)\n", MeasuredCosine, ExpectedCosine, Properties.RotationalDiffusionCoefficient);
        Check(fabs(MeasuredDt / Properties.TranslationalDiffusionCoefficient - 1.0) < 0.12, "translational diffusion agrees with the theory (statistical error of the test about 5%)");
        Check(fabs(MeasuredCosine - ExpectedCosine) < 0.05, "rotational diffusion agrees with the theory");
        // rigidity: distances between atoms of one body did not change
        const MolecularDynamicsSystem& System = Simulation.GetSystem();
        double LargestChange = 0;
        for (UnsignedInt Atom = 1; Atom < 120; ++Atom)
            LargestChange = max(LargestChange, fabs(Length(System.Positions[Atom] - System.Positions[0]) - Length(Fragment[Atom].Position - Fragment[0].Position)));
        Check(LargestChange < 1e-9, "bodies stay rigid after 1000 rotations (largest change of a distance " + Scientific(LargestChange) + " A)");
    }

    // =================================================================================================================================
    // 6. a crowded sector: proteins packed like in the cytoplasm, Brownian dynamics with collisions
    // =================================================================================================================================
    void TestCrowdedSector()
    {
        printf("TEST crowded: 64 proteins (117E chain A, 32 kDa, 2232 heavy atoms each) in a box of 224 A (5.4 sectors of CellEngine), rigid body Brownian dynamics\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        const auto Parallel = ParallelExecutionContext::Create(NumberOfThreadsForTests);
        MolecularDynamicsSystemBuilder Builder(Environment);
        InMemoryParticlesProvider Provider;
        TestRandom Random(2026);
        const double BoxSize = 224.0;
        // 4 x 4 x 4 lattice with random shifts and random orientations: 300 g/l like in the cytoplasm, bodies overlap at the start
        const UnsignedInt PerSide = 4;
        const double Spacing = BoxSize / PerSide;
        for (UnsignedInt Index = 0; Index < PerSide * PerSide * PerSide; ++Index)
        {
            const Vector3 Center{ (static_cast<double>(Index % PerSide) + 0.5 + 0.3 * (Random.Uniform() - 0.5)) * Spacing, (static_cast<double>((Index / PerSide) % PerSide) + 0.5 + 0.3 * (Random.Uniform() - 0.5)) * Spacing, (static_cast<double>(Index / (PerSide * PerSide)) + 0.5 + 0.3 * (Random.Uniform() - 0.5)) * Spacing };
            Provider.AddParticle(MakeDescription(Index + 1, 100), PlaceAtoms(GetChain("117E.pdb", "A"), Random.RandomRotation(), Center));
        }
        RigidBodySimulationParameters Parameters;
        Parameters.Nonbonded.Confinement.Enabled = true;
        Parameters.Nonbonded.Confinement.Minimum = Vector3{ 25, 25, 25 };
        Parameters.Nonbonded.Confinement.Maximum = Vector3{ BoxSize - 25, BoxSize - 25, BoxSize - 25 };
        CellEngineRigidBodyBrownianDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
        const MolecularDynamicsSystem& System = Simulation.GetSystem();
        const UnsignedInt NumberOfBodies = System.GetNumberOfMolecules();
        const double MassInDaltons = Simulation.GetProperties()[0].Mass * static_cast<double>(NumberOfBodies);
        const double Concentration = MassInDaltons / Units::AvogadroConstant / (BoxSize * BoxSize * BoxSize * 1e-27);
        printf("    %llu bodies, %llu atoms, %.0f g/l\n", static_cast<unsigned long long>(NumberOfBodies), static_cast<unsigned long long>(System.GetNumberOfAtoms()), Concentration);

        const auto CountOverlaps = [&](const double Distance)
        {
            // pairs of atoms of different bodies closer than Distance
            UniformCellGrid Grid;
            Grid.Build(System.Positions.data(), nullptr, System.GetNumberOfAtoms(), Distance);
            UnsignedInt Count = 0;
            for (AtomIndexType Atom = 0; Atom < System.GetNumberOfAtoms(); ++Atom)
                Grid.ForEachAtomNear(System.Positions[Atom], [&](const AtomIndexType Other)
                {
                    if (Other > Atom && System.MoleculeOfAtom[Other] != System.MoleculeOfAtom[Atom] && LengthSquared(System.Positions[Other] - System.Positions[Atom]) < Distance * Distance)
                        Count++;
                });
            return Count;
        };

        const UnsignedInt OverlapsAtStart = CountOverlaps(2.5);
        auto Start = chrono::steady_clock::now();
        const UnsignedInt RelaxationSteps = Simulation.RelaxOverlaps(3000, 5.0);
        const double RelaxationSeconds = GetSecondsSince(Start);
        const UnsignedInt OverlapsAfterRelaxation = CountOverlaps(2.5);
        printf("    pairs of atoms of different bodies closer than 2.5 A: %llu at the start, %llu after %llu relaxation steps (%.1f s)\n", static_cast<unsigned long long>(OverlapsAtStart), static_cast<unsigned long long>(OverlapsAfterRelaxation), static_cast<unsigned long long>(RelaxationSteps), RelaxationSeconds);
        Check(OverlapsAtStart > 100 && OverlapsAfterRelaxation == 0, "RelaxOverlaps removes all overlaps of a randomly packed sector");

        const vector<RigidBodyState> StartStates = Simulation.GetStates();
        const UnsignedInt NumberOfSteps = 2000;
        Start = chrono::steady_clock::now();
        Simulation.RunSteps(NumberOfSteps);
        const double Seconds = GetSecondsSince(Start);
        double SumOfSquaredDisplacements = 0;
        for (UnsignedInt Body = 0; Body < NumberOfBodies; ++Body)
            SumOfSquaredDisplacements += LengthSquared(Simulation.GetStates()[Body].Center - StartStates[Body].Center);
        const double Time = static_cast<double>(NumberOfSteps) * Parameters.TimeStepInPicoseconds;
        const double MeasuredDt = SumOfSquaredDisplacements / static_cast<double>(NumberOfBodies) / (6.0 * Time), FreeDt = Simulation.GetProperties()[0].TranslationalDiffusionCoefficient;
        const RigidBodiesStateReport Report = Simulation.GetStateReport();
        const UnsignedInt OverlapsAtEnd = CountOverlaps(2.2);
        printf("    %llu steps = %.0f ns in %.1f s (%.0f steps/s with %llu thread(s)), lists rebuilt %llu times\n", static_cast<unsigned long long>(NumberOfSteps), Time / 1000, Seconds, static_cast<double>(NumberOfSteps) / Seconds, static_cast<unsigned long long>(NumberOfThreadsForTests), static_cast<unsigned long long>(Simulation.GetForceEngine().GetNumberOfListRebuilds()));
        printf("    diffusion in the crowd over %.0f ns: %.4f A^2/ps = %.2f of the free value %.4f A^2/ps; potential energy %.1f kcal/mol, moves limited in the last step: %llu\n", Time / 1000, MeasuredDt, MeasuredDt / FreeDt, FreeDt, Report.PotentialEnergy, static_cast<unsigned long long>(Report.NumberOfLimitedMovesInLastStep));
        Check(OverlapsAtEnd == 0, "no atoms of different bodies closer than 2.2 A after the dynamics");
        Check(MeasuredDt < FreeDt && MeasuredDt > 0.05 * FreeDt, "collisions slow the diffusion down but the bodies are not stuck");
        bool AllInside = true;
        for (const RigidBodyState& State : Simulation.GetStates())
            AllInside = AllInside && State.Center.X > 15 && State.Center.X < BoxSize - 15 && State.Center.Y > 15 && State.Center.Y < BoxSize - 15 && State.Center.Z > 15 && State.Center.Z < BoxSize - 15;
        Check(AllInside, "the centers of all bodies stay inside the box");
    }

    // =================================================================================================================================
    // 7. one mobile particle among frozen neighbors (local simulation inside a sector), energy accounting with frozen atoms
    // =================================================================================================================================
    void TestFrozenEnvironment()
    {
        printf("TEST frozen: chain A moves, chain B is a frozen environment\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        const auto Parallel = ParallelExecutionContext::Create(NumberOfThreadsForTests);
        MolecularDynamicsSystemBuilder Builder(Environment);
        InMemoryParticlesProvider Provider;
        Provider.AddParticle(MakeDescription(1, 100), GetChain("117E.pdb", "A"));
        Provider.AddParticle(MakeDescription(2, 101, 0, ParticleRoleInSimulation::FrozenEnvironment), GetChain("117E.pdb", "B"));
        FlexibleSimulationParameters Parameters;
        Parameters.FrictionPerPicosecond = 0.0;
        Parameters.TimeStepInPicoseconds = 0.001;
        CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
        const vector<Vector3> StartPositions = Simulation.GetSystem().Positions;
        const double GradientError = MeasureLargestGradientError(Simulation, [&]{ return Simulation.GetForces(); }, 30, 9);
        Check(GradientError < 1e-5, "forces on mobile atoms next to frozen atoms are derivatives of the reported energy, largest relative error " + Scientific(GradientError));
        Simulation.AssignVelocities();
        Simulation.RunSteps(1000);
        const SimulationStateReport Report1 = Simulation.GetStateReport();
        Simulation.RunSteps(2000);
        const SimulationStateReport Report2 = Simulation.GetStateReport();
        const double Change = fabs(Report2.KineticEnergy + Report2.PotentialEnergy - Report1.KineticEnergy - Report1.PotentialEnergy) / Report2.KineticEnergy;
        Check(Change < 0.01, "total energy is conserved, change / kinetic energy = " + Scientific(Change));
        const UnsignedInt FirstFrozen = Simulation.GetSystem().Molecules[1].FirstAtom;
        bool FrozenDidNotMove = true, MobileMoved = false;
        for (UnsignedInt Atom = 0; Atom < StartPositions.size(); ++Atom)
            if (Atom >= FirstFrozen)
                FrozenDidNotMove = FrozenDidNotMove && LengthSquared(Simulation.GetSystem().Positions[Atom] - StartPositions[Atom]) == 0.0;
            else
                MobileMoved = MobileMoved || LengthSquared(Simulation.GetSystem().Positions[Atom] - StartPositions[Atom]) > 0.01;
        Check(FrozenDidNotMove && MobileMoved && Report2.NumberOfMobileAtoms == FirstFrozen, "frozen atoms did not move, mobile atoms moved");
    }

    // =================================================================================================================================
    // 8. classical force field from AMBER files: energies and forces compared with OpenMM
    // =================================================================================================================================
    void TestForceFieldFromFile()
    {
        printf("TEST forcefield: peptide of 12 residues with the AMBER ff14SB force field; reference values computed by OpenMM from the same files\n");
        const string Base = ForceFieldDirectory + "/peptide";
        ifstream ReferenceFile(Base + "_reference.txt");
        if (ReferenceFile.is_open() == false)
        {
            printf("    SKIPPED: %s_reference.txt not found (create it with make_reference.py)\n", Base.c_str());
            return;
        }
        UnsignedInt NumberOfAtoms = 0;
        ReferenceFile >> NumberOfAtoms;
        map<string, double> ReferenceEnergies;
        for (int Line = 0; Line < 5; ++Line)
        {
            string Name;
            double Value;
            ReferenceFile >> Name >> Value;
            ReferenceEnergies[Name] = Value;
        }
        vector<Vector3> ReferenceForces(NumberOfAtoms);
        for (Vector3& Force : ReferenceForces)
            ReferenceFile >> Force.X >> Force.Y >> Force.Z;

        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        const auto Parallel = ParallelExecutionContext::Create(NumberOfThreadsForTests);
        const shared_ptr<ForceFieldMoleculeTopology> Topology = ReadForceFieldTopologyFromAmberFiles(Base + ".prmtop", Base + ".inpcrd");
        printf("    file: %llu atoms (%llu heavy), %llu bonds, %llu angles, %llu dihedral terms, %llu 1-4 pairs\n", static_cast<unsigned long long>(Topology->GetNumberOfAtoms()), static_cast<unsigned long long>(Topology->GetNumberOfHeavyAtoms()),
               static_cast<unsigned long long>(Topology->Bonds.size()), static_cast<unsigned long long>(Topology->Angles.size()), static_cast<unsigned long long>(Topology->PeriodicDihedrals.size()), static_cast<unsigned long long>(Topology->ScaledPairs.size()));
        Check(Topology->GetNumberOfAtoms() == NumberOfAtoms, "the number of atoms agrees with the reference");

        {
            // vacuum conditions of the reference: dielectric constant 1, no screening, no cutoffs, no soft core
            MolecularDynamicsSystemBuilder Builder(Environment);
            Builder.RegisterForceFieldTopologyForParticleKind(500, Topology);
            InMemoryParticlesProvider Provider;
            Provider.AddParticle(MakeDescription(1, 500), ReadAtomsFromPDBFile(Base + "_allatoms.pdb", true, false, ""));
            FlexibleSimulationParameters Parameters;
            Parameters.Nonbonded.DielectricConstantOverride = 1.0;
            Parameters.Nonbonded.ScreenChargesByDissolvedIons = false;
            Parameters.Nonbonded.UseCutoffs = false;
            Parameters.Nonbonded.SoftCoreInnerDistanceFraction = 0.0;
            Parameters.Nonbonded.MinimalDistanceForElectrostatics = 0.0;
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
            Simulation.GetSystemPointer()->Positions = Topology->ReferencePositions; // full precision of the coordinates file
            Simulation.ComputeForcesNow();
            const PotentialEnergyTerms Terms = Simulation.GetStateReport().PotentialEnergyTermsValues;
            const double Nonbonded = Terms.ScaledPairs + Terms.ShortRangeNonbonded + Terms.Electrostatics;
            printf("    energy [kcal/mol]      CellEngine        OpenMM\n");
            printf("    bonds              %14.6f %14.6f\n", Terms.Bonds, ReferenceEnergies["HarmonicBondForce"]);
            printf("    angles             %14.6f %14.6f\n", Terms.Angles, ReferenceEnergies["HarmonicAngleForce"]);
            printf("    dihedrals          %14.6f %14.6f\n", Terms.PeriodicDihedrals, ReferenceEnergies["PeriodicTorsionForce"]);
            printf("    non-bonded + 1-4   %14.6f %14.6f\n", Nonbonded, ReferenceEnergies["NonbondedForce"]);
            printf("    total              %14.6f %14.6f\n", Terms.Total(), ReferenceEnergies["Total"]);
            double LargestForceDifference = 0, LargestForce = 0;
            for (UnsignedInt Atom = 0; Atom < NumberOfAtoms; ++Atom)
            {
                LargestForceDifference = max(LargestForceDifference, Length(Simulation.GetForces()[Atom] - ReferenceForces[Atom]));
                LargestForce = max(LargestForce, Length(ReferenceForces[Atom]));
            }
            printf("    largest difference of a force: %.2e kcal/mol/A (largest force %.1f)\n", LargestForceDifference, LargestForce);
            Check(fabs(Terms.Bonds - ReferenceEnergies["HarmonicBondForce"]) < 1e-4 && fabs(Terms.Angles - ReferenceEnergies["HarmonicAngleForce"]) < 1e-4 && fabs(Terms.PeriodicDihedrals - ReferenceEnergies["PeriodicTorsionForce"]) < 1e-4, "bonded energies agree with OpenMM");
            Check(fabs(Nonbonded - ReferenceEnergies["NonbondedForce"]) < 2e-3, "non-bonded energy agrees with OpenMM");
            Check(LargestForceDifference < 2e-3, "forces agree with OpenMM");
        }
        {
            // the CellEngine way: the particle has only heavy atoms; hydrogens come from the file; water as distance dependent dielectric; 1 fs steps
            MolecularDynamicsSystemBuilder Builder(Environment);
            Builder.RegisterForceFieldTopologyForParticleKind(500, Topology);
            InMemoryParticlesProvider Provider;
            TestRandom Random(4);
            const vector<AtomInputData> HeavyAtoms = PlaceAtoms(ReadAtomsFromPDBFile(Base + "_heavy.pdb", true, true, ""), Random.RandomRotation(), Vector3{ 50, 60, 70 });
            Provider.AddParticle(MakeDescription(1, 500), HeavyAtoms);
            FlexibleSimulationParameters Parameters;
            Parameters.TimeStepInPicoseconds = 0.001;
            Parameters.Nonbonded.Electrostatics = ElectrostaticsModelKind::DistanceDependentDielectric;
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, Parameters, Parallel);
            const MolecularDynamicsSystem& System = Simulation.GetSystem();
            Check(System.GetNumberOfAtoms() == NumberOfAtoms && System.Molecules[0].Model == MoleculeModelKind::ForceFieldFromFile, "a particle with " + to_string(HeavyAtoms.size()) + " heavy atoms became a force field molecule with " + to_string(System.GetNumberOfAtoms()) + " atoms");
            const double RMSDOfPlacement = ComputeRMSDAfterSuperposition(Topology->ReferencePositions, System.Positions);
            Check(RMSDOfPlacement < 0.01, "hydrogens are placed correctly on the rotated and shifted particle (RMSD to the file " + Scientific(RMSDOfPlacement) + " A)");
            const double GradientError = MeasureLargestGradientError(Simulation, [&]{ return Simulation.GetForces(); }, 30, 12);
            Check(GradientError < 1e-5, "forces of the force field with implicit water are derivatives of the energy, largest relative error " + Scientific(GradientError));
            const UnsignedInt MinimizationSteps = Simulation.MinimizeEnergy(500, 20.0);
            Simulation.AssignVelocities();
            Simulation.RunSteps(3000);
            double SumOfTemperatures = 0;
            for (int Block = 0; Block < 30; ++Block)
            {
                Simulation.RunSteps(100);
                SumOfTemperatures += Simulation.GetStateReport().TemperatureInKelvins;
            }
            double LargestBondStretch = 0;
            for (const HarmonicBondTerm& Bond : System.Bonds)
                LargestBondStretch = max(LargestBondStretch, fabs(Length(System.Positions[Bond.Atom1] - System.Positions[Bond.Atom2]) - Bond.EquilibriumLength));
            printf("    %llu minimization steps, 6 ps of dynamics: average temperature %.0f K (217 atoms: statistical error about 8 K), largest bond stretch %.3f A\n", static_cast<unsigned long long>(MinimizationSteps), SumOfTemperatures / 30, LargestBondStretch);
            Check(fabs(SumOfTemperatures / 30 - Environment.TemperatureInKelvins) < 30 && LargestBondStretch < 0.3, "dynamics with the force field is stable");
            Simulation.WriteResultsBackToParticles();
            Check(Provider.Particles[0].Atoms.size() == HeavyAtoms.size() && ComputeRMSDAfterSuperposition(GetPositions(HeavyAtoms), GetPositions(Provider.Particles[0].Atoms)) > 0.05, "heavy atoms are written back to the particle, hydrogens are not");
        }
    }

    // =================================================================================================================================
    // 9. the adapter for CellEngine particles (dependency injection) - tested with classes that have the same members as Particle and CellEngineAtom
    // =================================================================================================================================
    struct AtomLikeCellEngineAtom
    {
        UnsignedInt ParticleKindId{};
        char Name[6]{};
        char ResName[5]{};
        char Chain[7]{};
        float X{}, Y{}, Z{};
    };

    struct ParticleLikeCellEngineParticle
    {
        UnsignedInt ParticleUniqueId{};
        UnsignedInt ParticleKindId{};
        int32_t ElectricCharge{};
        vector<AtomLikeCellEngineAtom> ListOfAtoms;
        struct { float X, Y, Z; } Center{};
        float Radius{};
        void SetCenterCoordinates(const float XParam, const float YParam, const float ZParam) { Center.X = XParam; Center.Y = YParam; Center.Z = ZParam; }
    };

    void TestAdapterForCellEngineParticles()
    {
        printf("TEST adapter: particles of a sector given by pointers (dependency injection), results written into the same particles\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        const auto Parallel = ParallelExecutionContext::Create(NumberOfThreadsForTests);
        unordered_map<UnsignedInt, ParticleLikeCellEngineParticle> ParticlesInSector;
        const auto AddToSector = [&](const UnsignedInt UniqueId, const UnsignedInt KindId, const vector<AtomInputData>& Atoms)
        {
            ParticleLikeCellEngineParticle& ParticleObject = ParticlesInSector[UniqueId];
            ParticleObject.ParticleUniqueId = UniqueId;
            ParticleObject.ParticleKindId = KindId;
            for (const AtomInputData& Atom : Atoms)
            {
                AtomLikeCellEngineAtom AtomObject;
                strncpy(AtomObject.Name, Atom.Name, 5);
                strncpy(AtomObject.ResName, Atom.ResidueName, 4);
                strncpy(AtomObject.Chain, Atom.Chain, 6);
                AtomObject.X = static_cast<float>(Atom.Position.X); AtomObject.Y = static_cast<float>(Atom.Position.Y); AtomObject.Z = static_cast<float>(Atom.Position.Z);
                ParticleObject.ListOfAtoms.push_back(AtomObject);
            }
        };
        const vector<AtomInputData>& Chain = GetChain("117E.pdb", "A");
        AddToSector(11, 100, PlaceAtoms(Chain, Quaternion{}, Vector3{ 40, 64, 64 }));
        AddToSector(12, 100, PlaceAtoms(Chain, Quaternion{}, Vector3{ 95, 64, 64 }));
        ParticlesInSector[13].ParticleUniqueId = 13; // a particle without atoms (for example a small molecule known only by its kind) is skipped

        ParticlesProviderForCellEngineParticles<ParticleLikeCellEngineParticle> Provider;
        Provider.AddAllParticlesFromSector(ParticlesInSector);
        Check(Provider.GetNumberOfParticles() == 2, "two particles with atoms were taken from the sector");

        MolecularDynamicsSystemBuilder Builder(Environment);
        const float OldX = ParticlesInSector[11].ListOfAtoms[0].X;
        {
            CellEngineRigidBodyBrownianDynamicsSimulation Simulation(Provider, Builder, Environment, RigidBodySimulationParameters{}, Parallel);
            Simulation.RunSteps(200);
            Simulation.WriteResultsBackToParticles();
        }
        // CellEngine defines the center of a particle as the middle of the box around its atoms and the radius as half of the longest side of this box
        const ParticleLikeCellEngineParticle& First = ParticlesInSector[11];
        float XMin = 1e9f, XMax = -1e9f, YMin = 1e9f, YMax = -1e9f, ZMin = 1e9f, ZMax = -1e9f;
        for (const AtomLikeCellEngineAtom& Atom : First.ListOfAtoms)
        {
            XMin = min(XMin, Atom.X); XMax = max(XMax, Atom.X); YMin = min(YMin, Atom.Y); YMax = max(YMax, Atom.Y); ZMin = min(ZMin, Atom.Z); ZMax = max(ZMax, Atom.Z);
        }
        Check(First.ListOfAtoms[0].X != OldX && fabs(First.Center.X - (XMin + XMax) / 2) < 1e-3 && fabs(First.Center.Y - (YMin + YMax) / 2) < 1e-3 && fabs(First.Center.Z - (ZMin + ZMax) / 2) < 1e-3, "atoms of the particles in the sector moved and the centers of the particles were updated (middle of the box around the atoms)");
        Check(fabs(First.Radius - max({ XMax - XMin, YMax - YMin, ZMax - ZMin }) / 2) < 1e-3, "the radius of the particle was updated (half of the longest side of the box around the atoms)");
        {
            // the same particles, now flexible; both are of the same kind, so the native structure is built once and reused
            CellEngineAllAtomMolecularDynamicsSimulation Simulation(Provider, Builder, Environment, FlexibleSimulationParameters{}, Parallel);
            Simulation.AssignVelocities();
            Simulation.RunSteps(200);
            Simulation.WriteResultsBackToParticles();
            Check(Simulation.GetSystem().GetNumberOfMolecules() == 2 && isfinite(Simulation.GetStateReport().PotentialEnergy), "all heavy atoms dynamics on the same particles");
        }
    }

    // =================================================================================================================================
    // 10. speed on a large system
    // =================================================================================================================================
    void TestLargeSystemSpeed()
    {
        printf("TEST speed: time of one step for large systems (this machine has few cores; the numbers show the cost per atom, not the speed of a supercomputer)\n");
        const CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        TestRandom Random(5);
        const vector<AtomInputData>& ChainA = GetChain("117E.pdb", "A");
        const vector<AtomInputData>& ChainB = GetChain("117E.pdb", "B");
        // 36 dimers = 160 thousand heavy atoms: the size of a bacterial ribosome
        InMemoryParticlesProvider Provider;
        const Vector3 DimerCenter = (ComputeCentroid(ChainA) + ComputeCentroid(ChainB)) * 0.5;
        for (UnsignedInt Index = 0; Index < 36; ++Index)
        {
            const Vector3 Shift = Vector3{ 110.0 * static_cast<double>(Index % 4), 110.0 * static_cast<double>((Index / 4) % 3), 110.0 * static_cast<double>(Index / 12) } - DimerCenter;
            vector<AtomInputData> A = ChainA, B = ChainB;
            for (AtomInputData& Atom : A) Atom.Position += Shift;
            for (AtomInputData& Atom : B) Atom.Position += Shift;
            Provider.AddParticle(MakeDescription(2 * Index + 1, 100, Index + 1), A);
            Provider.AddParticle(MakeDescription(2 * Index + 2, 101, Index + 1), B);
        }
        for (const bool CoarseGrained : { false, true })
            for (const UnsignedInt NumberOfThreads : { static_cast<UnsignedInt>(1), NumberOfThreadsForTests })
            {
                const auto Parallel = ParallelExecutionContext::Create(NumberOfThreads);
                MolecularDynamicsSystemBuilder Builder(Environment);
                auto Start = chrono::steady_clock::now();
                unique_ptr<FlexibleMoleculesSimulation> Simulation;
                if (CoarseGrained == true)
                    Simulation = make_unique<CellEngineCoarseGrainedMolecularDynamicsSimulation>(Provider, Builder, Environment, CellEngineCoarseGrainedMolecularDynamicsSimulation::GetRecommendedParameters(), Parallel);
                else
                    Simulation = make_unique<CellEngineAllAtomMolecularDynamicsSimulation>(Provider, Builder, Environment, FlexibleSimulationParameters{}, Parallel);
                const double BuildSeconds = GetSecondsSince(Start);
                Simulation->AssignVelocities();
                Simulation->RunSteps(5);
                const UnsignedInt NumberOfSteps = CoarseGrained == true ? 400 : 50;
                Start = chrono::steady_clock::now();
                Simulation->RunSteps(NumberOfSteps);
                const double SecondsPerStep = GetSecondsSince(Start) / static_cast<double>(NumberOfSteps);
                const double TimeStep = CoarseGrained == true ? 0.010 : 0.002;
                printf("    %-22s %7llu particles, %llu thread(s): topology built in %.1f s, %.1f ms per step = %.2f ns of simulated time per day\n", CoarseGrained == true ? "one bead per residue:" : "all heavy atoms:", static_cast<unsigned long long>(Simulation->GetSystem().GetNumberOfAtoms()),
                       static_cast<unsigned long long>(NumberOfThreads), BuildSeconds, SecondsPerStep * 1000, 86400.0 / SecondsPerStep * TimeStep / 1000.0);
                Check(isfinite(Simulation->GetStateReport().PotentialEnergy), "large system runs");
            }
    }
}

int main(const int ArgumentsCount, const char* Arguments[])
{
    if (ArgumentsCount > 1) StructuresDirectory = Arguments[1];
    if (ArgumentsCount > 2) ForceFieldDirectory = Arguments[2];
    if (ArgumentsCount > 3) NumberOfThreadsForTests = stoull(Arguments[3]);

    const vector<pair<string, function<void()>>> Tests{ { "gradients", TestGradients }, { "dynamics", TestDynamicsOfOneProtein }, { "machines", TestMolecularMachines }, { "threads", TestThreads }, { "diffusion", TestFreeDiffusionOfRigidBodies },
                                                        { "crowded", TestCrowdedSector }, { "frozen", TestFrozenEnvironment }, { "forcefield", TestForceFieldFromFile }, { "adapter", TestAdapterForCellEngineParticles }, { "speed", TestLargeSystemSpeed } };
    try
    {
        for (const auto& [Name, Function] : Tests)
        {
            bool Selected = ArgumentsCount <= 4;
            for (int Index = 4; Index < ArgumentsCount; ++Index)
                Selected = Selected || Name == Arguments[Index];
            if (Selected == true)
                Function();
        }
    }
    catch (const exception& Exception)
    {
        printf("EXCEPTION: %s\n", Exception.what());
        NumberOfFailedChecks++;
    }
    printf("%s: %d failed check(s)\n", NumberOfFailedChecks == 0 ? "ALL TESTS PASSED" : "SOME TESTS FAILED", NumberOfFailedChecks);
    return NumberOfFailedChecks;
}
