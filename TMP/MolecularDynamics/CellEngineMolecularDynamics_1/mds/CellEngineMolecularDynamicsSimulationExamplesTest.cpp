
// TEST OF THE EXAMPLES WITH THE REAL CLASSES OF CELLENGINE (Particle, CellEngineAtom, ParticlesContainer, CellEngineConfigDataObject, ParticlesKindsManagerObject)
//
// A small program with its own main(): it builds a simulation space of 4 x 4 x 4 sectors, fills one sector with proteins read from a PDB file in the same
// form in which CellEngine keeps them, runs every example and checks the particles afterwards. It does NOT belong to the CellEngineProject target.
//
// Build (from the directory CellEngineProject; CellEngine include directories as in CMakeLists.txt):
//   mpicxx -std=c++23 -O3 -pthread -I. -Iinclude -Imds <-I for every directory of ../Common> mds/CellEngineMolecularDynamicsSimulationExamplesTest.cpp
//          mds/CellEngineMolecularDynamicsSimulationExamples.cpp mds/CellEngineMolecularDynamicsSimulationParallelExecutionMPI.cpp
//          mds/CellEngineMolecularDynamicsSimulation{SystemBuilder,ForceEngine,NeighborList,ParallelExecution,FlexibleMolecules,RigidBodies}.cpp -o MDSExamplesTest
// Run:   mpirun -np 1 ./MDSExamplesTest 117E.pdb 4          (4 threads)        mpirun -np 3 ./MDSExamplesTest 117E.pdb 2      (example 5 with 2 workers)

#include <mpi.h>

#include <map>
#include <cstdio>
#include <string>
#include <vector>

#include "CellEngineTypes.h"
#include "CellEngineParticle.h"
#include "CellEngineUseful.h"
#include "CellEngineConfigData.h"
#include "CellEngineParticlesKindsManager.h"

#include "CellEngineMolecularDynamicsSimulationExamples.h"

using namespace std;
using namespace CellEngineMDS;

namespace
{
    int NumberOfFailedChecks = 0;

    void Check(const bool Condition, const string& Text)
    {
        printf("    %s  %s\n", Condition == true ? "PASS" : "FAIL", Text.c_str());
        fflush(stdout);
        if (Condition == false)
            NumberOfFailedChecks++;
    }

    // center and radius exactly as CellEngineBasicParticlesOperations::GetMinMaxCoordinatesForParticle computes them
    void ComputeCenterAndRadiusLikeCellEngine(const ListOfAtomsType& Atoms, vector3_Real32& Center, RealType& Radius)
    {
        RealType XMin = 1e9f, XMax = -1e9f, YMin = 1e9f, YMax = -1e9f, ZMin = 1e9f, ZMax = -1e9f;
        for (const CellEngineAtom& Atom : Atoms)
        {
            XMin = min(XMin, Atom.X); XMax = max(XMax, Atom.X); YMin = min(YMin, Atom.Y); YMax = max(YMax, Atom.Y); ZMin = min(ZMin, Atom.Z); ZMax = max(ZMax, Atom.Z);
        }
        Center.X = XMin + (XMax - XMin) / 2; Center.Y = YMin + (YMax - YMin) / 2; Center.Z = ZMin + (ZMax - ZMin) / 2;
        Radius = max({ (XMax - XMin) / 2, (YMax - YMin) / 2, (ZMax - ZMin) / 2 });
    }

    ListOfAtomsType MakeListOfAtoms(const vector<AtomInputData>& AtomsFromFile, const UniqueIdUInt32Type ParticleKindId, const Vector3& Shift)
    {
        ListOfAtomsType Atoms;
        for (const AtomInputData& AtomFromFile : AtomsFromFile)
        {
            CellEngineAtom Atom(static_cast<RealType>(AtomFromFile.Position.X + Shift.X), static_cast<RealType>(AtomFromFile.Position.Y + Shift.Y), static_cast<RealType>(AtomFromFile.Position.Z + Shift.Z));
            Atom.ParticleKindId = ParticleKindId;
            strncpy(Atom.Name, AtomFromFile.Name, sizeof(Atom.Name) - 1);
            strncpy(Atom.ResName, AtomFromFile.ResidueName, sizeof(Atom.ResName) - 1);
            strncpy(Atom.Chain, AtomFromFile.Chain, sizeof(Atom.Chain) - 1);
            Atoms.push_back(Atom);
        }
        return Atoms;
    }

    // a new particle is put into the map of the sector in which its center lies - as CellEngine does
    void AddParticleToCell(ParticlesContainer<Particle>& Particles, const UniqueIdUInt64Type UniqueId, const UniqueIdUInt32Type ParticleKindId, const ElectricChargeType ElectricCharge, ListOfAtomsType Atoms)
    {
        Particle ParticleObject(UniqueId, ParticleKindId, 1, 0, 0, ElectricCharge, vector3_16{});
        ParticleObject.ListOfAtoms = std::move(Atoms);
        if (ParticleObject.ListOfAtoms.empty() == false)
            ComputeCenterAndRadiusLikeCellEngine(ParticleObject.ListOfAtoms, ParticleObject.Center, ParticleObject.Radius);
        else
            ParticleObject.SetCenterCoordinates(-100, -100, -100);
        const SectorPosType SectorPos = CellEngineUseful::GetSectorPos(ParticleObject.Center.X, ParticleObject.Center.Y, ParticleObject.Center.Z);
        Particles[SectorPos.PosX][SectorPos.PosY][SectorPos.PosZ].Particles.insert_or_assign(UniqueId, std::move(ParticleObject));
    }

    struct Snapshot
    {
        map<UniqueIdUInt64Type, ListOfAtomsType> Atoms;
    };

    Snapshot TakeSnapshot(ParticlesContainer<Particle>& Particles)
    {
        Snapshot Result;
        for (auto& PlaneYZ : Particles)
            for (auto& LineZ : PlaneYZ)
                for (auto& Sector : LineZ)
                    for (const auto& [UniqueId, ParticleObject] : Sector.Particles)
                        Result.Atoms[UniqueId] = ParticleObject.ListOfAtoms;
        return Result;
    }

    // largest displacement of an atom of the particle since the snapshot
    double GetLargestDisplacement(ParticlesContainer<Particle>& Particles, const Snapshot& Before, const UniqueIdUInt64Type UniqueId)
    {
        const Particle* ParticlePointer = FindParticleInAllSectors(Particles, UniqueId);
        const ListOfAtomsType& Old = Before.Atoms.at(UniqueId);
        double Largest = 0;
        for (UnsignedInt Atom = 0; Atom < Old.size(); ++Atom)
            Largest = max(Largest, sqrt(pow(static_cast<double>(ParticlePointer->ListOfAtoms[Atom].X) - Old[Atom].X, 2) + pow(static_cast<double>(ParticlePointer->ListOfAtoms[Atom].Y) - Old[Atom].Y, 2) + pow(static_cast<double>(ParticlePointer->ListOfAtoms[Atom].Z) - Old[Atom].Z, 2)));
        return Largest;
    }

    // largest change of a distance between two atoms of the particle since the snapshot (zero for a rigid body)
    double GetLargestChangeOfShape(ParticlesContainer<Particle>& Particles, const Snapshot& Before, const UniqueIdUInt64Type UniqueId)
    {
        const Particle* ParticlePointer = FindParticleInAllSectors(Particles, UniqueId);
        const ListOfAtomsType& Old = Before.Atoms.at(UniqueId);
        const ListOfAtomsType& New = ParticlePointer->ListOfAtoms;
        const auto Distance = [](const CellEngineAtom& A, const CellEngineAtom& B){ return sqrt(pow(static_cast<double>(A.X) - B.X, 2) + pow(static_cast<double>(A.Y) - B.Y, 2) + pow(static_cast<double>(A.Z) - B.Z, 2)); };
        double Largest = 0;
        for (UnsignedInt Atom = 1; Atom < Old.size(); Atom += 7)
            Largest = max(Largest, fabs(Distance(New[Atom], New[0]) - Distance(Old[Atom], Old[0])));
        return Largest;
    }

    // every particle must be in the map of the sector in which its center lies, and its center and radius must agree with its atoms
    bool CheckConsistencyOfCell(ParticlesContainer<Particle>& Particles, UnsignedInt& NumberOfParticles)
    {
        bool Consistent = true;
        NumberOfParticles = 0;
        for (SignedInt X = 0; X < static_cast<SignedInt>(Particles.size()); ++X)
            for (SignedInt Y = 0; Y < static_cast<SignedInt>(Particles[X].size()); ++Y)
                for (SignedInt Z = 0; Z < static_cast<SignedInt>(Particles[X][Y].size()); ++Z)
                    for (const auto& [UniqueId, ParticleObject] : Particles[X][Y][Z].Particles)
                    {
                        NumberOfParticles++;
                        const SectorPosType SectorPos = CellEngineUseful::GetSectorPos(ParticleObject.Center.X, ParticleObject.Center.Y, ParticleObject.Center.Z);
                        Consistent = Consistent && SectorPos.PosX == X && SectorPos.PosY == Y && SectorPos.PosZ == Z && UniqueId == ParticleObject.ParticleUniqueId;
                        if (ParticleObject.ListOfAtoms.empty() == false)
                        {
                            vector3_Real32 Center{};
                            RealType Radius{};
                            ComputeCenterAndRadiusLikeCellEngine(ParticleObject.ListOfAtoms, Center, Radius);
                            Consistent = Consistent && fabs(Center.X - ParticleObject.Center.X) < 1e-3 && fabs(Center.Y - ParticleObject.Center.Y) < 1e-3 && fabs(Center.Z - ParticleObject.Center.Z) < 1e-3 && fabs(Radius - ParticleObject.Radius) < 1e-3;
                        }
                    }
        return Consistent;
    }
}

int main(int ArgumentsCount, char* Arguments[])
{
    int ProvidedThreadSupport = 0;
    MPI_Init_thread(&ArgumentsCount, &Arguments, MPI_THREAD_FUNNELED, &ProvidedThreadSupport);
    const string FileName = ArgumentsCount > 1 ? Arguments[1] : "117E.pdb";
    const UnsignedInt NumberOfThreads = ArgumentsCount > 2 ? stoull(Arguments[2]) : 2;

    // all processes of this test form one team; in CellEngine: CreateTeamCommunicator(MPI_COMM_WORLD, number of processes that own sectors)
    MPI_Comm TeamCommunicator = CreateTeamCommunicator(MPI_COMM_WORLD, 1);
    try
    {
        MolecularDynamicsProcessTeam Team(TeamCommunicator, NumberOfThreads);
        if (Team.IsLeader() == false)
            Team.ServeAsWorker();
        else
        {
            // ---- a small cell: 4 x 4 x 4 sectors of 128 A, coordinates from -256 A to +256 A ----
            CellEngineConfigDataObject.NumberOfParticlesSectorsInX = CellEngineConfigDataObject.NumberOfParticlesSectorsInY = CellEngineConfigDataObject.NumberOfParticlesSectorsInZ = 4;
            CellEngineConfigDataObject.SizeOfParticlesSectorX = CellEngineConfigDataObject.SizeOfParticlesSectorY = CellEngineConfigDataObject.SizeOfParticlesSectorZ = 128.0f;
            CellEngineConfigDataObject.ShiftCenterX = CellEngineConfigDataObject.ShiftCenterY = CellEngineConfigDataObject.ShiftCenterZ = 256.0f;
            ParticlesContainer<Particle> Particles(4, vector<vector<ParticlesContainerInternal<Particle>>>(4, vector<ParticlesContainerInternal<Particle>>(4)));

            const vector<AtomInputData> ChainA = ReadAtomsFromPDBFile(FileName, true, true, "A"), ChainB = ReadAtomsFromPDBFile(FileName, true, true, "B");
            if (ChainA.empty() == true || ChainB.empty() == true)
                throw runtime_error("chains A and B were not found in " + FileName);
            Vector3 CenterOfDimer;
            for (const AtomInputData& Atom : ChainA) CenterOfDimer += Atom.Position;
            for (const AtomInputData& Atom : ChainB) CenterOfDimer += Atom.Position;
            CenterOfDimer = CenterOfDimer / static_cast<double>(ChainA.size() + ChainB.size());
            Vector3 CenterOfChainA;
            for (const AtomInputData& Atom : ChainA) CenterOfChainA += Atom.Position;
            CenterOfChainA = CenterOfChainA / static_cast<double>(ChainA.size());

            // kind 100 = chain A, kind 101 = chain B; the kind 100 gets its native structure in the manager of kinds (like after loading the cell)
            ParticlesKindsManagerObject.ParticlesKinds[100].ParticleKindId = 100;
            ParticlesKindsManagerObject.ParticlesKinds[100].ListOfAtoms = MakeListOfAtoms(ChainA, 100, Vector3{} - CenterOfChainA);

            // sector (1, 1, 1) covers -128 .. 0 A. Particles 1 and 2: the two chains of the dimer in contact, as in the structure (a small machine).
            AddParticleToCell(Particles, 1, 100, -6, MakeListOfAtoms(ChainA, 100, Vector3{ -64, -64, -64 } - CenterOfDimer));
            AddParticleToCell(Particles, 2, 101, -6, MakeListOfAtoms(ChainB, 101, Vector3{ -64, -64, -64 } - CenterOfDimer));
            // particles 3 - 5: more copies of chain A in the same sector, one of them a little too close to particle 1
            AddParticleToCell(Particles, 3, 100, -6, MakeListOfAtoms(ChainA, 100, Vector3{ -100, -30, -100 } - CenterOfChainA));
            AddParticleToCell(Particles, 4, 100, -6, MakeListOfAtoms(ChainA, 100, Vector3{ -30, -100, -30 } - CenterOfChainA));
            AddParticleToCell(Particles, 5, 100, -6, MakeListOfAtoms(ChainA, 100, Vector3{ -22, -24, -92 } - CenterOfChainA));
            // particle 6: in the neighboring sector (2, 1, 1), close to the border and to particle 5
            AddParticleToCell(Particles, 6, 100, -6, MakeListOfAtoms(ChainA, 100, Vector3{ 28, -30, -90 } - CenterOfChainA));
            // particle 7: far away in sector (3, 3, 3);  particle 8: without atoms (known only by its kind)
            AddParticleToCell(Particles, 7, 100, -6, MakeListOfAtoms(ChainA, 100, Vector3{ 200, 200, 200 } - CenterOfChainA));
            AddParticleToCell(Particles, 8, 55, 0, {});

            UnsignedInt NumberOfParticles = 0;
            printf("TEST OF THE EXAMPLES WITH THE REAL CLASSES OF CELLENGINE: %llu MPI process(es) x %llu thread(s)\n", static_cast<unsigned long long>(Team.GetNumberOfProcesses()), static_cast<unsigned long long>(NumberOfThreads));
            Check(CheckConsistencyOfCell(Particles, NumberOfParticles) == true && NumberOfParticles == 8 && Particles[1][1][1].Particles.size() == 6 && Particles[2][1][1].Particles.size() == 1, "the cell was built: 6 particles in sector (1, 1, 1), 1 in sector (2, 1, 1), 1 in sector (3, 3, 3)");

            LocalMolecularDynamicsContext Context(NumberOfThreads);

            {
                printf("  EXAMPLE 1: particles 3 and 5 selected by unique ids, all heavy atoms, 2 ps; particles around them are frozen\n");
                const Snapshot Before = TakeSnapshot(Particles);
                const SimulationStateReport Report = ExampleAllAtomDynamicsOfSelectedGroupOfParticles(Particles, Context, { 3, 5 }, 1000);
                printf("    %llu mobile atoms, temperature %.0f K, potential energy %.1f kcal/mol; atoms moved up to %.2f A (particle 3) and %.2f A (particle 5)\n", static_cast<unsigned long long>(Report.NumberOfMobileAtoms), Report.TemperatureInKelvins, Report.PotentialEnergy, GetLargestDisplacement(Particles, Before, 3), GetLargestDisplacement(Particles, Before, 5));
                Check(Report.NumberOfMobileAtoms == 2 * ChainA.size() && GetLargestDisplacement(Particles, Before, 3) > 0.3 && GetLargestDisplacement(Particles, Before, 5) > 0.3, "the two selected particles moved");
                Check(GetLargestDisplacement(Particles, Before, 1) == 0 && GetLargestDisplacement(Particles, Before, 2) == 0 && GetLargestDisplacement(Particles, Before, 4) == 0 && GetLargestDisplacement(Particles, Before, 6) == 0 && GetLargestDisplacement(Particles, Before, 7) == 0, "no other particle was changed");
                Check(CheckConsistencyOfCell(Particles, NumberOfParticles) == true && NumberOfParticles == 8, "every particle is in the map of the sector of its center; centers and radii agree with the atoms");
            }
            {
                printf("  EXAMPLE 2: the particles of kind 101 and the particle 4 of sector (1, 1, 1), all heavy atoms, 1 ps; the rest of the sector is frozen\n");
                const Snapshot Before = TakeSnapshot(Particles);
                const SimulationStateReport Report = ExampleAllAtomDynamicsOfPartOfParticlesFromChosenSector(Particles, Context, 1, 1, 1, [](const Particle& ParticleObject){ return ParticleObject.ParticleKindId == 101 || ParticleObject.ParticleUniqueId == 4; }, 500);
                printf("    %llu mobile atoms, temperature %.0f K\n", static_cast<unsigned long long>(Report.NumberOfMobileAtoms), Report.TemperatureInKelvins);
                Check(Report.NumberOfMobileAtoms == ChainA.size() + ChainB.size() && GetLargestDisplacement(Particles, Before, 2) > 0.3 && GetLargestDisplacement(Particles, Before, 4) > 0.3, "the chosen part of the sector moved");
                Check(GetLargestDisplacement(Particles, Before, 1) == 0 && GetLargestDisplacement(Particles, Before, 3) == 0 && GetLargestDisplacement(Particles, Before, 5) == 0 && GetLargestDisplacement(Particles, Before, 6) == 0, "the rest of the sector and the neighboring sector were not changed");
                Check(CheckConsistencyOfCell(Particles, NumberOfParticles) == true && NumberOfParticles == 8, "the cell is consistent");
            }
            {
                printf("  EXAMPLE 3: all particles of sector (1, 1, 1) as rigid bodies with rotation, 2 ns\n");
                const Snapshot Before = TakeSnapshot(Particles);
                const RigidBodiesStateReport Report = ExampleRigidBodyBrownianDynamicsOfPartOfParticlesFromChosenSector(Particles, Context, 1, 1, 1, [](const Particle&){ return true; }, 2000);
                double SmallestDisplacement = 1e9, LargestChangeOfShape = 0;
                for (const UniqueIdUInt64Type UniqueId : { 1, 2, 3, 4, 5 })
                {
                    SmallestDisplacement = min(SmallestDisplacement, GetLargestDisplacement(Particles, Before, UniqueId));
                    LargestChangeOfShape = max(LargestChangeOfShape, GetLargestChangeOfShape(Particles, Before, UniqueId));
                }
                printf("    potential energy %.1f kcal/mol; every body moved at least %.1f A; largest change of a distance inside a body %.4f A (single precision coordinates of CellEngine)\n", Report.PotentialEnergy, SmallestDisplacement, LargestChangeOfShape);
                Check(SmallestDisplacement > 1.0 && LargestChangeOfShape < 0.01, "all particles of the sector moved and rotated as rigid bodies");
                Check(GetLargestDisplacement(Particles, Before, 6) == 0 && GetLargestDisplacement(Particles, Before, 7) == 0, "particles of other sectors were not changed");
                Check(CheckConsistencyOfCell(Particles, NumberOfParticles) == true && NumberOfParticles == 8, "the cell is consistent (particles that crossed the border of the sector were moved to the map of the new sector)");
            }
            {
                printf("  EXAMPLE 3b: only particles 1 and 2 of sector (1, 1, 1) as rigid bodies, the others stand still, 0.5 ns\n");
                const Snapshot Before = TakeSnapshot(Particles);
                ExampleRigidBodyBrownianDynamicsOfPartOfParticlesFromChosenSector(Particles, Context, 1, 1, 1, [](const Particle& ParticleObject){ return ParticleObject.ParticleUniqueId <= 2; }, 500);
                bool OthersUnchanged = true;
                for (const auto& [UniqueId, Atoms] : Before.Atoms)
                    if (UniqueId > 2 && Atoms.empty() == false)
                        OthersUnchanged = OthersUnchanged && GetLargestDisplacement(Particles, Before, UniqueId) == 0;
                Check(GetLargestDisplacement(Particles, Before, 1) > 0.5 && GetLargestDisplacement(Particles, Before, 2) > 0.5 && OthersUnchanged == true, "only the chosen particles moved");
                Check(CheckConsistencyOfCell(Particles, NumberOfParticles) == true && NumberOfParticles == 8, "the cell is consistent");
            }
            {
                printf("  EXAMPLE 4: a machine of two parts that touch (a new dimer, particles 11 and 12, in sector (0, 0, 0)), one bead per residue, 50 ps\n");
                AddParticleToCell(Particles, 11, 100, -6, MakeListOfAtoms(ChainA, 100, Vector3{ -192, -192, -192 } - CenterOfDimer));
                AddParticleToCell(Particles, 12, 101, -6, MakeListOfAtoms(ChainB, 101, Vector3{ -192, -192, -192 } - CenterOfDimer));
                const Snapshot Before = TakeSnapshot(Particles);
                const double DistanceBefore = DistanceOfParticles(*FindParticleInAllSectors(Particles, 11), *FindParticleInAllSectors(Particles, 12));
                const SimulationStateReport Report = ExampleCoarseGrainedDynamicsOfMachineBuiltFromParticles(Particles, Context, { 11, 12 }, 5000);
                const double DistanceAfter = DistanceOfParticles(*FindParticleInAllSectors(Particles, 11), *FindParticleInAllSectors(Particles, 12));
                printf("    %llu beads for %zu atoms, temperature %.0f K; distance of the centers of the two parts %.2f A -> %.2f A\n", static_cast<unsigned long long>(Report.NumberOfMobileAtoms), ChainA.size() + ChainB.size(), Report.TemperatureInKelvins, DistanceBefore, DistanceAfter);
                Check(GetLargestDisplacement(Particles, Before, 11) > 0.3 && GetLargestDisplacement(Particles, Before, 12) > 0.3 && fabs(DistanceAfter - DistanceBefore) < 3.0, "the atoms of both parts moved and the machine stayed together");
                Check(CheckConsistencyOfCell(Particles, NumberOfParticles) == true && NumberOfParticles == 10, "the cell is consistent");
            }
            {
                printf("  EXAMPLE 5: example 1 computed by the team of %llu MPI process(es): particles 3 and 5, 1 ps\n", static_cast<unsigned long long>(Team.GetNumberOfProcesses()));
                const Snapshot Before = TakeSnapshot(Particles);
                const SimulationStateReport Report = ExampleAllAtomDynamicsOfSelectedGroupOfParticlesOnManyMPIProcesses(Particles, Context, Team, { 3, 5 }, 500);
                printf("    %llu mobile atoms, temperature %.0f K\n", static_cast<unsigned long long>(Report.NumberOfMobileAtoms), Report.TemperatureInKelvins);
                Check(Report.NumberOfMobileAtoms == 2 * ChainA.size() && GetLargestDisplacement(Particles, Before, 3) > 0.3 && GetLargestDisplacement(Particles, Before, 5) > 0.3 && GetLargestDisplacement(Particles, Before, 1) == 0, "the selected particles moved, the others did not");
                Check(CheckConsistencyOfCell(Particles, NumberOfParticles) == true && NumberOfParticles == 10, "the cell is consistent");
            }
            {
                printf("  ALL EXAMPLES THROUGH THE ONE FUNCTION RunExamplesOfMolecularDynamicsInCellEngine:\n");
                RunExamplesOfMolecularDynamicsInCellEngine(Particles, NumberOfThreads);
                Check(CheckConsistencyOfCell(Particles, NumberOfParticles) == true && NumberOfParticles == 10, "the cell is consistent");
            }
            Team.ShutdownWorkers();
            printf("%s\n", NumberOfFailedChecks == 0 ? "ALL EXAMPLES WORK" : "SOME EXAMPLES FAILED");
        }
    }
    catch (const exception& Exception)
    {
        printf("EXCEPTION: %s\n", Exception.what());
        fflush(stdout);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Comm_free(&TeamCommunicator);
    MPI_Finalize();
    return NumberOfFailedChecks;
}
