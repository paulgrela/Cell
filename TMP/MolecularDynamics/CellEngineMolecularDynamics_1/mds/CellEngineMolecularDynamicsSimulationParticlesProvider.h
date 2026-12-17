
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_PARTICLES_PROVIDER_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_PARTICLES_PROVIDER_H

// DEPENDENCY INJECTION OF PARTICLES
//
// The molecular dynamics classes never include CellEngineParticle.h and never touch the containers of sectors directly. They receive an object that
// implements the interface IParticlesProvider ("give me the atoms of particle number i", "store the new position of atom j") in their constructors.
// Thanks to this:
//   - the same simulation code works on one particle, on chosen particles, on one sector or on several sectors,
//   - it can be tested without the cell (InMemoryParticlesProvider),
//   - renaming or reorganizing the containers of CellEngine does not touch the molecular dynamics code.
//
// ParticlesProviderForCellEngineParticles is the adapter for the real CellEngine. It keeps POINTERS to particles (to objects of class Particle that live in the
// containers of sectors), so nothing is copied and results are written directly into the particles of the cell.

#include <string>
#include <vector>
#include <cstddef>
#include <cstring>
#include <algorithm>
#include <type_traits>

#include "CellEngineMolecularDynamicsSimulationTypes.h"

namespace CellEngineMDS
{
    struct AtomInputData
    {
        char Name[8]{};
        char ResidueName[8]{};
        char Chain[8]{};
        Vector3 Position{};
    };

    struct ParticleInputDescription
    {
        UnsignedInt UniqueId{ 0 };
        UnsignedInt KindId{ 0 };
        MDSRealType TotalCharge{ 0 };
        bool TotalChargeKnown{ false };
        ParticleRoleInSimulation Role{ ParticleRoleInSimulation::Mobile };
        // particles with the same non-zero AssemblyId that follow each other form ONE molecule (covalent bonds and native contacts are also built between them):
        // nucleotides of one DNA or RNA chain, subunits of a molecular machine that must stay together
        UnsignedInt AssemblyId{ 0 };
    };

    class IParticlesProvider
    {
    public:
        virtual ~IParticlesProvider() = default;
    public:
        [[nodiscard]] virtual UnsignedInt GetNumberOfParticles() const = 0;
        [[nodiscard]] virtual ParticleInputDescription GetParticleDescription(UnsignedInt ParticleIndex) const = 0;
        [[nodiscard]] virtual UnsignedInt GetNumberOfAtomsInParticle(UnsignedInt ParticleIndex) const = 0;
        [[nodiscard]] virtual AtomInputData GetAtom(UnsignedInt ParticleIndex, UnsignedInt AtomIndex) const = 0;
    public:
        virtual void SetAtomPosition(UnsignedInt ParticleIndex, UnsignedInt AtomIndex, const Vector3& NewPosition) = 0;
        virtual void FinishUpdateOfParticle(UnsignedInt ParticleIndex) = 0;
    };

    inline void CopyNameToFixedArray(char (&Destination)[8], const char* Source)
    {
        std::strncpy(Destination, Source, 7);
        Destination[7] = 0;
    }

    // particles kept in memory - for tests, for particles read from PDB files and for reference structures
    class InMemoryParticlesProvider final : public IParticlesProvider
    {
    public:
        struct ParticleData
        {
            ParticleInputDescription Description;
            std::vector<AtomInputData> Atoms;
        };
    public:
        std::vector<ParticleData> Particles;
    public:
        UnsignedInt AddParticle(const ParticleInputDescription& Description, std::vector<AtomInputData> Atoms)
        {
            Particles.push_back({ Description, std::move(Atoms) });
            return Particles.size() - 1;
        }
    public:
        [[nodiscard]] UnsignedInt GetNumberOfParticles() const override { return Particles.size(); }
        [[nodiscard]] ParticleInputDescription GetParticleDescription(const UnsignedInt ParticleIndex) const override { return Particles[ParticleIndex].Description; }
        [[nodiscard]] UnsignedInt GetNumberOfAtomsInParticle(const UnsignedInt ParticleIndex) const override { return Particles[ParticleIndex].Atoms.size(); }
        [[nodiscard]] AtomInputData GetAtom(const UnsignedInt ParticleIndex, const UnsignedInt AtomIndex) const override { return Particles[ParticleIndex].Atoms[AtomIndex]; }
        void SetAtomPosition(const UnsignedInt ParticleIndex, const UnsignedInt AtomIndex, const Vector3& NewPosition) override { Particles[ParticleIndex].Atoms[AtomIndex].Position = NewPosition; }
        void FinishUpdateOfParticle(UnsignedInt) override {}
    };

    // Adapter for CellEngine. ParticleType is the class Particle of CellEngine; the adapter needs from it only:
    //   ListOfAtoms (objects with Name, ResName, Chain, X, Y, Z), ParticleUniqueId, ParticleKindId, ElectricCharge, SetCenterCoordinates(X, Y, Z) and (optionally) Radius.
    // It is a template so that this header does not include any CellEngine header.
    //
    // IMPORTANT: do not add particles to the sector and do not remove particles from it while a simulation object that uses this provider is alive,
    // because the provider keeps pointers to particles.
    template <class ParticleType>
    class ParticlesProviderForCellEngineParticles final : public IParticlesProvider
    {
    private:
        struct Entry
        {
            ParticleType* ParticlePointer;
            ParticleRoleInSimulation Role;
            UnsignedInt AssemblyId;
        };
        std::vector<Entry> Entries;
        UnsignedInt NextAssemblyId{ 1 };
    public:
        void AddParticle(ParticleType* ParticlePointer, const ParticleRoleInSimulation Role = ParticleRoleInSimulation::Mobile)
        {
            Entries.push_back({ ParticlePointer, Role, 0 });
        }
        // for example all nucleotides of one fragment of DNA in the order of the chain, or all subunits of one molecular machine
        void AddParticlesAsOneAssembly(const std::vector<ParticleType*>& ParticlesPointers, const ParticleRoleInSimulation Role = ParticleRoleInSimulation::Mobile)
        {
            for (ParticleType* ParticlePointer : ParticlesPointers)
                Entries.push_back({ ParticlePointer, Role, NextAssemblyId });
            NextAssemblyId++;
        }
        // SectorParticlesMap is the map "unique id -> Particle" of one sector: Particles[SectorX][SectorY][SectorZ].Particles
        template <class SectorParticlesMap>
        void AddAllParticlesFromSector(SectorParticlesMap& ParticlesInSector, const ParticleRoleInSimulation Role = ParticleRoleInSimulation::Mobile)
        {
            const auto NumberOfEntriesBefore = static_cast<std::ptrdiff_t>(Entries.size());
            for (auto& ParticleMapElement : ParticlesInSector)
                if (ParticleMapElement.second.ListOfAtoms.empty() == false)
                    Entries.push_back({ &ParticleMapElement.second, Role, 0 });
            // the order of elements in a hash map is accidental; sorted by unique id the simulation is repeatable
            std::sort(Entries.begin() + NumberOfEntriesBefore, Entries.end(), [](const Entry& Entry1, const Entry& Entry2){ return Entry1.ParticlePointer->ParticleUniqueId < Entry2.ParticlePointer->ParticleUniqueId; });
        }
    public:
        [[nodiscard]] UnsignedInt GetNumberOfParticles() const override { return Entries.size(); }
        [[nodiscard]] ParticleInputDescription GetParticleDescription(const UnsignedInt ParticleIndex) const override
        {
            const Entry& EntryObject = Entries[ParticleIndex];
            ParticleInputDescription Description;
            Description.UniqueId = static_cast<UnsignedInt>(EntryObject.ParticlePointer->ParticleUniqueId);
            Description.KindId = static_cast<UnsignedInt>(EntryObject.ParticlePointer->ParticleKindId);
            Description.TotalCharge = static_cast<MDSRealType>(EntryObject.ParticlePointer->ElectricCharge);
            Description.TotalChargeKnown = true;
            Description.Role = EntryObject.Role;
            Description.AssemblyId = EntryObject.AssemblyId;
            return Description;
        }
        [[nodiscard]] UnsignedInt GetNumberOfAtomsInParticle(const UnsignedInt ParticleIndex) const override { return Entries[ParticleIndex].ParticlePointer->ListOfAtoms.size(); }
        [[nodiscard]] AtomInputData GetAtom(const UnsignedInt ParticleIndex, const UnsignedInt AtomIndex) const override
        {
            const auto& AtomObject = Entries[ParticleIndex].ParticlePointer->ListOfAtoms[AtomIndex];
            AtomInputData Atom;
            CopyNameToFixedArray(Atom.Name, AtomObject.Name);
            CopyNameToFixedArray(Atom.ResidueName, AtomObject.ResName);
            CopyNameToFixedArray(Atom.Chain, AtomObject.Chain);
            Atom.Position = { static_cast<MDSRealType>(AtomObject.X), static_cast<MDSRealType>(AtomObject.Y), static_cast<MDSRealType>(AtomObject.Z) };
            return Atom;
        }
        void SetAtomPosition(const UnsignedInt ParticleIndex, const UnsignedInt AtomIndex, const Vector3& NewPosition) override
        {
            auto& AtomObject = Entries[ParticleIndex].ParticlePointer->ListOfAtoms[AtomIndex];
            AtomObject.X = static_cast<decltype(AtomObject.X)>(NewPosition.X);
            AtomObject.Y = static_cast<decltype(AtomObject.Y)>(NewPosition.Y);
            AtomObject.Z = static_cast<decltype(AtomObject.Z)>(NewPosition.Z);
        }
        // The center and the radius of the particle are recomputed exactly as CellEngine computes them (CellEngineBasicParticlesOperations::GetMinMaxCoordinatesForParticle):
        // center = the middle of the box that contains all atoms, radius = half of the longest side of this box. The radius is updated only when the class has it.
        void FinishUpdateOfParticle(const UnsignedInt ParticleIndex) override
        {
            ParticleType* ParticlePointer = Entries[ParticleIndex].ParticlePointer;
            if (ParticlePointer->ListOfAtoms.empty() == true)
                return;
            using CoordinateType = std::remove_cvref_t<decltype(ParticlePointer->ListOfAtoms[0].X)>;
            CoordinateType XMin = ParticlePointer->ListOfAtoms[0].X, XMax = XMin, YMin = ParticlePointer->ListOfAtoms[0].Y, YMax = YMin, ZMin = ParticlePointer->ListOfAtoms[0].Z, ZMax = ZMin;
            for (const auto& AtomObject : ParticlePointer->ListOfAtoms)
            {
                XMin = std::min(XMin, AtomObject.X); XMax = std::max(XMax, AtomObject.X);
                YMin = std::min(YMin, AtomObject.Y); YMax = std::max(YMax, AtomObject.Y);
                ZMin = std::min(ZMin, AtomObject.Z); ZMax = std::max(ZMax, AtomObject.Z);
            }
            const CoordinateType XSizeDiv2 = (XMax - XMin) / 2, YSizeDiv2 = (YMax - YMin) / 2, ZSizeDiv2 = (ZMax - ZMin) / 2;
            if constexpr (requires { ParticlePointer->Radius = XSizeDiv2; })
                ParticlePointer->Radius = std::max({ XSizeDiv2, YSizeDiv2, ZSizeDiv2 });
            ParticlePointer->SetCenterCoordinates(XMin + XSizeDiv2, YMin + YSizeDiv2, ZMin + ZSizeDiv2);
        }
    };
}

#endif
