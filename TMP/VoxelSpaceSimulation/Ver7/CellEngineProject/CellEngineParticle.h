
#ifndef CELL_ENGINE_PARTICLE_H
#define CELL_ENGINE_PARTICLE_H

#include <list>
#include <utility>
#include <vector>
#include <string>

#include <atomic>
#include <algorithm>

#include "DoublyLinkedList.h"

#include "CellEngineAtom.h"
#include "CellEngineTypes.h"
#include "CellEngineUseful.h"

template <class T>
class PairedNucleotide
{
public:
    T* PairedNucleotidePtr = nullptr;
public:
    UniqueIdUInt64Type PairedNucleotideTemporary = 0;
public:
    static void LinkPairedNucleotides(T* PairedNucleotide1, T* PairedNucleotide2)
    {
        PairedNucleotide1->PairedNucleotidePtr = PairedNucleotide2;
        PairedNucleotide2->PairedNucleotidePtr = PairedNucleotide1;
    }
};

template <class T>
class LinkedParticles
{
public:
    std::vector<T*> LinkedParticlesPointersList;
public:
    std::vector<UniqueIdUInt64Type> LinkedParticlesPointersListTemporary;
#ifdef BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA
public:
    // [VOXEL THREADS DNA 2026-12] NEW: the particle docked to this particle - set on the nucleotide when a polymerase, a ribosome or a protein is linked to it.
    // LinkedParticlesPointersList may be written by the thread which owns the particle only, but this pointer is read and written through std::atomic_ref,
    // so a thread walking the chain through Prev and Next may ask whether a site is free without a data race (reading the vector would be a race).
    T* ParticleDockedToThisParticlePtr = nullptr;
public:
    void SetParticleDockedToThisParticle(T* ParticleDockedToThisParticle)
    {
        std::atomic_ref(ParticleDockedToThisParticlePtr).store(ParticleDockedToThisParticle, std::memory_order_release);
    }
    [[nodiscard]] T* GetParticleDockedToThisParticle() const
    {
        return std::atomic_ref(const_cast<T*&>(ParticleDockedToThisParticlePtr)).load(std::memory_order_acquire);
    }
    [[nodiscard]] bool IsAnyParticleDockedToThisParticle() const
    {
        return GetParticleDockedToThisParticle() != nullptr;
    }
#endif
public:
    void AddNewLinkToParticle(T* NewLinkToParticle)
    {
        LinkedParticlesPointersList.emplace_back(NewLinkToParticle);

        #ifdef BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA
        if (NewLinkToParticle != nullptr)
            NewLinkToParticle->SetParticleDockedToThisParticle(static_cast<T*>(this));
        #endif
    }
    void RemoveLastLinkToParticle()
    {
        #ifdef BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA
        if (LinkedParticlesPointersList.empty() == false && LinkedParticlesPointersList.back() != nullptr)
            if (LinkedParticlesPointersList.back()->GetParticleDockedToThisParticle() == static_cast<T*>(this))
                LinkedParticlesPointersList.back()->SetParticleDockedToThisParticle(nullptr);
        #endif

        LinkedParticlesPointersList.pop_back();
    }
    void SetLinkToParticle(const UnsignedInt Position, const T* NewLinkToParticle)
    {
        LinkedParticlesPointersList[Position] = NewLinkToParticle;
    }
    void SetNullToLinkToParticle(const UnsignedInt Position)
    {
        LinkedParticlesPointersList[Position] = nullptr;
    }
    void SetNullToAllLinksToParticles()
    {
        fill(begin(LinkedParticlesPointersList), end(LinkedParticlesPointersList), nullptr);
    }
};

using ListOfVoxelsType = std::vector<vector3_16>;
using ListOfAtomsType = std::vector<CellEngineAtom>;
using ListOfCentersType = std::vector<vector3_Real32>;

class Particle : public DoublyLinkedListNode<Particle, UniqueIdUInt64Type>, public PairedNucleotide<Particle>, public LinkedParticles<Particle>
{
public:
    UnsignedInt DiffusionStepStamp = 0;
public:
    bool SelectedForReaction{};
public:
    UniqueIdUInt64Type ParticleUniqueId{};
    UniqueIdUInt32Type ParticleKindId{};
    ChainIdUInt16Type ChainId{};

    UniqueIdUInt32Type GenomeThread{};
    UniqueIdUInt32Type GenomeIndex{};
    UniqueIdUInt32Type GenomeIndexPrev{};
    UniqueIdUInt32Type GenomeIndexNext{};

    ElectricChargeType ElectricCharge{};
    SectorPosType ParticleSectorPos{};
public:
    vector3_Real32 Center{};
    RealType Radius{};
public:
    ListOfVoxelsType ListOfVoxels;
    ListOfAtomsType ListOfAtoms;
    std::vector<std::pair<UnsignedInt, UnsignedInt>> BondsBetweenAtomsToDraw;
public:
    std::string SequenceStr;
    UnsignedInt PositionInSequence{};
public:
    char Nucleotide = '?';
public:
    vector3_16 ParticleColor{};
    vector3_16 UniqueParticleColor{};
    vector3_16 RandomParticleKindColor{};
public:
    UnsignedInt OrderInParticleUniqueId{};
public:
    void SetCenterCoordinates(const RealType XCenterParam, const RealType YCenterParam, const RealType ZCenterParam)
    {
        Center.X = XCenterParam;
        Center.Y = YCenterParam;
        Center.Z = ZCenterParam;
    }
public:
    explicit Particle(const UniqueIdUInt64Type IndexParam, const UniqueIdUInt32Type ParticleKindIdParam, const ChainIdUInt16Type ChainIdParam, const UniqueIdUInt32Type GenomeThreadParam, const UniqueIdUInt32Type GenomeIndexParam, const ElectricChargeType ElectricChargeParam, const vector3_16 UniqueColorParam) : ParticleUniqueId(IndexParam), ParticleKindId(ParticleKindIdParam), ChainId(ChainIdParam), GenomeThread(GenomeThreadParam), GenomeIndex(GenomeIndexParam), ElectricCharge(ElectricChargeParam), UniqueParticleColor(UniqueColorParam)
    {
    }
    explicit Particle(const UniqueIdUInt64Type IndexParam, const UniqueIdUInt32Type ParticleKindIdParam, const ChainIdUInt16Type ChainIdParam, const UniqueIdUInt32Type GenomeThreadParam, const UniqueIdUInt32Type GenomeIndexParam, const ElectricChargeType ElectricChargeParam, std::string SequenceStrParam, const vector3_16 UniqueColorParam) : ParticleUniqueId(IndexParam), ParticleKindId(ParticleKindIdParam), ChainId(ChainIdParam), GenomeThread(GenomeThreadParam), GenomeIndex(GenomeIndexParam), ElectricCharge(ElectricChargeParam), SequenceStr(std::move(SequenceStrParam)), UniqueParticleColor(UniqueColorParam)
    {
    }
public:
    Particle() = default;
};

inline double DistanceOfParticles(const Particle& Particle1, const Particle& Particle2)
{
    return sqrt(pow(static_cast<double>(Particle1.Center.X) - static_cast<double>(Particle2.Center.X), 2.0) + pow(static_cast<double>(Particle1.Center.Y) - static_cast<double>(Particle2.Center.Y), 2.0) + pow(static_cast<double>(Particle1.Center.Z) - static_cast<double>(Particle2.Center.Z), 2.0));
}

inline double DistanceOfParticleFromPoint(const Particle& Particle1, const vector3_Real32& Point)
{
    return sqrt(pow(static_cast<double>(Particle1.Center.X) - static_cast<double>(Point.X), 2.0) + pow(static_cast<double>(Particle1.Center.Y) - static_cast<double>(Point.Y), 2.0) + pow(static_cast<double>(Particle1.Center.Z) - static_cast<double>(Point.Z), 2.0));
}

inline double DistanceOfPoints(const vector3_Real32& Point1, const vector3_Real32& Point2)
{
    return sqrt(pow(static_cast<double>(Point1.X) - static_cast<double>(Point2.X), 2.0) + pow(static_cast<double>(Point1.Y) - static_cast<double>(Point2.Y), 2.0) + pow(static_cast<double>(Point1.Z) - static_cast<double>(Point2.Z), 2.0));
}

#endif
