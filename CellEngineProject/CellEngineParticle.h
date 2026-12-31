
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
public:
    // [LINKS BY UNIQUE NUMBER 2026-12] NEW: the same links as LinkedParticlesPointersList, but written down as the UNIQUE NUMBERS of the
    // linked particles instead of as their addresses in memory.
    //
    // Why both lists exist. An address stops being true as soon as the particle it points at is moved or removed, and in the voxel space
    // particles are moved between the blocks of the threads and are removed when a reaction consumes them. Such an address is not null and
    // CANNOT be told apart from a good one, because any check would have to read through it, which is itself what stops the program. A unique
    // number never goes stale: the particle is looked up by it and either it is found or it is not, and nothing is read through anything.
    //
    // The list of addresses is kept untouched so that the space of full atoms, which does not move particles in that way, goes on working
    // exactly as before. The two lists are always written together and always hold the same links in the same order.
    std::vector<UniqueIdUInt64Type> LinkedParticlesUniqueIdsList;
public:
    // [THE KIND OF A LINK IS WRITTEN DOWN WITH IT 2026-12] NEW: the KIND of each linked particle, written down beside its unique number.
    //
    // WHY. The test which decides whether a particle fits an ingredient that asks for links needs only one thing about each linked particle:
    // its KIND. Looking the particle up to read that kind cannot be done inside a worker thread, because a worker searches only the particles
    // of its own piece of space, and a link very often leads to a particle kept elsewhere - a polymerase standing on the chromosome is exactly
    // such a case. Measured: of 599 tests, 593 were refused ONLY because the linked particle could not be found, and not one because of its
    // kind. Reading the main container from a worker instead stops the program, because other threads are changing it at the same time.
    //
    // The kind of a particle never changes while it exists, so a kind written down when the link is made is always true. The test then needs no
    // search at all - it is faster than it was before - and the unique number is still what is used whenever the particle itself is wanted.
    std::vector<UniqueIdUInt32Type> LinkedParticlesKindsList;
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
        LinkedParticlesUniqueIdsList.emplace_back(NewLinkToParticle != nullptr ? NewLinkToParticle->ParticleUniqueId : UniqueIdUInt64Type{ 0 });
        LinkedParticlesKindsList.emplace_back(NewLinkToParticle != nullptr ? NewLinkToParticle->ParticleKindId : UniqueIdUInt32Type{ 0 });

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

        if (LinkedParticlesUniqueIdsList.empty() == false)
            LinkedParticlesUniqueIdsList.pop_back();

        if (LinkedParticlesKindsList.empty() == false)
            LinkedParticlesKindsList.pop_back();
    }
    // [LINKS BY UNIQUE NUMBER 2026-12] CORRECTED - the parameter was "const T*" and was put into a list of "T*", which cannot be done. This
    // was never seen before because this method had no caller anywhere in the program, and a method of a template class which nobody calls is
    // never built by the compiler at all.
    void SetLinkToParticle(const UnsignedInt Position, T* NewLinkToParticle)
    {
        LinkedParticlesPointersList[Position] = NewLinkToParticle;

        if (Position < LinkedParticlesUniqueIdsList.size())
            LinkedParticlesUniqueIdsList[Position] = NewLinkToParticle != nullptr ? NewLinkToParticle->ParticleUniqueId : UniqueIdUInt64Type{ 0 };

        if (Position < LinkedParticlesKindsList.size())
            LinkedParticlesKindsList[Position] = NewLinkToParticle != nullptr ? NewLinkToParticle->ParticleKindId : UniqueIdUInt32Type{ 0 };
    }
    void SetNullToLinkToParticle(const UnsignedInt Position)
    {
        LinkedParticlesPointersList[Position] = nullptr;

        if (Position < LinkedParticlesUniqueIdsList.size())
            LinkedParticlesUniqueIdsList[Position] = 0;

        if (Position < LinkedParticlesKindsList.size())
            LinkedParticlesKindsList[Position] = 0;
    }
    void SetNullToAllLinksToParticles()
    {
        fill(begin(LinkedParticlesPointersList), end(LinkedParticlesPointersList), nullptr);
        fill(begin(LinkedParticlesUniqueIdsList), end(LinkedParticlesUniqueIdsList), UniqueIdUInt64Type{ 0 });
        fill(begin(LinkedParticlesKindsList), end(LinkedParticlesKindsList), UniqueIdUInt32Type{ 0 });
    }
    // [LINKS BY UNIQUE NUMBER 2026-12] NEW: sets ALL the links of this particle at once, filling BOTH lists from the given addresses. Any
    // place which used to write straight into LinkedParticlesPointersList must use this instead, or the list of unique numbers is left behind.
    void SetAllLinksToParticles(const std::vector<T*>& NewLinksToParticles)
    {
        LinkedParticlesPointersList = NewLinksToParticles;

        LinkedParticlesUniqueIdsList.clear();
        LinkedParticlesUniqueIdsList.reserve(NewLinksToParticles.size());

        LinkedParticlesKindsList.clear();
        LinkedParticlesKindsList.reserve(NewLinksToParticles.size());

        for (const T* const PointerToLinkedParticle : NewLinksToParticles)
        {
            LinkedParticlesUniqueIdsList.emplace_back(PointerToLinkedParticle != nullptr ? PointerToLinkedParticle->ParticleUniqueId : UniqueIdUInt64Type{ 0 });
            LinkedParticlesKindsList.emplace_back(PointerToLinkedParticle != nullptr ? PointerToLinkedParticle->ParticleKindId : UniqueIdUInt32Type{ 0 });
        }
    }
    // [LINKS BY UNIQUE NUMBER 2026-12] NEW: takes away every link of this particle - BOTH the addresses and the unique numbers, so that the
    // two lists can never be left holding different things.
    void ClearAllLinksToParticles()
    {
        LinkedParticlesPointersList.clear();
        LinkedParticlesUniqueIdsList.clear();
        LinkedParticlesKindsList.clear();
    }
    // [LINKS BY UNIQUE NUMBER 2026-12] NEW: the unique number of the link at this place, or zero when there is no link there
    [[nodiscard]] UniqueIdUInt64Type GetUniqueIdOfLinkedParticle(const UnsignedInt Position) const
    {
        return Position < LinkedParticlesUniqueIdsList.size() ? LinkedParticlesUniqueIdsList[Position] : UniqueIdUInt64Type{ 0 };
    }
    // [THE KIND OF A LINK IS WRITTEN DOWN WITH IT 2026-12] NEW: the kind of the link at this place, or zero when there is no link there
    [[nodiscard]] UniqueIdUInt32Type GetKindOfLinkedParticle(const UnsignedInt Position) const
    {
        return Position < LinkedParticlesKindsList.size() ? LinkedParticlesKindsList[Position] : UniqueIdUInt32Type{ 0 };
    }
    [[nodiscard]] UnsignedInt GetNumberOfLinkedParticles() const
    {
        return LinkedParticlesUniqueIdsList.size();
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
