
#ifndef CELL_ENGINE_BASIC_PARTICLES_OPERATIONS_H
#define CELL_ENGINE_BASIC_PARTICLES_OPERATIONS_H

#include "CellEngineTypes.h"
#include "CellEngineParticle.h"
#include "CellEngineParticleKind.h"
#include "CellEngineParticleUniqueIdGenerator.h"
#include "CellEngineParticlesVoxelsOperations.h"
#include "CellEngineBasicParallelTasksExecutionData.h"

// [VOXEL THREADS DNA 2026-12] NEW: in the parallel execution in voxel space blocks a worker holds the particles of ONE block, so asking for a unique id which this block does not hold
// must not create a particle. operator[] of the map would create a default particle (no kind, no voxels) and insert it - such a ghost particle would then be found by the next
// collecting of particles of the block, by the checking of consistency, by the counters and by the gathering to the main container. Every worker counts such misses itself
// (no synchronization) and the counters are summed after the execution.
inline thread_local bool FindParticleByUniqueIdWithoutCreatingItInThread = false;
inline thread_local UnsignedInt NumberOfParticlesNotFoundByUniqueIdInThread = 0;
inline thread_local Particle ParticleNotFoundByUniqueIdInThread;

class CellEngineBasicParticlesOperations : public CellEngineBasicParallelTasksExecutionData
{
protected:
    CellEngineParticleUniqueIdGenerator ParticleUniqueIdGenerator{};
protected:
    ParticlesContainer<Particle>& Particles;
protected:
    inline ParticlesDetailedContainer<Particle>& GetParticles()
    {
        if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
            return Particles[CurrentSectorPos.PosX][CurrentSectorPos.PosY][CurrentSectorPos.PosZ].Particles;
        else
        {
            if (CurrentParallelTaskIndex == 0)
                return Particles[0][0][0].Particles;
            else
                return ParticlesForThreads;
        }
    }
public:
    // [VOXEL THREADS DNA 2026-12] NEW: the particle of this unique id, or nullptr when the container does not hold it - without creating anything
    inline Particle* FindParticleFromUniqueId(const UniqueIdUInt64Type ParticleUniqueId)
    {
        auto& ParticlesOfSpace = GetParticles();

        const auto ParticleIterator = ParticlesOfSpace.find(ParticleUniqueId);

        return ParticleIterator == ParticlesOfSpace.end() ? nullptr : &ParticleIterator->second;
    }
    // [VOXEL THREADS DNA 2026-12] CHANGED: in the workers of voxel space blocks the particle is only looked for and a miss is counted and logged instead of creating a ghost particle.
    // Before: return GetParticles()[ParticleUniqueId];
    inline Particle& GetParticleFromUniqueId(const UniqueIdUInt64Type ParticleUniqueId)
    {
        if (FindParticleByUniqueIdWithoutCreatingItInThread == true)
        {
            if (Particle* ParticleFoundObject = FindParticleFromUniqueId(ParticleUniqueId); ParticleFoundObject != nullptr)
                return *ParticleFoundObject;

            NumberOfParticlesNotFoundByUniqueIdInThread++;

            return ParticleNotFoundByUniqueIdInThread;
        }

        return GetParticles()[ParticleUniqueId];
    }
protected:
    void InitiateFreeParticlesUniqueIdsForAllSectors();
protected:
    inline UniqueIdUInt64Type GetNewParticleUniqueIdFinal()
    {
        if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
            return Particles[CurrentSectorPos.PosX][CurrentSectorPos.PosY][CurrentSectorPos.PosZ].ParticleUniqueIdGenerator.GetNewParticleUniqueId();
        else
        {
            if (CurrentParallelTaskIndex == 0)
                return Particles[0][0][0].ParticleUniqueIdGenerator.GetNewParticleUniqueId();
            else
                return ParticleUniqueIdGenerator.GetNewParticleUniqueId();
        }
    }
    inline UniqueIdUInt64Type GetNewFreeParticleUniqueId()
    {
        if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
        {
            UniqueIdUInt64Type NewParticleUniqueId = Particles[CurrentSectorPos.PosX][CurrentSectorPos.PosY][CurrentSectorPos.PosZ].ParticleUniqueIdGenerator.GetNewParticleUniqueId();

            while (GetParticles().contains(NewParticleUniqueId) == true)
                NewParticleUniqueId = Particles[CurrentSectorPos.PosX][CurrentSectorPos.PosY][CurrentSectorPos.PosZ].ParticleUniqueIdGenerator.GetNewParticleUniqueId();

            return NewParticleUniqueId;
        }
        else
        {
            if (CurrentParallelTaskIndex == 0)
            {
                UniqueIdUInt64Type NewParticleUniqueId = Particles[0][0][0].ParticleUniqueIdGenerator.GetNewParticleUniqueId();

                while (GetParticles().contains(NewParticleUniqueId) == true)
                    NewParticleUniqueId = Particles[0][0][0].ParticleUniqueIdGenerator.GetNewParticleUniqueId();

                return NewParticleUniqueId;
            }
            else
            {
                UniqueIdUInt64Type NewParticleUniqueId = ParticleUniqueIdGenerator.GetNewParticleUniqueId();

                while (GetParticles().contains(NewParticleUniqueId) == true)
                    NewParticleUniqueId = ParticleUniqueIdGenerator.GetNewParticleUniqueId();

                return NewParticleUniqueId;
            }
        }
    }
public:
    void SetCurrentSectorPos(const SectorPosType& CurrentSectorPosParam)
    {
        CurrentSectorPos = CurrentSectorPosParam;
    }
public:
    UniqueIdUInt64Type AddNewParticle(const Particle& ParticleParam)
    {
        GetParticles()[ParticleParam.ParticleUniqueId] = ParticleParam;
        return ParticleParam.ParticleUniqueId;
    }
protected:
    virtual void RemoveParticle(UniqueIdUInt64Type ParticleUniqueId, bool ClearElements, bool CountAllParticlesBool, bool PrintLogs) = 0;
public:
    template <class T, class A>
    void PreprocessData(const std::vector<A> Particle::*ListOfElements, const std::vector<A> ParticleKind::*ListOfElementsOfParticleKind, bool UpdateParticleKindListOfElementsBool);
protected:
    template <class T, class A>
    void GetMinMaxCoordinatesForAllParticles(const std::vector<A> Particle::*ListOfElements, const std::vector<A> ParticleKind::*ListOfElementsOfParticleKind, bool UpdateParticleKindListOfElementsBool) const;
    template <class T>
    static void GetMinMaxOfCoordinates(T PosX, T PosY, T PosZ, T& XMinParam, T& XMaxParam, T& YMinParam, T& YMaxParam, T& ZMinParam, T& ZMaxParam);
    template <class T, class A>
    static void UpdateParticleKindListOfElements(const Particle& ParticleObject, const std::vector<A> Particle::*ListOfElements, const std::vector<A> ParticleKind::*ListOfElementsOfParticleKind, T ParticleXMin, T ParticleXMax, T ParticleYMin, T ParticleYMax, T ParticleZMin, T ParticleZMax, T XSizeDiv2, T YSizeDiv2, T ZSizeDiv2);
public:
    template <class T, class A>
    static void GetMinMaxCoordinatesForParticle(Particle& ParticleObject, const std::vector<A> Particle::*ListOfElements, const std::vector<A> ParticleKind::*ListOfElementsOfParticleKind, bool UpdateParticleKindListOfElements);
protected:
    std::vector<UniqueIdUInt64Type> GetAllParticlesWithChosenParticleType(ParticlesTypes ParticleTypeParam) const;
    std::vector<UniqueIdUInt64Type> GetAllParticlesWithChosenParticleKindId(UniqueIdUInt64Type ParticleKindId) const;
    UnsignedInt GetNumberOfParticlesWithChosenParticleKindId(UniqueIdUInt64Type ParticleKindId) const;
protected:
    explicit CellEngineBasicParticlesOperations(ParticlesContainer<Particle>& ParticlesParam) : Particles(ParticlesParam)
    {
    }
public:
    virtual ~CellEngineBasicParticlesOperations() = default;
};

#endif
