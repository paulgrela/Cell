
#ifndef CELL_ENGINE_PARTICLES_VOXELS_OPERATIONS_H
#define CELL_ENGINE_PARTICLES_VOXELS_OPERATIONS_H

#include "DestinationPlatform.h"
#include "TerminalColorsUtils.h"

#include "CellEngineParticle.h"
#include "CellEngineBasicVoxelsOperations.h"

// [VOXEL THREADS DNA 2026-12] NEW: counted in every thread for itself (no synchronization) - how many times a write was refused because the position was outside the exclusive region
// of the block processed now. The counter is read around the execution of one reaction, so a sector whose reaction needs a larger region can be sent to a higher level.
inline thread_local UnsignedInt NumberOfWritesRefusedOutsideAllowedRegionInThread = 0;

class CellEngineParticlesVoxelsOperations : public CellEngineBasicVoxelsOperations
{
public:
    void SetAllVoxelsInListOfVoxelsToValueForOuterClass(const ListOfVoxelsType& ListOfVoxels, const SimulationSpaceVoxel SimulationSpaceVoxelValue) const
    {
        SetAllVoxelsInListOfVoxelsToValue(ListOfVoxels, SimulationSpaceVoxelValue);
    }
public:
    static inline SimulationSpaceVoxel GetZeroSimulationSpaceVoxel()
    {
        return 0;
    }
protected:
    inline void SetAllVoxelsInListOfVoxelsToValue(const ListOfVoxelsType& ListOfVoxels, SimulationSpaceVoxel SimulationSpaceVoxelValue) const
    {
        try
        {
            for (const auto& [X, Y, Z] : ListOfVoxels)
                GetSpaceVoxel(X, Y, Z) = SimulationSpaceVoxelValue;
        }
        CATCH("making all zero voxels in list of voxels")
    }
protected:
    static inline void MoveAllVoxelsInParticleVoxelListByVector(Particle &ParticleObject, const SignedInt VectorX, const SignedInt VectorY, const SignedInt VectorZ)
    {
        try
        {
            for (auto& [X, Y, Z] : ParticleObject.ListOfVoxels)
            {
                X += VectorX;
                Y += VectorY;
                Z += VectorZ;
            }
        }
        CATCH_AND_THROW("moving all voxels in particle voxel list by vector")
    }
protected:
    inline void MoveParticleByVector(Particle &ParticleObject, const SignedInt VectorX, const SignedInt VectorY, const SignedInt VectorZ) const
    {
        try
        {
            SetAllVoxelsInListOfVoxelsToValue(ParticleObject.ListOfVoxels, GetZeroSimulationSpaceVoxel());

            MoveAllVoxelsInParticleVoxelListByVector(ParticleObject, VectorX, VectorY, VectorZ);

            SetAllVoxelsInListOfVoxelsToValue(ParticleObject.ListOfVoxels, ParticleObject.ParticleUniqueId);

            ParticleObject.SetCenterCoordinates(ParticleObject.Center.X + static_cast<float>(VectorX), ParticleObject.Center.Y + static_cast<float>(VectorY), ParticleObject.Center.Z + static_cast<float>(VectorZ));
        }
        CATCH_AND_THROW("moving particle by vector")
    }
protected:
    inline void MoveParticleNearOtherParticle(Particle &ParticleObject, const Particle &NewPositionParticleObject, const SignedInt AddX, const SignedInt AddY, const SignedInt AddZ) const
    {
        try
        {
            MoveParticleByVector(ParticleObject, NewPositionParticleObject.ListOfVoxels[0].X - ParticleObject.ListOfVoxels[0].X + AddX, NewPositionParticleObject.ListOfVoxels[0].Y - ParticleObject.ListOfVoxels[0].Y + AddY, NewPositionParticleObject.ListOfVoxels[0].Z - ParticleObject.ListOfVoxels[0].Z + AddZ);
        }
        CATCH("moving particle near other particles")
    }
protected:
    [[nodiscard]] inline bool CheckFreeSpaceForParticleMovedByVector(const Particle &ParticleObject, const SignedInt VectorX, const SignedInt VectorY, const SignedInt VectorZ) const
    {
        try
        {
            for (const auto& [X, Y, Z] : ParticleObject.ListOfVoxels)
            {
                const UnsignedInt TestedPosX = X + VectorX;
                const UnsignedInt TestedPosY = Y + VectorY;
                const UnsignedInt TestedPosZ = Z + VectorZ;
                if (GetSpaceVoxel(TestedPosX, TestedPosY, TestedPosZ) != GetZeroSimulationSpaceVoxel() && GetSpaceVoxel(TestedPosX, TestedPosY, TestedPosZ) != ParticleObject.ParticleUniqueId)
                    return false;
            }
        }
        CATCH("checking free space for particle moved by vector")

        return true;
    }
protected:
    [[nodiscard]] inline bool CheckFreeSpaceAndBoundsForListOfVoxels(const ListOfVoxelsType& ListOfVoxels, const UnsignedInt VectorX, const UnsignedInt VectorY, const UnsignedInt VectorZ, const SimulationSpaceSectorBounds& SimulationSpaceSectorBoundsObjectParam) const
    {
        try
        {
            // [VOXEL THREADS 2026-12] FIX: BOUNDS ARE CHECKED BEFORE THE VOXEL IS READ - so a voxel outside the given bounds is never touched.
            // It is required by parallel execution (a thread may only read voxels of its own exclusive region given here as bounds).
            // Before: if (GetSpaceVoxel(X + VectorX, Y + VectorY, Z + VectorZ) != GetZeroSimulationSpaceVoxel() || !(bounds...)) - the voxel was read first.
            for (const auto& [X, Y, Z] : ListOfVoxels)
            {
                // [VOXEL THREADS 2026-12] FIX: tested position computed once, then bounds are tested first and the voxel is read only inside the bounds
                const UnsignedInt TestedPosX = X + VectorX;
                const UnsignedInt TestedPosY = Y + VectorY;
                const UnsignedInt TestedPosZ = Z + VectorZ;
                // [VOXEL THREADS DNA 2026-12] CHANGED: the test of the bounds is the same as before, but a position REFUSED BY THE BOUNDS is counted separately from an occupied voxel -
                // the caller can then send the whole sector to a level with a larger exclusive region instead of only counting the reaction as not executed.
                // Before: if (!(bounds) || GetSpaceVoxel(...) != GetZeroSimulationSpaceVoxel()) return false;
                if (!(static_cast<RealType>(TestedPosX) >= SimulationSpaceSectorBoundsObjectParam.StartXPos && static_cast<RealType>(TestedPosX) < SimulationSpaceSectorBoundsObjectParam.StartXPos + SimulationSpaceSectorBoundsObjectParam.SizeX && static_cast<RealType>(TestedPosY) >= SimulationSpaceSectorBoundsObjectParam.StartYPos && static_cast<RealType>(TestedPosY) < SimulationSpaceSectorBoundsObjectParam.StartYPos + SimulationSpaceSectorBoundsObjectParam.SizeY && static_cast<RealType>(TestedPosZ) >= SimulationSpaceSectorBoundsObjectParam.StartZPos && static_cast<RealType>(TestedPosZ) < SimulationSpaceSectorBoundsObjectParam.StartZPos + SimulationSpaceSectorBoundsObjectParam.SizeZ))
                {
                    NumberOfWritesRefusedOutsideAllowedRegionInThread++;
                    return false;
                }
                if (GetSpaceVoxel(TestedPosX, TestedPosY, TestedPosZ) != GetZeroSimulationSpaceVoxel())
                    return false;
            }
        }
        CATCH("checking free space for list of voxels")

        return true;
    }
protected:
    [[nodiscard]] inline bool CheckFreeSpaceAndBoundsForParticleMovedByVector(const Particle &ParticleObject, const SignedInt VectorX, const SignedInt VectorY, const SignedInt VectorZ, const UnsignedInt StartXPosParam, const UnsignedInt StartYPosParam, const UnsignedInt StartZPosParam, const UnsignedInt SizeXParam, const UnsignedInt SizeYParam, const UnsignedInt SizeZParam) const
    {
        try
        {
            // [VOXEL THREADS 2026-12] FIX: BOUNDS ARE CHECKED BEFORE THE VOXEL IS READ - for X = 0 and VectorX = -1 the unsigned TestedPosX wraps around to a huge value,
            // the former order read such a voxel far outside the space before the bounds check rejected it (and in parallel execution a thread
            // must not read voxels outside of its exclusive region). Before: if ((GetSpaceVoxel(...) != 0 && GetSpaceVoxel(...) != Id) || !(bounds...))
            for (const auto& [X, Y, Z] : ParticleObject.ListOfVoxels)
            {
                const UnsignedInt TestedPosX = X + VectorX;
                const UnsignedInt TestedPosY = Y + VectorY;
                const UnsignedInt TestedPosZ = Z + VectorZ;
                // [VOXEL THREADS 2026-12] FIX: first bounds, then the voxel (two separate tests instead of one condition which read the voxel first)
                if (!(TestedPosX >= StartXPosParam && TestedPosX < StartXPosParam + SizeXParam && TestedPosY >= StartYPosParam && TestedPosY < StartYPosParam + SizeYParam && TestedPosZ >= StartZPosParam && TestedPosZ < StartZPosParam + SizeZParam))
                    return false;
                if (const SimulationSpaceVoxel VoxelValue = GetSpaceVoxel(TestedPosX, TestedPosY, TestedPosZ); VoxelValue != GetZeroSimulationSpaceVoxel() && VoxelValue != ParticleObject.ParticleUniqueId)
                    return false;
            }
        }
        CATCH("checking bounds and free space for particle moved by vector")

        return true;
    }
protected:
    inline bool MoveParticleByVectorIfVoxelSpaceIsEmptyAndIsInBounds(Particle &ParticleObject, const SignedInt VectorX, const SignedInt VectorY, const SignedInt VectorZ, const UnsignedInt StartXPosParam, const UnsignedInt StartYPosParam, const UnsignedInt StartZPosParam, const UnsignedInt SizeXParam, const UnsignedInt SizeYParam, const UnsignedInt SizeZParam) const
    {
        try
        {
            if (CheckFreeSpaceAndBoundsForParticleMovedByVector(ParticleObject, VectorX, VectorY, VectorZ, StartXPosParam, StartYPosParam, StartZPosParam, SizeXParam, SizeYParam, SizeZParam) == true)
                MoveParticleByVector(ParticleObject, VectorX, VectorY, VectorZ);
            else
                return false;
        }
        CATCH_AND_THROW("moving particle by vector if voxel space is empty and is in bounds")

        return true;
    }
protected:
    inline void MoveParticleNearOtherParticleIfVoxelSpaceIsEmptyOrNearSpace(Particle &ParticleObject, const Particle &NewPositionParticleObject, const SignedInt AddX, const SignedInt AddY, const SignedInt AddZ) const
    {
        try
        {
            bool FoundFreeSpace = false;

            const SignedInt VecX = NewPositionParticleObject.ListOfVoxels[0].X - ParticleObject.ListOfVoxels[0].X;
            const SignedInt VecY = NewPositionParticleObject.ListOfVoxels[0].Y - ParticleObject.ListOfVoxels[0].Y;
            const SignedInt VecZ = NewPositionParticleObject.ListOfVoxels[0].Z - ParticleObject.ListOfVoxels[0].Z;

            for (SignedInt PosX = VecX - AddX; PosX < VecX + AddX; PosX++)
                for (SignedInt PosY = VecY - AddY; PosY < VecY + AddY; PosY++)
                    for (SignedInt PosZ = VecZ - AddZ; PosZ < VecZ + AddZ; PosZ++)
                        if (CheckFreeSpaceForParticleMovedByVector(ParticleObject, PosX, PosY, PosZ) == true)
                        {
                            DEBUG_LOG_CHEMICAL_REACTION(LoggersManagerObject.Log(STREAM(terminal_colors_utils::green << "FREE SPACE FOUND " << VecX << " " << VecY << " " << VecZ << " " << PosX << " " << PosY << " " << PosZ << terminal_colors_utils::white));)

                            MoveParticleByVector(ParticleObject, PosX, PosY, PosZ);
                            FoundFreeSpace = true;
                            goto Outside;
                        }
            Outside:

            #if defined(SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION)
            if (FoundFreeSpace == false)
                LoggersManagerObject.Log(STREAM(terminal_colors_utils::red << "FREE SPACE NOT FOUND " << VecX << " " << VecY << " " << VecZ << " " << terminal_colors_utils::white));
            #endif
        }
        CATCH("moving particle near other particles")
    }
};

#endif
