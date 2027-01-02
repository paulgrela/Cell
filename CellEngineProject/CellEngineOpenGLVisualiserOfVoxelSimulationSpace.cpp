
#include <limits>
#include <omp.h>
#include "../Common/Compilation/ConditionalCompilationConstants.h"

#ifdef USE_OPENGL

#include <string>

#include <sb7.h>
#include <tuple>

#include "CellEngineDataFile.h"

#include "CellEngineUseful.h"
#include "CellEngineConfigData.h"
#include "CellEngineGraphicsExecutionMeasureTimeStatisticsData.h"
#include "CellEngineOpenGLVisualiser.h"
#include "CellEngineParticlesKindsManager.h"
#include "CellEngineParticlesVoxelsOperations.h"
#include "CellEngineOpenGLVisualiserOfVoxelSimulationSpace.h"

#ifdef USING_MODULES
import CellEngineColors;
#else
#include "CellEngineColors.h"
#endif

std::tuple<UnsignedInt, UnsignedInt, UnsignedInt> CellEngineOpenGLVisualiserOfVoxelSimulationSpace::GetStartPositions()
{
    return { SelectionStartXPos, SelectionStartYPos, SelectionStartZPos };
}

std::tuple<UnsignedInt, UnsignedInt, UnsignedInt> CellEngineOpenGLVisualiserOfVoxelSimulationSpace::GetSteps()
{
    return { SelectionStepX, SelectionStepY, SelectionStepZ };
}

std::tuple<UnsignedInt, UnsignedInt, UnsignedInt> CellEngineOpenGLVisualiserOfVoxelSimulationSpace::GetSizes()
{
    return { SelectionSizeX, SelectionSizeY, SelectionSizeZ };
}

void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::SetVoxelSpaceSelection(const UnsignedInt SelectionStartXParam, const UnsignedInt SelectionStartYParam, const UnsignedInt SelectionStartZParam, const UnsignedInt SelectionStepXParam, const UnsignedInt SelectionStepYParam, const UnsignedInt SelectionStepZParam, const UnsignedInt SelectionSizeXParam, const UnsignedInt SelectionSizeYParam, const UnsignedInt SelectionSizeZParam)
{
    SelectionStartXPos = SelectionStartXParam, SelectionStartYPos = SelectionStartYParam, SelectionStartZPos = SelectionStartZParam;
    SelectionStepX = SelectionStepXParam, SelectionStepY = SelectionStepYParam, SelectionStepZ = SelectionStepZParam;
    SelectionSizeX = SelectionSizeXParam, SelectionSizeY = SelectionSizeYParam, SelectionSizeZ = SelectionSizeZParam;
}

CellEngineOpenGLVisualiserOfVoxelSimulationSpace::CellEngineOpenGLVisualiserOfVoxelSimulationSpace()
{
    try
    {
        SetVoxelSpaceSelection(CellEngineConfigDataObject.SimulationSpaceSelectionStartXPos, CellEngineConfigDataObject.SimulationSpaceSelectionStartYPos, CellEngineConfigDataObject.SimulationSpaceSelectionStartZPos, CellEngineConfigDataObject.SimulationSpaceSelectionStepX, CellEngineConfigDataObject.SimulationSpaceSelectionStepY, CellEngineConfigDataObject.SimulationSpaceSelectionStepZ, CellEngineConfigDataObject.SimulationSpaceSelectionSizeX, CellEngineConfigDataObject.SimulationSpaceSelectionSizeY, CellEngineConfigDataObject.SimulationSpaceSelectionSizeZ);

        for (UnsignedInt PosX = 0; PosX < MaxNumberOfSectors; PosX++)
            for (UnsignedInt PosY = 0; PosY < MaxNumberOfSectors; PosY++)
                for (UnsignedInt PosZ = 0; PosZ < MaxNumberOfSectors; PosZ++)
                {
                    GPUParticlesInSectors[PosX][PosY][PosZ].reserve(1000'000);
                    GPUAtomsInSectors[PosX][PosY][PosZ].reserve(1000'000);
                    GPUAtomsLocalInSectors[PosX][PosY][PosZ].reserve(1000'000);
                }
    }
    CATCH("")
}

void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::SaveVoxelPositionChosenByMouse()
{
    SelectionStartXPos = SaveXMousePosition;
    SelectionStartYPos = SaveYMousePosition;
    SelectionStartZPos = SaveZMousePosition;
}

void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::SetSaveXYZPositions(const UnsignedInt SaveXParam, const UnsignedInt SaveYParam, const UnsignedInt SaveZParam)
{
    SaveXMousePosition = SaveXParam;
    SaveYMousePosition = SaveYParam;
    SaveZMousePosition = SaveZParam;
}

static inline float CovertToGraphicsCoordinateSelected(const UnsignedInt StartParam, const UnsignedInt SpaceParam, const UnsignedInt SizeParam)
{
    return ((static_cast<float>((StartParam + SizeParam) - SpaceParam) - static_cast<float>(SizeParam) / 2) * 4);
}

inline void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::ConvertAtomPosToGraphicCoordinate(CellEngineAtom& CellEngineAtomObjectParam, const UnsignedInt StartXParam, const UnsignedInt StartYParam, const UnsignedInt StartZParam, const UnsignedInt SpaceXParam, const UnsignedInt SpaceYParam, const UnsignedInt SpaceZParam, const UnsignedInt SizeXParam, UnsignedInt SizeYParam, const UnsignedInt SizeZParam) const
{
    if (SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceSelected)
        CellEngineAtomObjectParam.SetAtomPositionsData(CovertToGraphicsCoordinateSelected(StartXParam, SpaceXParam, SizeXParam), CovertToGraphicsCoordinateSelected(StartYParam, SpaceYParam, SizeYParam), CovertToGraphicsCoordinateSelected(StartZParam, SpaceZParam, SizeZParam));
    else
    if (SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull)
        CellEngineAtomObjectParam.SetAtomPositionsData(CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(SpaceXParam), CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(SpaceYParam), CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(SpaceZParam));
}

inline void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::SetParticleParametersToDraw(CellEngineAtom& TempAtomObject, Particle& ParticleObject)
{
    try
    {
        TempAtomObject.ParticleKindId = ParticleObject.ParticleKindId;
        auto ParticleKindObject = ParticlesKindsManagerObject.GetGraphicParticleKind(ParticleObject.ParticleKindId);
        TempAtomObject.AtomColor = ParticleKindObject.AtomColor;
        ParticleObject.ParticleColor = ParticleKindObject.ParticleColor;
        ParticleObject.RandomParticleKindColor = (CellEngineUseful::IsDNAorRNA(TempAtomObject.ParticleKindId) == true ? CellEngineColorsObject.GetDNAorRNAColor(TempAtomObject.ParticleKindId, ParticleObject.ChainId) : ParticleKindObject.RandomParticleColor);

        if (CellEngineConfigDataObject.DNAPaired == true)
            if (CellEngineUseful::IsDNA(TempAtomObject.ParticleKindId) == true && ((CellEngineConfigDataObject.GenomeReadFromFile == false && ParticleObject.GenomeIndex == 0) || (CellEngineConfigDataObject.GenomeReadFromFile == true && (ParticleObject.Prev != nullptr && ParticleObject.Next != nullptr && ParticleObject.PairedNucleotidePtr == nullptr))))
                ParticleObject.RandomParticleKindColor = ParticleObject.UniqueParticleColor = CellEngineUseful::GetVector3FormVMathVec3ForColor(vmath::FromVec4ToVec3(sb7::color::Purple));

        if (CellEngineUseful::IsDNAorRNA(TempAtomObject.ParticleKindId) == true && ((CellEngineConfigDataObject.GenomeReadFromFile == false && ParticleObject.GenomeIndex == 0) || (CellEngineConfigDataObject.GenomeReadFromFile == true && (ParticleObject.Prev == nullptr || ParticleObject.Next == nullptr))))
            ParticleObject.RandomParticleKindColor = ParticleObject.UniqueParticleColor = CellEngineUseful::GetVector3FormVMathVec3ForColor(vmath::FromVec4ToVec3(sb7::color::Blue));

        if (CellEngineUseful::IsDNAorRNA(TempAtomObject.ParticleKindId) == true && (CellEngineConfigDataObject.GenomeReadFromFile == true))
        {
            ParticleObject.GenomeIndexPrev = (ParticleObject.Prev != nullptr ? ParticleObject.Prev->GenomeIndex : 0);
            ParticleObject.GenomeIndexNext = (ParticleObject.Next != nullptr ? ParticleObject.Next->GenomeIndex : 0);
        }
        ParticleObject.Nucleotide = ((CellEngineUseful::IsDNAorRNA(ParticleObject.ParticleKindId) == true) ? CellEngineUseful::GetLetterFromChainIdForDNAorRNA(ParticleObject.ChainId) : '0');
    }
    CATCH("setting particle parameters to draw")
};

void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::GenerateVoxelsForGPUParallel(const UnsignedInt PosXParam, const UnsignedInt XEndParam, const UnsignedInt PosYParam, const UnsignedInt YEndParam, const UnsignedInt PosZParam, const UnsignedInt ZEndParam, const UnsignedInt MainPosX, const UnsignedInt MainPosY, const UnsignedInt MainPosZ, const SimulationSpaceVoxel SimulationSpaceVoxelObject, const SimulationSpaceVoxel LastSimulationSpaceVoxel, UnsignedInt& AtomsCounter, const CellEngineAtom& TempAtomObject, const Particle& ParticleObject)
{
    try
    {
        DEBUG_LOG_GRAPHICS(LoggersManagerObject.LogOnlyToConsole(STREAM("K = " << MainPosX << " " << MainPosY << " " << MainPosZ));)

        if (LastSimulationSpaceVoxel != SimulationSpaceVoxelObject || PosXParam == XEndParam - 2 || PosYParam == YEndParam - 2 || PosZParam == ZEndParam - 2)
        {
            GPUParticle GPUParticleObject;

            // [V40 2027-01] THE COUNT MUST BE THE NUMBER OF ATOMS REALLY WRITTEN, AND IT WAS ONE TOO MANY.
            //
            // Only AtomsCounter atoms were put into GPUAtomsInSectors for this particle - the branch which closes a particle writes no atom of
            // its own. Claiming AtomsCounter + 1 made every particle ask the card for one atom that was never written, and the offset of the
            // sector ran one further ahead for every particle closed in it. After K particles the offsets of that sector were K atoms past the
            // truth, so each particle read the atoms of the one after it and the last ones read past the end of the sector altogether - which is
            // why blobs appeared in places where nothing stands, outside the wall of the cell.
            //
            // The merge which follows advances AtomOffsetTotal by GPUAtomsInSectors[...].size(), the REAL number, so the two only agree when the
            // count here is AtomsCounter. The serial GenerateVoxelsForGPU always used AtomsCounter; only this parallel one differed.
            // An EMPTY particle is not written at all. The condition above closes a particle not only when the voxel changes but also on the
            // last plane of the sector in any direction, and there it fires for voxel after voxel with nothing counted in between - measured on
            // a real cell, 50879 of 74640 particles written were empty ones. They draw nothing, but they fill the table the card must walk.
            if (AtomsCounter > 0)
            {
                GPUParticleObject.AtomOffset = AtomOffsetInSectors[MainPosX][MainPosY][MainPosZ];
                GPUParticleObject.AtomCount = AtomsCounter;

                GPUParticlesInSectors[MainPosX][MainPosY][MainPosZ].emplace_back(std::move(GPUParticleObject));

                AtomOffsetInSectors[MainPosX][MainPosY][MainPosZ] += AtomsCounter;
            }

            AtomsCounter = 0;
        }
        else
        {
            if (CellEngineConfigDataObject.ShowDetailsOfPickedAtomParticle == true)
            {
                GPUAtomLocal GPUAtomLocalObject;
                GPUAtomLocalObject.ParticleSectorXIndex = 0;
                GPUAtomLocalObject.ParticleSectorYIndex = 0;
                GPUAtomLocalObject.ParticleSectorZIndex = 0;
                GPUAtomLocalObject.Index = ParticleObject.ParticleUniqueId;
                GPUAtomLocalObject.AtomOffset = AtomTotalIndexInSectors[MainPosX][MainPosY][MainPosZ];
                GPUAtomsLocalInSectors[MainPosX][MainPosY][MainPosZ].emplace_back(std::move(GPUAtomLocalObject));
            }

            GPUAtom GPUAtomObject;

            GPUAtomObject.X = TempAtomObject.X;
            GPUAtomObject.Y = TempAtomObject.Y;
            GPUAtomObject.Z = TempAtomObject.Z;

            // [V43 2027-01] THE PICKED ATOM CANNOT BE FOUND BY A NUMBER SHARED BETWEEN THE THREADS.
            //
            // It was ChosenAtomObjectIndex == AtomTotalIndex, and AtomTotalIndex was ONE number which all 256 threads increased without any
            // protection. Measured on this very pattern: of 2457600 increases the counter kept only 1418051, and it ended on a different number
            // in every run. So which atom matched the picked one depended on the order the threads happened to run in, and it was a different
            // atom in every picture. The number an atom will have in the whole table is not even known while the sectors are being walked - it
            // is settled afterwards, in the merge - so here the picked PARTICLE decides, which gives the same answer in every picture. The
            // drawing which is not threaded still marks the single picked atom, exactly as it did before.
            const auto ParticleColor = CellEngineUseful::GetVMathVec3FromVector3ForColor(GetColor<CellEngineAtom>(TempAtomObject, ParticleObject, ChosenParticleObject.ParticleUniqueId == ParticleObject.ParticleUniqueId));

            GPUAtomObject.ColorR = ParticleColor.X();
            GPUAtomObject.ColorG = ParticleColor.Y();
            GPUAtomObject.ColorB = ParticleColor.Z();

            GPUAtomsInSectors[MainPosX][MainPosY][MainPosZ].emplace_back(std::move(GPUAtomObject));

            AtomsCounter++;

            AtomTotalIndexInSectors[MainPosX][MainPosY][MainPosZ]++;
        }
    }
    CATCH("");
}

void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::GenerateVoxelsForGPU(const SimulationSpaceVoxel SimulationSpaceVoxelObject, const SimulationSpaceVoxel LastSimulationSpaceVoxel, UnsignedInt& AtomsCounter, const CellEngineAtom& TempAtomObject, const Particle& ParticleObject)
{
    try
    {
        if (LastSimulationSpaceVoxel != SimulationSpaceVoxelObject)
        {
            GPUParticle GPUParticleObject;

            GPUParticleObject.AtomOffset = AtomOffsetTotal;
            GPUParticleObject.AtomCount = AtomsCounter;

            GPUParticles[ParticlesOffsetTotal] = std::move(GPUParticleObject);

            ParticlesOffsetTotal++;

            AtomOffsetTotal += AtomsCounter;

            AtomsCounter = 0;
        }
        else
        {
            // [V43 2027-01] THE PLACE AN ATOM IS WRITTEN AT MUST BE THE PLACE ITS PARTICLE POINTS AT.
            //
            // It was GPUAtoms[AtomTotalIndex], a counter of its own, while the particle written a few lines above points at AtomOffsetTotal. The
            // two agree only while one thread alone does the counting. When the cell is drawn by 256 threads, every thread increased that one
            // counter without protection, so after the threaded walk it held a number with no meaning - measured on this pattern, of 2457600
            // increases it kept between 6421 and 1264208, a different number in every run. The drawing of the nucleotides from the list of
            // particles runs AFTER that walk and writes through this very function, so it put its atoms at that meaningless place while its
            // particles pointed at the true one. The card then drew, for those particles, whatever happened to lie where they pointed - which is
            // the twinkling - and it was different in every picture because the number was different in every picture.
            //
            // The place is now worked out from the two numbers the particle itself is built from, so it cannot fall out of step with them. In the
            // drawing which is not threaded this is the same number AtomTotalIndex used to hold, so nothing changes there.
            const UnsignedInt PlaceInTheTableForThisAtom = AtomOffsetTotal + AtomsCounter;

            if (CellEngineConfigDataObject.ShowDetailsOfPickedAtomParticle == true)
            {
                GPUAtomLocal GPUAtomLocalObject;
                GPUAtomLocalObject.ParticleSectorXIndex = 0;
                GPUAtomLocalObject.ParticleSectorYIndex = 0;
                GPUAtomLocalObject.ParticleSectorZIndex = 0;
                GPUAtomLocalObject.Index = ParticleObject.ParticleUniqueId;
                GPUAtomLocalObject.AtomOffset = PlaceInTheTableForThisAtom;
                GPUAtomsLocal[AtomLocalOffsetTotal] = std::move(GPUAtomLocalObject);
                AtomLocalOffsetTotal++;
            }

            GPUAtom GPUAtomObject;

            GPUAtomObject.X = TempAtomObject.X;
            GPUAtomObject.Y = TempAtomObject.Y;
            GPUAtomObject.Z = TempAtomObject.Z;

            const auto ParticleColor = CellEngineConfigDataObject.RenderTheWholePickedParticleInOnePickingColorForVoxelSpace == false ? CellEngineUseful::GetVMathVec3FromVector3ForColor(GetColor<CellEngineAtom>(TempAtomObject, ParticleObject, ChosenAtomObjectIndex == PlaceInTheTableForThisAtom)) : CellEngineUseful::GetVMathVec3FromVector3ForColor(GetColor<CellEngineAtom>(TempAtomObject, ParticleObject, ChosenParticleObject.ParticleUniqueId == ParticleObject.ParticleUniqueId));

            GPUAtomObject.ColorR = ParticleColor.X();
            GPUAtomObject.ColorG = ParticleColor.Y();
            GPUAtomObject.ColorB = ParticleColor.Z();

            GPUAtoms[PlaceInTheTableForThisAtom] = std::move(GPUAtomObject);

            AtomsCounter++;
        }
    }
    CATCH("");
}

void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::RenderSelectedSpace(const UnsignedInt XStartParam, const UnsignedInt YStartParam, const UnsignedInt ZStartParam, const UnsignedInt XStepParam, const UnsignedInt YStepParam, const UnsignedInt ZStepParam, const UnsignedInt XSizeParam, const UnsignedInt YSizeParam, const UnsignedInt ZSizeParam, CellEngineAtom& TempAtomObject)
{
    try
    {
        UnsignedInt AtomsCounter = 0;

        for (UnsignedInt PosX = XStartParam; PosX < XStartParam + XSizeParam; PosX += XStepParam)
            for (UnsignedInt PosY = YStartParam; PosY < YStartParam + YSizeParam; PosY += YStepParam)
            {
                SimulationSpaceVoxel LastSimulationSpaceVoxel = CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GetSpaceVoxelForOuterClass(PosX, PosY, ZStartParam);

                for (UnsignedInt PosZ = ZStartParam; PosZ < ZStartParam + ZSizeParam; PosZ += ZStepParam)
                    if (PosX < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension && PosY < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension && PosZ < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension)
                    {
                        const SimulationSpaceVoxel SimulationSpaceVoxelObject = CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GetSpaceVoxelForOuterClass(PosX, PosY, PosZ);

                        if (SimulationSpaceVoxelObject != CellEngineParticlesVoxelsOperations::GetZeroSimulationSpaceVoxel())
                        {
                            if (auto FoundParticleIter = CellEngineDataFileObjectPointer->GetParticleIteratorFromUniqueIdData(SimulationSpaceVoxelObject); FoundParticleIter != CellEngineDataFileObjectPointer->GetParticleEndData())
                            {
                                Particle& ParticleObject = FoundParticleIter->second;

                                // [V34 2027-01] when the nucleotides are drawn from the list of particles they must not be drawn here as well
                                if (CellEngineConfigDataObject.DrawParticlesOfDNAAndRNAOfOneVoxelStraightFromTheListOfParticles == true && (SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull || SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceSelected) && CellEngineUseful::IsDNAorRNA(ParticleObject.ParticleKindId) == true)
                                    continue;

                                ConvertAtomPosToGraphicCoordinate(TempAtomObject, XStartParam, YStartParam, ZStartParam, PosX, PosY, PosZ, XSizeParam, YSizeParam, ZSizeParam);

                                if (DrawEmptyVoxels == false || SimulationSpaceVoxelObject != 0)
                                    SetParticleParametersToDraw(TempAtomObject, ParticleObject);

                                if (DrawEmptyVoxels == true || (DrawEmptyVoxels == false && SimulationSpaceVoxelObject != 0 && ParticlesKindsManagerObject.GetGraphicParticleKind(ParticleObject.ParticleKindId).Visible == true))
                                {
                                    if ((SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull && CellEngineConfigDataObject.ViewPositionZ <= CellEngineConfigDataObject.Distance + 700  || (CellEngineConfigDataObject.ViewPositionZ > CellEngineConfigDataObject.Distance + 700 && CellEngineConfigDataObject.RenderCellWithParallelCPUComputing == false)) || SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceSelected)
                                        GenerateVoxelsForGPU(SimulationSpaceVoxelObject, LastSimulationSpaceVoxel, AtomsCounter, TempAtomObject, ParticleObject);
                                    else
                                    if (SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull && CellEngineConfigDataObject.ViewPositionZ > CellEngineConfigDataObject.Distance + 700)
                                        GenerateVoxelsForGPUParallel(PosX, XStartParam + XSizeParam, PosY, YStartParam + YSizeParam, PosZ, ZStartParam + ZSizeParam, XStartParam / XSizeParam, YStartParam / YSizeParam, ZStartParam / ZSizeParam, SimulationSpaceVoxelObject, LastSimulationSpaceVoxel, AtomsCounter, TempAtomObject, ParticleObject);

                                    LastSimulationSpaceVoxel = SimulationSpaceVoxelObject;
                                }
                            }
                            #ifdef SIMULATION_DETAILED_DEBUG_LOG_GRAPHICS
                            else
                                LoggersManagerObject.LogError(STREAM("Try to draw the particle from not existing index = " << SimulationSpaceVoxelObject));
                            #endif
                        }
                        else
                        if (DrawEmptyVoxels == true)
                        {
                            Particle ParticleObject;

                            TempAtomObject.AtomColor = ParticleObject.ParticleColor = ParticleObject.UniqueParticleColor = ParticleObject.RandomParticleKindColor = CellEngineUseful::GetVector3FormVMathVec3ForColor(vmath::FromVec4ToVec3(sb7::color::DeepSkyBlue));

                            ConvertAtomPosToGraphicCoordinate(TempAtomObject, XStartParam, YStartParam, ZStartParam, PosX, PosY, PosZ, XSizeParam, YSizeParam, ZSizeParam);

                            GenerateVoxelsForGPU(SimulationSpaceVoxelObject, LastSimulationSpaceVoxel, AtomsCounter, TempAtomObject, ParticleObject);

                            LastSimulationSpaceVoxel = SimulationSpaceVoxelObject;
                        }
                    }
            }

        // [2027-01-02] THE LAST RUN OF ATOMS OF THIS SECTOR MUST BE CLOSED, OR ITS ATOMS ARE DRAWN WHILE NO PARTICLE POINTS AT THEM.
        //
        // A particle is written only when the voxel CHANGES. When the walk of the sector comes to its end, whatever has been counted since the
        // last change has no particle written for it at all - measured on a real cell, 2246 atoms in 25 sectors, the worst sector 1349 of them.
        //
        // Those atoms are in the table, so they are counted in AtomOffsetTotal, and the drawing renders every atom from 0 to AtomOffsetTotal.
        // But the compute shader writes a place in the output only for atoms that some particle points at, so these ones are DRAWN CARRYING
        // WHATEVER AN EARLIER FRAME LEFT IN THEIR PLACE - their old position, their old colour. That is the rubbish standing where the cell
        // used to be. It grows as the observer moves away, because fewer atoms are written and more of the old ones are left untouched, and it
        // disappears on moving closer, because then there are enough new atoms to write over all of them.
        //
        // Closing the run here gives every atom a particle, so every place in the output is written afresh on every frame.
        if (AtomsCounter > 0)
        {
            const SimulationSpaceVoxel AVoxelWhichCannotBeTheLastOne = std::numeric_limits<SimulationSpaceVoxel>::max();

            if ((SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull && CellEngineConfigDataObject.ViewPositionZ <= CellEngineConfigDataObject.Distance + 700 || (CellEngineConfigDataObject.ViewPositionZ > CellEngineConfigDataObject.Distance + 700 && CellEngineConfigDataObject.RenderCellWithParallelCPUComputing == false)) || SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceSelected)
                GenerateVoxelsForGPU(AVoxelWhichCannotBeTheLastOne, AVoxelWhichCannotBeTheLastOne - 1, AtomsCounter, TempAtomObject, Particle());
            else
            if (SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull && CellEngineConfigDataObject.ViewPositionZ > CellEngineConfigDataObject.Distance + 700)
                GenerateVoxelsForGPUParallel(0, 0, 0, 0, 0, 0, XStartParam / XSizeParam, YStartParam / YSizeParam, ZStartParam / ZSizeParam, AVoxelWhichCannotBeTheLastOne, AVoxelWhichCannotBeTheLastOne - 1, AtomsCounter, TempAtomObject, Particle());
        }
    }
    CATCH("rendering selected voxel simulation space")
}

// [V34 2027-01] HALF OF THE LONGEST LINE ACROSS ONE BLOCK OF VOXELS, in the coordinates in which the drawing judges what is visible.
//
// WHY IT IS NEEDED. The full drawing of the voxel space walks the space in blocks of 64 voxels, and for each block it builds ONE test point and
// asks whether that point is visible. Until now the point was the block's CORNER and the question was asked about the point alone, so a block
// was thrown away whole whenever its corner fell outside - although most of the block was plainly in view. A ribosome sits inside one block and
// so vanished whole or stayed whole, but the chromosome is ONE THREAD which crosses the whole cell and therefore crosses many blocks, so it was
// shown in the blocks which happened to pass and was missing in between: the thread appeared cut into slices. The step which draws every second
// voxel has nothing to do with it, because it is applied INSIDE a block, long after the block has been kept or thrown away.
//
// The cure is to ask the question about the block and not about a point of it: the test point is moved to the MIDDLE of the block, and every
// limit is widened by this radius, so that a block is kept whenever ANY part of it could be seen.
static float GetRadiusOfOneBlockOfVoxelsInGraphicsCoordinates()
{
    // [V36 2027-01] zero unless the switch asks for the whole block to be judged, and zero is exactly the old behaviour
    return CellEngineConfigDataObject.JudgeTheWholeBlockOfVoxelsAndNotOnlyItsCorner == false ? 0.0f : 0.5f * std::sqrt(3.0f) * static_cast<float>(StepSizeXInSectors) * CellEngineConfigDataObject.DivisionFactorForSimulationSpace;
}

// [V36 2027-01] the point by which a block is judged: its corner as it always was, or its middle when the switch asks for it
static UnsignedInt GetPositionOfTheBlockToJudgeItBy(const UnsignedInt PositionOfTheCornerOfTheBlock)
{
    return CellEngineConfigDataObject.JudgeTheWholeBlockOfVoxelsAndNotOnlyItsCorner == false ? PositionOfTheCornerOfTheBlock : PositionOfTheCornerOfTheBlock + StepSizeXInSectors / 2;
}

// [V34 2027-01] DRAWS EVERY NUCLEOTIDE OF DNA AND OF RNA WHICH OCCUPIES ONE VOXEL, STRAIGHT FROM THE LIST OF PARTICLES.
//
// The walk of the grid of voxels cannot show a thread one voxel thick: it keeps or throws away a whole block of 64 voxels on the strength of one
// test, and inside a block it looks only at every second voxel in each direction, which is one voxel in eight. A ribosome of thirty three
// thousand voxels survives both and still looks like a ball; a chromosome one voxel thick does not survive either. Drawn from the list of
// particles there is no block and no step at all: every nucleotide is shown, and the thread is whole and continuous.
//
// The cost does not depend on the size of the space but only on how many such particles there are, and each of them gives exactly one voxel.
void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::DrawParticlesOfDNAAndRNAOfOneVoxelStraightFromTheListOfParticles(const vmath::mat4& ViewMatrix)
{
    try
    {
        CellEngineAtom TempAtomObject;

        // [V36 2027-01] THE SAME SECTOR CULLING AS THE WALK OF THE GRID, SO THAT ONLY THE DNA WHICH CAN BE SEEN IS DRAWN.
        //
        // Drawn without it, all the nucleotides of the chromosome went to the card every single frame, whichever way the camera looked, and that
        // is what made the drawing slow. The blocks of 64 voxels are judged ONCE here, exactly as the walk of the grid judges them, and then each
        // nucleotide is kept or dropped by the block it stands in - one division and one look into a small table. Inside a block which is kept,
        // EVERY nucleotide is drawn, with no step of 2 and no hole, which is the whole point of drawing them from the list.
        bool TheBlockCanBeSeen[MaxNumberOfSectors][MaxNumberOfSectors][MaxNumberOfSectors];

        CellEngineAtom TempAtomObjectForJudgingABlock;

        // [V42 2027-01] THE SELECTED SPACE TAKES ITS NUCLEOTIDES FROM THE LIST TOO.
        //
        // When only a box of the space is drawn, the blocks of 64 voxels have nothing to say: the box itself is the whole of what is shown, and
        // the coordinates handed to the card are measured from the corner of the box and not from the corner of the space. So for the selected
        // space every block is taken as seen, and each voxel is kept or dropped by the walls of the box instead. The corner of the box and the
        // three widths are the very ones the walk of the grid is given a few lines below, so that the nucleotides stand exactly where the rest
        // of the particles of the same box stand.
        const bool TheSelectedSpaceIsBeingDrawn = (SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceSelected);

        UnsignedInt SubStartPos = 0;
        if (CellEngineConfigDataObject.SelectedSpaceStartParametersDrawTypesObject == CellEngineConfigData::SelectedSpaceStartParametersDrawTypes::DrawFromCenter)
            SubStartPos = SelectionSizeX / 2;

        const UnsignedInt BoxStartX = SelectionStartXPos - SubStartPos, BoxStartY = SelectionStartYPos - SubStartPos, BoxStartZ = SelectionStartZPos - SubStartPos;
        const UnsignedInt BoxSizeX = SelectionSizeX, BoxSizeY = SelectionSizeY, BoxSizeZ = SelectionSizeY;

        for (UnsignedInt BlockX = 0; BlockX < MaxNumberOfSectors; BlockX++)
            for (UnsignedInt BlockY = 0; BlockY < MaxNumberOfSectors; BlockY++)
                for (UnsignedInt BlockZ = 0; BlockZ < MaxNumberOfSectors; BlockZ++)
                {
                    if (TheSelectedSpaceIsBeingDrawn == true)
                    {
                        TheBlockCanBeSeen[BlockX][BlockY][BlockZ] = true;
                        continue;
                    }

                    TempAtomObjectForJudgingABlock.SetAtomPositionsData(CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(BlockX * StepSizeXInSectors)), CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(BlockY * StepSizeYInSectors)), CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(BlockZ * StepSizeZInSectors)));

                    TheBlockCanBeSeen[BlockX][BlockY][BlockZ] = RenderObject(TempAtomObjectForJudgingABlock, Particle(), ViewMatrix, true, false, true, false, GetRadiusOfOneBlockOfVoxelsInGraphicsCoordinates());
                }

        UnsignedInt AtomsCounter = 0;
        SimulationSpaceVoxel LastSimulationSpaceVoxel = CellEngineParticlesVoxelsOperations::GetZeroSimulationSpaceVoxel();

        // [V36 2027-01] THE WHOLE CHAIN IS GIVEN TO THE CARD AS **ONE** PARTICLE, AND NOT AS A MILLION PARTICLES OF ONE ATOM EACH.
        //
        // A GPUParticle holds nothing but where its atoms begin and how many there are - the COLOUR sits on each atom. So there is no reason at
        // all for every nucleotide to be a particle of its own, and every reason for it not to be: a million and a half particles of one atom
        // each is work the card must do a million and a half times over, where one particle of a million and a half atoms is work it does once.
        // Each nucleotide keeps its own colour, and picking still names the single nucleotide, because both of those live on the atom.
        const SimulationSpaceVoxel IdOfTheRunWhichHoldsTheWholeChain = std::numeric_limits<SimulationSpaceVoxel>::max();

        bool TheRunWhichHoldsTheWholeChainIsOpen = false;

        // [V40 2027-01] the nucleotides have a step of their own, because the step of the walk of the grid never reaches them here
        const UnsignedInt StepBetweenTheNucleotidesDrawn = std::max(UnsignedInt{ 1 }, CellEngineConfigDataObject.LoadOfNucleotidesOfDNAAndRNAStep);

        UnsignedInt NumberOfNucleotidesLookedAt = 0;

        CellEngineDataFileObjectPointer->ForEachParticleInEverySector([this, &TempAtomObject, &AtomsCounter, &LastSimulationSpaceVoxel, &TheBlockCanBeSeen, &TheRunWhichHoldsTheWholeChainIsOpen, IdOfTheRunWhichHoldsTheWholeChain, StepBetweenTheNucleotidesDrawn, &NumberOfNucleotidesLookedAt, TheSelectedSpaceIsBeingDrawn, BoxStartX, BoxStartY, BoxStartZ, BoxSizeX, BoxSizeY, BoxSizeZ](Particle& ParticleObject)
        {
            if (CellEngineUseful::IsDNAorRNA(ParticleObject.ParticleKindId) == false)
                return;

            if (ParticlesKindsManagerObject.GetGraphicParticleKind(ParticleObject.ParticleKindId).Visible == false)
                return;

            if (ParticleObject.ListOfVoxels.empty() == true)
                return;

            // [V40 2027-01] every Nth nucleotide of the chain is drawn, and the others are passed over
            if (NumberOfNucleotidesLookedAt++ % StepBetweenTheNucleotidesDrawn != 0)
                return;

            // the block this nucleotide stands in decides, exactly as it does for everything else - but only when the whole space is drawn
            if (TheSelectedSpaceIsBeingDrawn == false)
            {
                const UnsignedInt BlockX = ParticleObject.ListOfVoxels[0].X / StepSizeXInSectors, BlockY = ParticleObject.ListOfVoxels[0].Y / StepSizeYInSectors, BlockZ = ParticleObject.ListOfVoxels[0].Z / StepSizeZInSectors;

                if (BlockX >= MaxNumberOfSectors || BlockY >= MaxNumberOfSectors || BlockZ >= MaxNumberOfSectors || TheBlockCanBeSeen[BlockX][BlockY][BlockZ] == false)
                    return;
            }

            SetParticleParametersToDraw(TempAtomObject, ParticleObject);

            // the run which holds the whole chain is opened once, by closing whatever run the walk of the grid left behind
            if (TheRunWhichHoldsTheWholeChainIsOpen == false)
            {
                GenerateVoxelsForGPU(IdOfTheRunWhichHoldsTheWholeChain, LastSimulationSpaceVoxel, AtomsCounter, TempAtomObject, ParticleObject);

                LastSimulationSpaceVoxel = IdOfTheRunWhichHoldsTheWholeChain;
                TheRunWhichHoldsTheWholeChainIsOpen = true;
            }

            for (const auto& VoxelOfParticle : ParticleObject.ListOfVoxels)
            {
                if (TheSelectedSpaceIsBeingDrawn == true)
                {
                    if (VoxelOfParticle.X < BoxStartX || VoxelOfParticle.X >= BoxStartX + BoxSizeX || VoxelOfParticle.Y < BoxStartY || VoxelOfParticle.Y >= BoxStartY + BoxSizeY || VoxelOfParticle.Z < BoxStartZ || VoxelOfParticle.Z >= BoxStartZ + BoxSizeZ)
                        continue;

                    ConvertAtomPosToGraphicCoordinate(TempAtomObject, BoxStartX, BoxStartY, BoxStartZ, VoxelOfParticle.X, VoxelOfParticle.Y, VoxelOfParticle.Z, BoxSizeX, BoxSizeY, BoxSizeZ);
                }
                else
                    ConvertAtomPosToGraphicCoordinate(TempAtomObject, 0, 0, 0, VoxelOfParticle.X, VoxelOfParticle.Y, VoxelOfParticle.Z, 0, 0, 0);

                GenerateVoxelsForGPU(IdOfTheRunWhichHoldsTheWholeChain, LastSimulationSpaceVoxel, AtomsCounter, TempAtomObject, ParticleObject);
            }
        });

        // and the run which holds the whole chain is closed once, at the end
        if (TheRunWhichHoldsTheWholeChainIsOpen == true)
            GenerateVoxelsForGPU(IdOfTheRunWhichHoldsTheWholeChain - 1, IdOfTheRunWhichHoldsTheWholeChain, AtomsCounter, TempAtomObject, Particle());
    }
    CATCH("drawing the nucleotides of dna and rna of one voxel straight from the list of particles")
}


// [V35 2027-01] is there anything at all left for the walk of the grid to draw?
//
// When the nucleotides are taken from the list of particles and nothing BUT dna and rna is set to be visible - which is what the choice ONLY DNA
// does - the walk of the grid reads every voxel of the space, finds the particle in each one, sees that it is not visible or that it is a
// nucleotide already drawn, and throws the work away. At 1024 voxels with a step of 2 that is one hundred and thirty four MILLION voxels read for
// nothing, every single frame. Here it is asked once whether anything remains for the walk to do, and if nothing does the walk is not made.
static bool IsAnythingButDNAAndRNASetToBeVisible()
{
    for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
        if (CellEngineUseful::IsDNAorRNA(ParticleKindObject.first) == false && ParticlesKindsManagerObject.GetGraphicParticleKind(ParticleKindObject.first).Visible == true)
            return true;

    return false;
}

void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::RenderSpace(const vmath::mat4& ViewMatrix)
{
    try
    {
        // [V35 2027-01] the walk of the grid is not made at all when the list of particles already gives everything which is to be seen
        const bool TheWalkOfTheGridHasNothingToDraw = CellEngineConfigDataObject.DrawParticlesOfDNAAndRNAOfOneVoxelStraightFromTheListOfParticles == true && DrawEmptyVoxels == false && IsAnythingButDNAAndRNASetToBeVisible() == false;

        CellEngineAtom TempAtomObject;

        UnsignedInt NumberOfRenderedSelectedSpaces = 0;

        DEBUG_LOG_GRAPHICS(LoggersManagerObject.LogOnlyToConsole(STREAM("P = " << SelectionStartXPos << " " << SelectionStartYPos << " " << SelectionStartZPos << " " << SelectionStepX << " " << SelectionStepY << " " << SelectionStepZ << " " << SelectionSizeX << " " << SelectionSizeY << " " << SelectionSizeZ));)

        if (TheWalkOfTheGridHasNothingToDraw == false && SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull && (CellEngineConfigDataObject.ViewPositionZ <= CellEngineConfigDataObject.Distance + 700 || (CellEngineConfigDataObject.ViewPositionZ > CellEngineConfigDataObject.Distance + 700 && CellEngineConfigDataObject.RenderCellWithParallelCPUComputing == false)))
        {
            const auto start_time111 = chrono::high_resolution_clock::now();

            for (UnsignedInt PosX = SelectionStartXPos; PosX < SelectionSizeX; PosX += SelectionStepX)
                for (UnsignedInt PosY = SelectionStartYPos; PosY < SelectionSizeY; PosY += SelectionStepY)
                    for (UnsignedInt PosZ = SelectionStartZPos; PosZ < SelectionSizeZ; PosZ += SelectionStepZ)
                    {
                        // [V34 2027-01] the MIDDLE of the block of 64 voxels, not its corner, and the block's own radius given to the test
                        TempAtomObject.SetAtomPositionsData(CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(PosX)), CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(PosY)), CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(PosZ)));

                        if (RenderObject(TempAtomObject, Particle(), ViewMatrix, true, false, true, false, GetRadiusOfOneBlockOfVoxelsInGraphicsCoordinates()) == true)
                        {
                            RenderSelectedSpace(PosX, PosY, PosZ, CellEngineConfigDataObject.LoadOfAtomsStep, CellEngineConfigDataObject.LoadOfAtomsStep, CellEngineConfigDataObject.LoadOfAtomsStep, StepSizeXInSectors, StepSizeYInSectors, StepSizeZInSectors, TempAtomObject);
                            NumberOfRenderedSelectedSpaces++;
                        }
                    }

            const auto stop_time111 = chrono::high_resolution_clock::now();

            CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForPreparingParticlesForDrawingByCPUComputationsPhase1 += chrono::duration(stop_time111 - start_time111);
        }
        else
        if (TheWalkOfTheGridHasNothingToDraw == false && SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull && (CellEngineConfigDataObject.RenderCellWithParallelCPUComputing == true && CellEngineConfigDataObject.ViewPositionZ > CellEngineConfigDataObject.Distance + 700))
        {
            for (UnsignedInt PosX = 0; PosX < MaxNumberOfSectors; PosX++)
                for (UnsignedInt PosY = 0; PosY < MaxNumberOfSectors; PosY++)
                    for (UnsignedInt PosZ = 0; PosZ < MaxNumberOfSectors; PosZ++)
                    {
                        GPUParticlesInSectors[PosX][PosY][PosZ].clear();
                        GPUAtomsInSectors[PosX][PosY][PosZ].clear();
                        GPUAtomsLocalInSectors[PosX][PosY][PosZ].clear();
                        AtomOffsetInSectors[PosX][PosY][PosZ] = 0;
                        AtomTotalIndexInSectors[PosX][PosY][PosZ] = 0;
                        TempAtomObjectInSectors[PosX][PosY][PosZ] = {};
                    }

            const auto start_time111 = chrono::high_resolution_clock::now();

            #pragma omp parallel for collapse(3) num_threads(256) default(none) shared(CellEngineConfigDataObject, ViewMatrix, TempAtomObject, NumberOfRenderedSelectedSpaces, AtomOffsetInSectors, GPUAtomsInSectors, GPUParticlesInSectors, GPUAtomsLocalInSectors, TempAtomObjectInSectors) schedule(dynamic)
            for (UnsignedInt PosX = 0; PosX < MaxNumberOfSectors; PosX++)
                for (UnsignedInt PosY = 0; PosY < MaxNumberOfSectors; PosY++)
                    for (UnsignedInt PosZ = 0; PosZ < MaxNumberOfSectors; PosZ++)
                    {
                        // [V34 2027-01] the MIDDLE of the block of 64 voxels, not its corner, and the block's own radius given to the test
                        TempAtomObjectInSectors[PosX][PosY][PosZ].SetAtomPositionsData(CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(PosX * StepSizeXInSectors)), CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(PosY * StepSizeYInSectors)), CellEngineVoxelSimulationSpace::ConvertToGraphicsCoordinate(GetPositionOfTheBlockToJudgeItBy(PosZ * StepSizeZInSectors)));

                        if (RenderObject(TempAtomObjectInSectors[PosX][PosY][PosZ], Particle(), ViewMatrix, true, false, true, false, GetRadiusOfOneBlockOfVoxelsInGraphicsCoordinates()) == true)
                        {
                            RenderSelectedSpace(PosX * StepSizeXInSectors, PosY * StepSizeYInSectors, PosZ * StepSizeZInSectors, CellEngineConfigDataObject.LoadOfAtomsStepX, CellEngineConfigDataObject.LoadOfAtomsStepY, CellEngineConfigDataObject.LoadOfAtomsStepZ, StepSizeXInSectors, StepSizeYInSectors, StepSizeZInSectors, TempAtomObjectInSectors[PosX][PosY][PosZ]);
                            // [V43 2027-01] counted by 256 threads at once, so it has to be counted one thread at a time
                            #pragma omp atomic
                            NumberOfRenderedSelectedSpaces++;
                        }
                    }

            const auto stop_time111 = chrono::high_resolution_clock::now();

            CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForPreparingParticlesForDrawingByCPUComputationsPhase1 += chrono::duration(stop_time111 - start_time111);

            DEBUG_LOG_GRAPHICS(LoggersManagerObject.LogOnlyToConsole(STREAM("END OF PARALLEL -> ParticlesOffsetTotal = " << ParticlesOffsetTotal << " AtomsOffsetTotal = " << AtomOffsetTotal));)

            const auto start_time114 = chrono::high_resolution_clock::now();

            for (UnsignedInt PosX = 0; PosX < MaxNumberOfSectors; PosX++)
                for (UnsignedInt PosY = 0; PosY < MaxNumberOfSectors; PosY++)
                    for (UnsignedInt PosZ = 0; PosZ < MaxNumberOfSectors; PosZ++)
                    {
                        for (auto& GPUParticleInSectors : GPUParticlesInSectors[PosX][PosY][PosZ])
                        {
                            GPUParticleInSectors.AtomOffset += AtomOffsetTotal;
                            GPUParticles[ParticlesOffsetTotal++] = std::move(GPUParticleInSectors);
                        }

                        memcpy(&GPUAtoms[AtomOffsetTotal], GPUAtomsInSectors[PosX][PosY][PosZ].data(), GPUAtomsInSectors[PosX][PosY][PosZ].size() * sizeof(GPUAtom));

                        // [V43 2027-01] the atoms of a sector are numbered from zero WITHIN that sector, so the number kept for picking has to be
                        // moved along by the place where this sector's atoms begin in the whole table, exactly as the offset of a particle is a
                        // few lines above. It was copied unchanged, so picking looked at the atoms of whichever sector begins the table.
                        if (CellEngineConfigDataObject.ShowDetailsOfPickedAtomParticle == true)
                            for (auto& GPUAtomLocalInSectors : GPUAtomsLocalInSectors[PosX][PosY][PosZ])
                            {
                                GPUAtomLocalInSectors.AtomOffset += AtomOffsetTotal;
                                GPUAtomsLocal[AtomLocalOffsetTotal++] = std::move(GPUAtomLocalInSectors);
                            }

                        AtomOffsetTotal += GPUAtomsInSectors[PosX][PosY][PosZ].size();
                    }

            const auto stop_time114 = chrono::high_resolution_clock::now();

            CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForPreparingParticlesForDrawingByCPUComputationsPhase2 += chrono::duration(stop_time114 - start_time114);
        }
        else
        if (SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceSelected)
        {
            UnsignedInt SubStartPos = 0;
            if (CellEngineConfigDataObject.SelectedSpaceStartParametersDrawTypesObject == CellEngineConfigData::SelectedSpaceStartParametersDrawTypes::DrawFromCenter)
                SubStartPos = SelectionSizeX / 2;

            RenderSelectedSpace(SelectionStartXPos - SubStartPos, SelectionStartYPos - SubStartPos, SelectionStartZPos - SubStartPos, SelectionStepX, SelectionStepY, SelectionStepZ, SelectionSizeX, SelectionSizeY, SelectionSizeY, TempAtomObject);
        }

        // [V34 2027-01] after the walk of the grid, because it appends to the same buffers
        // [V42 2027-01] for the selected box as well, and not only for the whole space
        if (CellEngineConfigDataObject.DrawParticlesOfDNAAndRNAOfOneVoxelStraightFromTheListOfParticles == true && (SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceFull || SpaceDrawingType == VoxelSpaceDrawingTypes::DrawVoxelSpaceSelected))
            DrawParticlesOfDNAAndRNAOfOneVoxelStraightFromTheListOfParticles(ViewMatrix);

        DEBUG_LOG_GRAPHICS(LoggersManagerObject.Log(STREAM("NumberOfRenderedSelectedSpaces = " << NumberOfRenderedSelectedSpaces));)

        if (CellEngineConfigDataObject.CheckTheTablesOfParticlesAndAtomsSentToTheCard == true)
            CheckTheTablesOfParticlesAndAtomsSentToTheCard();
    }
    CATCH("rendering voxel simulation space");
}

// [V43 2027-01] WHAT THIS IS FOR.
//
// With the camera standing still, two pictures one after the other must be made of exactly the same numbers. If the lines this writes are the same
// for both pictures, the processor handed the card the same work twice and the difference on the screen is made inside the card. If the lines
// differ, the processor itself gave different work the second time, and then the four numbers say where to look: an atom no particle points at is
// drawn carrying whatever stood in that place in the picture before, and an atom more than one particle points at is written twice by the card,
// whichever of the two wins being decided by the card and not by us.
void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::CheckTheTablesOfParticlesAndAtomsSentToTheCard() const
{
    try
    {
        static std::vector<std::uint8_t> HowManyParticlesPointAtThisAtom;

        if (HowManyParticlesPointAtThisAtom.size() < AtomOffsetTotal)
            HowManyParticlesPointAtThisAtom.resize(AtomOffsetTotal);

        std::fill(HowManyParticlesPointAtThisAtom.begin(), HowManyParticlesPointAtThisAtom.begin() + AtomOffsetTotal, 0);

        UnsignedInt ParticlesPointingPastTheEndOfTheTable = 0;
        UnsignedInt ParticlesWithNoAtomsAtAll = 0;

        for (UnsignedInt ParticleIndex = 0; ParticleIndex < ParticlesOffsetTotal; ParticleIndex++)
        {
            const auto& GPUParticleObject = GPUParticles[ParticleIndex];

            if (GPUParticleObject.AtomCount == 0)
            {
                ParticlesWithNoAtomsAtAll++;
                continue;
            }

            if (static_cast<std::uint64_t>(GPUParticleObject.AtomOffset) + GPUParticleObject.AtomCount > AtomOffsetTotal)
            {
                ParticlesPointingPastTheEndOfTheTable++;
                continue;
            }

            for (std::uint32_t AtomIndexInParticle = 0; AtomIndexInParticle < GPUParticleObject.AtomCount; AtomIndexInParticle++)
                if (HowManyParticlesPointAtThisAtom[GPUParticleObject.AtomOffset + AtomIndexInParticle] < 255)
                    HowManyParticlesPointAtThisAtom[GPUParticleObject.AtomOffset + AtomIndexInParticle]++;
        }

        UnsignedInt AtomsNoParticlePointsAt = 0;
        UnsignedInt AtomsMoreThanOneParticlePointsAt = 0;

        for (UnsignedInt AtomIndex = 0; AtomIndex < AtomOffsetTotal; AtomIndex++)
            if (HowManyParticlesPointAtThisAtom[AtomIndex] == 0)
                AtomsNoParticlePointsAt++;
            else
            if (HowManyParticlesPointAtThisAtom[AtomIndex] > 1)
                AtomsMoreThanOneParticlePointsAt++;

        std::uint64_t ChecksumOfTheAtoms = 1469598103934665603ULL;

        for (UnsignedInt AtomIndex = 0; AtomIndex < AtomOffsetTotal; AtomIndex++)
        {
            const auto& GPUAtomObject = GPUAtoms[AtomIndex];
            const float NumbersOfThisAtom[6] = { GPUAtomObject.X, GPUAtomObject.Y, GPUAtomObject.Z, GPUAtomObject.ColorR, GPUAtomObject.ColorG, GPUAtomObject.ColorB };

            for (const float OneNumberOfThisAtom : NumbersOfThisAtom)
            {
                std::uint32_t BitsOfTheNumber;
                memcpy(&BitsOfTheNumber, &OneNumberOfThisAtom, sizeof(BitsOfTheNumber));
                ChecksumOfTheAtoms = (ChecksumOfTheAtoms ^ BitsOfTheNumber) * 1099511628211ULL;
            }
        }

        LoggersManagerObject.Log(STREAM("CHECK OF THE TABLES SENT TO THE CARD: particles = " << ParticlesOffsetTotal << " atoms = " << AtomOffsetTotal << " | atoms no particle points at = " << AtomsNoParticlePointsAt << " | atoms more than one particle points at = " << AtomsMoreThanOneParticlePointsAt << " | particles with no atoms = " << ParticlesWithNoAtomsAtAll << " | particles pointing past the end = " << ParticlesPointingPastTheEndOfTheTable << " | checksum of the atoms = " << ChecksumOfTheAtoms));
    }
    CATCH("checking the tables of particles and atoms sent to the card")
}

inline void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::DrawChosenAtomUsingStencilBuffer1(const GLuint ChosenParticleCenterIndex)
{
    try
    {
        if (CellEngineConfigDataObject.ShowDetailsOfPickedAtomParticle == true)
        {
            if (ChosenParticleCenterIndex > 0)
            {
                if (ChosenParticleCenterIndex < GPUAtomsLocal.size())
                {
                    if (const auto ParticleIter = CellEngineDataFileObjectPointer->GetParticleIteratorFromUniqueIdData(GPUAtomsLocal[ChosenParticleCenterIndex].Index); ParticleIter != CellEngineDataFileObjectPointer->GetParticleEndData())
                    {
                        DEBUG_LOG_GRAPHICS(LoggersManagerObject.LogOnlyToConsole(STREAM("PICKING OBJECT = " << std::to_string(ChosenParticleCenterIndex) + " " + to_string(GPUAtomsLocal[ChosenParticleCenterIndex].AtomOffset) + " " + to_string(ParticleIter->second.ListOfAtoms.size())));)

                        ChosenParticleObject = ParticleIter->second;
                        ChosenAtomObjectIndex = GPUAtomsLocal[ChosenParticleCenterIndex].AtomOffset;
                    }
                    else
                        throw std::runtime_error("ERROR STENCIL INDEX TOO BIG IN INNER 1 = " + std::to_string(ChosenParticleCenterIndex));
                }

                PrintAtomDescriptionOnScreen(ChosenAtomObject, ChosenParticleObject);
            }
        }
    }
    CATCH("choosing atom using buffer")
}

void CellEngineOpenGLVisualiserOfVoxelSimulationSpace::GetStartCenterPoint()
{
    Center = { 0.0f, 0.0f, 0.0f };
}

#endif