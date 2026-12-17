// =====================================================================================================================
// CellEngineFullAtomSimulationSpace.cpp - the changed function (complete). The change is between //START OF CHANGE and //END OF CHANGE.
// Used by both MPI exchanges: the atoms received from the neighbor process are in ParticleSenderToInsert.ParticleObject.ListOfAtoms.
// =====================================================================================================================

bool CellEngineFullAtomSimulationSpace::CheckPossibilityOfInsertingParticleToCurrentSectorAndInsertIfPossibleInMPIMultiProcessDiffusion(const ParticleSenderStructForParallelMultiTaskingExecution& ParticleSenderToInsert, UniqueIdUInt64Type& UniqueIdOfNewCreatedParticle)
{
    try
    {
        const auto SimulationSpaceSectorBoundsObject = SimulationSpaceSectorBounds().SetParametersForChosenSector(ParticleSenderToInsert.ReceiverSectorPos.X, ParticleSenderToInsert.ReceiverSectorPos.Y, ParticleSenderToInsert.ReceiverSectorPos.Z, CellEngineConfigDataObject.ShiftCenterX, CellEngineConfigDataObject.ShiftCenterY, CellEngineConfigDataObject.ShiftCenterZ, CellEngineConfigDataObject.SizeOfParticlesSectorX, CellEngineConfigDataObject.SizeOfParticlesSectorY, CellEngineConfigDataObject.SizeOfParticlesSectorZ);
        const auto& ParticleKindToCheck = ParticlesKindsManagerObject.GetParticleKind(ParticleSenderToInsert.ParticleKindId);

        if (CheckIfSpaceIsEmptyAndIsInBoundsForParticleElementsDiffusion(ParticleKindToCheck, Particles, ParticleSenderToInsert.NewParticleCenter.X + ParticleSenderToInsert.Vector.X, ParticleSenderToInsert.NewParticleCenter.Y + ParticleSenderToInsert.Vector.Y, ParticleSenderToInsert.NewParticleCenter.Z + ParticleSenderToInsert.Vector.Z, SimulationSpaceSectorBoundsObject) == true)
        {
            UniqueIdOfNewCreatedParticle = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ParticleSenderToInsert.ParticleKindId, 1, -1, 1, 0, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor())));

            //START OF CHANGE
            // The atoms sent by the neighbor process are in ParticleSenderToInsert.ParticleObject.ListOfAtoms, at the position before the move (like NewParticleCenter).
            // The caller moves the center and all atoms by Vector right after this function.
            if (const auto& AtomsSentByNeighbor = ParticleSenderToInsert.ParticleObject.ListOfAtoms; AtomsSentByNeighbor.empty() == false)
            {
                auto& NewParticle = GetParticleFromUniqueId(UniqueIdOfNewCreatedParticle);
                NewParticle.ListOfAtoms = AtomsSentByNeighbor;
                NewParticle.Radius = ParticleKindToCheck.Radius;
                NewParticle.Center = ParticleSenderToInsert.NewParticleCenter;
            }
            else
                FillParticleElementsInSpace(UniqueIdOfNewCreatedParticle, ParticleKindToCheck, ParticleSenderToInsert.NewParticleCenter.X, ParticleSenderToInsert.NewParticleCenter.Y, ParticleSenderToInsert.NewParticleCenter.Z);
            //END OF CHANGE

            return true;
        }
    }
    CATCH("")

    return false;
}
