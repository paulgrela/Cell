
#include "CellEngineChemicalReaction.h"
#include "CellEngineChemicalReactionsInBasicSimulationSpace.h"

using namespace std;

bool CellEngineChemicalReactionsInBasicSimulationSpace::CompareFitnessOfParticle(const ParticleKindForChemicalReaction& ParticleKindForReactionObject, Particle& ParticleObjectForReaction)
{
    return
        ((ParticleKindForReactionObject.LinkedParticleTypes.empty() == true && ParticleObjectForReaction.LinkedParticlesPointersList.empty() == true) ||
         (ParticleKindForReactionObject.LinkedParticleTypes.empty() == false && ParticleObjectForReaction.LinkedParticlesPointersList.size() == ParticleKindForReactionObject.LinkedParticleTypes.size()
         && ranges::all_of(ParticleObjectForReaction.LinkedParticlesPointersList, [](const Particle* PointerToParticle){ return PointerToParticle != nullptr; })
         && equal(ParticleObjectForReaction.LinkedParticlesPointersList.begin(), ParticleObjectForReaction.LinkedParticlesPointersList.end(), ParticleKindForReactionObject.LinkedParticleTypes.begin(), [](const Particle* PointerToParticle, const UniqueIdUInt64Type ParticleType){ return PointerToParticle->ParticleKindId == ParticleType; })));
}

void CellEngineChemicalReactionsInBasicSimulationSpace::EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction(const UnsignedInt ParticleUniqueIdChosenForReaction, ListOfCentersType& Centers, vector<Particle>& ParticlesBackup)
{
    try
    {
        auto& ParticleObjectToBeErased = GetParticleFromUniqueId(ParticleUniqueIdChosenForReaction);

        Centers.emplace_back(ParticleObjectToBeErased.Center.X, ParticleObjectToBeErased.Center.Y, ParticleObjectToBeErased.Center.Z);

        DEBUG_LOG(LoggersManagerObject.Log(STREAM("Centers - X = " << to_string(ParticleObjectToBeErased.Center.X) << " Y = " << to_string(ParticleObjectToBeErased.Center.Y) << " Z = " << to_string(ParticleObjectToBeErased.Center.Z) << endl));)

        // [VOXEL THREADS 2026-12] FIX: COPY, NOT MOVE. Before: ParticlesBackup.emplace_back(std::move(ParticleObjectToBeErased));
        // std::move emptied ParticleObjectToBeErased.ListOfVoxels, so RemoveParticle below could not clear the voxels of the erased reactant
        // and every executed reaction left "ghost voxels" with the unique id of a particle which does not exist any more (in every mode, not only threads).
        ParticlesBackup.emplace_back(ParticleObjectToBeErased);

        RemoveParticle(ParticleUniqueIdChosenForReaction, true, false, true);

        RemovedParticlesInReactions++;
    }
    CATCH("erasing particles chosen for reaction and get centers for new products of reaction")
}