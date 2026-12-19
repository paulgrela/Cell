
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

        // [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5): links of the reactant and of its partners are saved before RemoveParticle cuts them (see CancelChemicalReaction).
        // ParticlesBackup is empty for the first reactant of every reaction - then links saved for the former reaction are not needed any more.
        if (ParticlesBackup.empty() == true)
            LinksOfParticlesBeforeReaction.clear();
        SaveLinksOfParticleErasedInReactionAndOfItsPartners(ParticleObjectToBeErased);

        // [VOXEL THREADS 2026-12] FIX: COPY, NOT MOVE. Before: ParticlesBackup.emplace_back(std::move(ParticleObjectToBeErased));
        // std::move emptied ParticleObjectToBeErased.ListOfVoxels, so RemoveParticle below could not clear the voxels of the erased reactant
        // and every executed reaction left "ghost voxels" with the unique id of a particle which does not exist any more (in every mode, not only threads).
        ParticlesBackup.emplace_back(ParticleObjectToBeErased);

        RemoveParticle(ParticleUniqueIdChosenForReaction, true, false, true);

        RemovedParticlesInReactions++;
    }
    CATCH("erasing particles chosen for reaction and get centers for new products of reaction")
}

// [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5): links of the particle erased in the current reaction and of all its partners are saved, and the particle is marked as erased -
// the partners are saved too, because RemoveParticle cuts the links on both sides
void CellEngineChemicalReactionsInBasicSimulationSpace::SaveLinksOfParticleErasedInReactionAndOfItsPartners(Particle& ParticleObjectToBeErased)
{
    try
    {
        if (ParticleObjectToBeErased.Prev != nullptr || ParticleObjectToBeErased.Next != nullptr || ParticleObjectToBeErased.PairedNucleotidePtr != nullptr || ParticleObjectToBeErased.LinkedParticlesPointersList.empty() == false)
        {
            SaveLinksOfParticleBeforeReaction(ParticleObjectToBeErased);

            for (Particle* PartnerPointer : { ParticleObjectToBeErased.Prev, ParticleObjectToBeErased.Next, ParticleObjectToBeErased.PairedNucleotidePtr })
                if (PartnerPointer != nullptr)
                    SaveLinksOfParticleBeforeReaction(*PartnerPointer);

            for (Particle* PartnerPointer : ParticleObjectToBeErased.LinkedParticlesPointersList)
                if (PartnerPointer != nullptr)
                    SaveLinksOfParticleBeforeReaction(*PartnerPointer);
        }

        if (const auto LinksIterator = ranges::find_if(LinksOfParticlesBeforeReaction, [&ParticleObjectToBeErased](const LinksOfParticleBeforeReaction& Links){ return Links.ParticleUniqueId == ParticleObjectToBeErased.ParticleUniqueId; }); LinksIterator != LinksOfParticlesBeforeReaction.end())
            LinksIterator->ErasedInReaction = true;
    }
    CATCH("saving links of particle erased in reaction and of its partners")
}

// [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5): saves all links of a particle, only the first time in the current reaction - later its links may be already cut
// by erasing of another reactant, and the state before the reaction is needed
void CellEngineChemicalReactionsInBasicSimulationSpace::SaveLinksOfParticleBeforeReaction(Particle& ParticleObject)
{
    try
    {
        if (ranges::any_of(LinksOfParticlesBeforeReaction, [&ParticleObject](const LinksOfParticleBeforeReaction& Links){ return Links.ParticleUniqueId == ParticleObject.ParticleUniqueId; }) == false)
            LinksOfParticlesBeforeReaction.emplace_back(LinksOfParticleBeforeReaction{ ParticleObject.ParticleUniqueId, &ParticleObject, false, ParticleObject.Prev, ParticleObject.Next, ParticleObject.PairedNucleotidePtr, ParticleObject.LinkedParticlesPointersList });
    }
    CATCH("saving links of particle before reaction")
}

// [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5): called by CancelChemicalReaction after the erased reactants were put back (at new addresses). Copies in ParticlesBackup
// had pointers from the moment of their erase - one-sided (RemoveParticle had cut the partners' links) or pointing to a partner erased in the same
// reaction (freed memory). Now every particle whose links were changed by erasing the reactants gets all its links (Prev, Next, PairedNucleotidePtr,
// LinkedParticlesPointersList - with the same order and null entries) as they were before the reaction, with addresses of restored reactants translated.
void CellEngineChemicalReactionsInBasicSimulationSpace::RestoreLinksOfParticlesAfterCancelledReaction(const vector<Particle>& ParticlesBackup)
{
    try
    {
        if (ParticlesBackup.empty() == false)
        {
            const vector<pair<Particle*, Particle*>> AddressesNowOfErasedParticles = GetAddressesNowOfParticlesErasedInCancelledReaction(ParticlesBackup);

            for (const auto& Links : LinksOfParticlesBeforeReaction)
                if (Particle* ParticleNowPointer = GetAddressNowOfParticleOfCancelledReaction(AddressesNowOfErasedParticles, Links.AddressBeforeReaction); ParticleNowPointer != nullptr)
                    SetLinksOfParticleAsBeforeCancelledReaction(*ParticleNowPointer, Links, AddressesNowOfErasedParticles);
        }

        LinksOfParticlesBeforeReaction.clear();
    }
    CATCH("restoring links of particles after cancelled reaction")
}

// [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5): for every reactant erased in the cancelled reaction - its address before the reaction and its address now
// (nullptr when it was not put back; then no link may point to it any more)
vector<pair<Particle*, Particle*>> CellEngineChemicalReactionsInBasicSimulationSpace::GetAddressesNowOfParticlesErasedInCancelledReaction(const vector<Particle>& ParticlesBackup)
{
    vector<pair<Particle*, Particle*>> AddressesNowOfErasedParticles;

    for (const auto& Links : LinksOfParticlesBeforeReaction)
        if (Links.ErasedInReaction == true)
        {
            const bool PutBack = ranges::any_of(ParticlesBackup, [&Links](const Particle& ParticleBackupObject){ return ParticleBackupObject.ParticleUniqueId == Links.ParticleUniqueId; });
            AddressesNowOfErasedParticles.emplace_back(Links.AddressBeforeReaction, PutBack == true ? &GetParticleFromUniqueId(Links.ParticleUniqueId) : nullptr);
        }

    return AddressesNowOfErasedParticles;
}

// [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5): address of a particle now - the address of a restored reactant changed, every other address is the same as before the reaction
Particle* CellEngineChemicalReactionsInBasicSimulationSpace::GetAddressNowOfParticleOfCancelledReaction(const vector<pair<Particle*, Particle*>>& AddressesNowOfErasedParticles, Particle* AddressBeforeReaction)
{
    for (const auto& [AddressBefore, AddressAfter] : AddressesNowOfErasedParticles)
        if (AddressBeforeReaction == AddressBefore)
            return AddressAfter;

    return AddressBeforeReaction;
}

// [VOXEL THREADS 2026-12] FIX (ERROR 4 OF 5): all links of one particle (Prev, Next, PairedNucleotidePtr and the whole list of linked particles - with the same order
// and null entries) are set as they were before the reaction, with the addresses of restored reactants translated
void CellEngineChemicalReactionsInBasicSimulationSpace::SetLinksOfParticleAsBeforeCancelledReaction(Particle& ParticleObject, const LinksOfParticleBeforeReaction& Links, const vector<pair<Particle*, Particle*>>& AddressesNowOfErasedParticles)
{
    ParticleObject.Prev = GetAddressNowOfParticleOfCancelledReaction(AddressesNowOfErasedParticles, Links.Prev);
    ParticleObject.Next = GetAddressNowOfParticleOfCancelledReaction(AddressesNowOfErasedParticles, Links.Next);
    ParticleObject.PairedNucleotidePtr = GetAddressNowOfParticleOfCancelledReaction(AddressesNowOfErasedParticles, Links.PairedNucleotidePtr);

    ParticleObject.LinkedParticlesPointersList.resize(Links.LinkedParticlesPointersList.size());
    ranges::transform(Links.LinkedParticlesPointersList, ParticleObject.LinkedParticlesPointersList.begin(), [&AddressesNowOfErasedParticles](Particle* AddressBeforeReaction){ return GetAddressNowOfParticleOfCancelledReaction(AddressesNowOfErasedParticles, AddressBeforeReaction); });
}
