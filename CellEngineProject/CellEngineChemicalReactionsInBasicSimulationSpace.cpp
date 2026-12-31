
#include "CellEngineChemicalReaction.h"
#include "CellEngineChemicalReactionsInBasicSimulationSpace.h"

using namespace std;

// [PROTEIN CREATED AT START OF TRANSLATION 2026-12] NEW - the empty answer. Every space which cannot or need not create a particle of its own
// keeps this one, and nothing happens. Only the voxel space answers it with real work.
UniqueIdUInt64Type CellEngineChemicalReactionsInBasicSimulationSpace::AddNewSingleParticleOfChosenKindAtChosenCenterInSimulationSpace(const UniqueIdUInt32Type ParticleKindIdOfNewParticle, const vector3_Real32& CenterOfNewParticle)
{
    return 0;
}

bool CellEngineChemicalReactionsInBasicSimulationSpace::CompareFitnessOfParticle(const ParticleKindForChemicalReaction& ParticleKindForReactionObject, Particle& ParticleObjectForReaction)
{
    // [LINKS BY UNIQUE NUMBER 2026-12] CHANGED - the kinds of the linked particles are read through their UNIQUE NUMBERS and not through the
    // addresses kept beside them.
    //
    // This test is made for EVERY particle which could take part in a reaction whose ingredient asks for links, which is the reaction that
    // continues a transcription and the reaction that continues a translation. It used to read ParticleKindId THROUGH THE ADDRESS of each
    // linked particle. An address stops being true as soon as the particle it points at is moved between the blocks of the threads or is
    // removed by a reaction, and reading a kind through such an address is what stopped the program as soon as these reactions really began
    // to be matched. A particle whose link cannot be found by its unique number simply does not fit the ingredient, which is the truth: the
    // particle it was linked to is not there any more.
    if (ParticleKindForReactionObject.LinkedParticleTypes.empty() == true)
        return ParticleObjectForReaction.GetNumberOfLinkedParticles() == 0;

    COUNT_FOR_DIAGNOSIS(NumberOfTimesFitnessWithLinksWasTested++;)
    if (ParticleObjectForReaction.GetNumberOfLinkedParticles() != ParticleKindForReactionObject.LinkedParticleTypes.size())
    {
        COUNT_FOR_DIAGNOSIS(NumberOfTimesFitnessRefusedBecauseOfTheNumberOfLinks++;)
        return false;
    }

    for (UnsignedInt PositionOfLink = 0; PositionOfLink < ParticleKindForReactionObject.LinkedParticleTypes.size(); PositionOfLink++)
    {
        // [THE KIND OF A LINK IS WRITTEN DOWN WITH IT 2026-12] CHANGED - the kind of the linked particle is READ OUT OF THE LINK ITSELF and the
        // particle is not looked for at all.
        //
        // Before this, the particle was searched for by its unique number so that its kind could be read. Inside a worker thread that search
        // covers only the particles of that thread's own piece of space, and a link very often leads to a particle kept elsewhere, so the search
        // failed and a perfectly good ingredient was refused. Measured in a focused test: of 599 tests, 593 were refused ONLY because the linked
        // particle could not be found, and NOT ONE because of its kind. That is what stopped every transcription from growing, and it was a
        // fault of my own making.
        //
        // The kind of a particle never changes while it exists, so the kind written down when the link was made is always the true one. The
        // unique number is still what is used wherever the particle itself has to be reached.
        if (ParticleObjectForReaction.GetUniqueIdOfLinkedParticle(PositionOfLink) == 0)
        {
            COUNT_FOR_DIAGNOSIS(NumberOfTimesFitnessRefusedBecauseALinkedParticleWasNotFound++;)
            return false;
        }

        if (ParticleObjectForReaction.GetKindOfLinkedParticle(PositionOfLink) != ParticleKindForReactionObject.LinkedParticleTypes[PositionOfLink])
        {
            COUNT_FOR_DIAGNOSIS(NumberOfTimesFitnessRefusedBecauseOfTheKindOfALinkedParticle++;)
            return false;
        }
    }

    COUNT_FOR_DIAGNOSIS(NumberOfTimesFitnessWithLinksSaidYes++;)
    return true;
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

            // [LINKS BY UNIQUE NUMBER 2026-12] CHANGED - the partners of the links are reached by their UNIQUE NUMBERS and not by the
            // addresses kept beside them. Before, the particle was read THROUGH the address, which stops the program when the partner has
            // been moved between the blocks of the threads or removed by an earlier reaction. A partner which cannot be found by its number
            // is not there any more and so has no links to save.
            for (UnsignedInt PositionOfLink = 0; PositionOfLink < ParticleObjectToBeErased.GetNumberOfLinkedParticles(); PositionOfLink++)
                if (const UniqueIdUInt64Type UniqueIdOfPartner = ParticleObjectToBeErased.GetUniqueIdOfLinkedParticle(PositionOfLink); UniqueIdOfPartner != 0)
                    if (Particle* const PartnerPointer = FindParticleFromUniqueId(UniqueIdOfPartner); PartnerPointer != nullptr)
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

    // [LINKS BY UNIQUE NUMBER 2026-12] ADDED - the list of unique numbers is put back in step with the list of addresses which has just been
    // restored. Without this the two lists would disagree after every cancelled reaction: the addresses would say that the particle has two
    // links and the unique numbers would say something else, and everything which now reads the links by their numbers would read the wrong
    // thing.
    ParticleObject.LinkedParticlesUniqueIdsList.resize(ParticleObject.LinkedParticlesPointersList.size());
    ranges::transform(ParticleObject.LinkedParticlesPointersList, ParticleObject.LinkedParticlesUniqueIdsList.begin(), [](const Particle* const PointerToLinkedParticle){ return PointerToLinkedParticle != nullptr ? PointerToLinkedParticle->ParticleUniqueId : UniqueIdUInt64Type{ 0 }; });

    ParticleObject.LinkedParticlesKindsList.resize(ParticleObject.LinkedParticlesPointersList.size());
    ranges::transform(ParticleObject.LinkedParticlesPointersList, ParticleObject.LinkedParticlesKindsList.begin(), [](const Particle* const PointerToLinkedParticle){ return PointerToLinkedParticle != nullptr ? PointerToLinkedParticle->ParticleKindId : UniqueIdUInt32Type{ 0 }; });
}
