
#ifndef CELL_ENGINE_CHEMICAL_REACTIONS_MANAGER_H
#define CELL_ENGINE_CHEMICAL_REACTIONS_MANAGER_H

#include <ranges>

#include "CellEngineChemicalReaction.h"
#include "CellEngineRandomDeviceEngine.h"
#include "CellEngineParticlesKindsManager.h"

class ChemicalReactionsManager : virtual public CellEngineRandomDeviceEngine
{
public:
    UnsignedInt MaxNumberOfReactants{};
public:
    std::vector<ChemicalReaction> ChemicalReactions;
    MainMapType<UnsignedInt, UnsignedInt> ChemicalReactionsPosFromId;
    MainMapType<std::string, UnsignedInt> ChemicalReactionsPosFromIdStr;
    MainMultiMapType<std::string, UnsignedInt> ChemicalReactionsPosFromString;
public:
    void ClearAllChemicalReactions()
    {
        ChemicalReactions.clear();
        ChemicalReactionsPosFromId.clear();
        ChemicalReactionsPosFromIdStr.clear();
        ChemicalReactionsPosFromString.clear();
    }
public:
    void AddChemicalReaction(const ChemicalReaction& ReactionParam)
    {
        ChemicalReactions.emplace_back(ReactionParam);
        ChemicalReactionsPosFromId.insert(std::make_pair(ReactionParam.ChemicalReactionIdNum, ChemicalReactions.size() - 1));
        ChemicalReactionsPosFromIdStr.insert(std::make_pair(ReactionParam.ChemicalReactionIdStr, ChemicalReactions.size() - 1));
        ChemicalReactionsPosFromString.insert(std::make_pair(ReactionParam.ReactantsStr, ChemicalReactions.size() - 1));
    }
public:
    ChemicalReaction& GetReactionFromNumId(const UnsignedInt ReactionId)
    {
        return ChemicalReactions[ChemicalReactionsPosFromId.find(ReactionId)->second];
    }
private:
    void ReverseReactantsAndProductsBecauseOfFormerError()
    {
        for (auto& ChemicalReactionObject : ChemicalReactions)
        {
            for (auto& ReactantObject : ChemicalReactionObject.Reactants)
                if (ParticlesKindsManagerObject.GetParticleKind(ReactantObject.ParticleKindId).IdStr.substr(0, 10) == JCVISYN3APredStr)
                {
                    ReactantObject.ToRemoveInReaction = false;
                    ChemicalReactionObject.Products.emplace_back(ReactantObject);
                }

            erase_if(ChemicalReactionObject.Reactants, [](auto& R){ return ParticlesKindsManagerObject.GetParticleKind(R.ParticleKindId).IdStr.substr(0, 10) == JCVISYN3APredStr; });

            swap(ChemicalReactionObject.Products, ChemicalReactionObject.Reactants);

            if (ChemicalReactionObject.ChemicalReactionIdNum == 10028)
                std::erase_if(ChemicalReactionObject.Reactants, [](const auto& R) { return R.ParticleKindId == 100042; });
        }
    }
private:
    void SortReactantsAndProductsForEveryChemicalReaction()
    {
        for (auto& ReactionObject : ChemicalReactions)
        {
            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
                std::ranges::sort(ReactionObject.Products, [](const ParticleKindForChemicalReaction &PK1, const ParticleKindForChemicalReaction &PK2){ return ParticlesKindsManagerObject.GetParticleKind(PK1.ParticleKindId).ListOfVoxels.size() > ParticlesKindsManagerObject.GetParticleKind(PK2.ParticleKindId).ListOfVoxels.size(); });
            else
            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
                std::ranges::sort(ReactionObject.Products, [](const ParticleKindForChemicalReaction &PK1, const ParticleKindForChemicalReaction &PK2){ return ParticlesKindsManagerObject.GetParticleKind(PK1.ParticleKindId).ListOfAtoms.size() > ParticlesKindsManagerObject.GetParticleKind(PK2.ParticleKindId).ListOfAtoms.size(); });

            ReactionObject.ReactantsStr = GetStringOfSortedParticlesDataNames(ReactionObject.Reactants);
        }
    }
public:
    void PreprocessAllChemicalReactions(const bool ReverseReactantsAndProductsBecauseOfFormerErrorBool)
    {
        if (ReverseReactantsAndProductsBecauseOfFormerErrorBool == true)
            ReverseReactantsAndProductsBecauseOfFormerError();

        SortReactantsAndProductsForEveryChemicalReaction();

        MaxNumberOfReactants = std::ranges::max_element(ChemicalReactions, [](const ChemicalReaction& R1, const ChemicalReaction& R2){ return R1.Reactants.size() < R2.Reactants.size(); })->Reactants.size();
    }
public:
    static std::string GetStringOfSortedParticlesDataNames(const std::vector<ParticleKindForChemicalReaction>& ReactionArguments)
    {
        std::string KeyStringOfReaction;

        try
        {
            auto LocalReactionArguments(ReactionArguments);

            std::ranges::sort(LocalReactionArguments, [](const ParticleKindForChemicalReaction& P1, const ParticleKindForChemicalReaction& P2){ return ParticlesKindsManagerObject.GetParticleKind(P1.ParticleKindId).IdStr < ParticlesKindsManagerObject.GetParticleKind(P2.ParticleKindId).IdStr; } );

            for (const auto& LocalReactant : LocalReactionArguments)
                KeyStringOfReaction += ParticlesKindsManagerObject.GetParticleKind(LocalReactant.ParticleKindId).IdStr + "+";
        }
        CATCH("getting string of sorted particles data names")

        return KeyStringOfReaction;
    }
public:
    void PrintChemicalReactions() const
    {
        LoggersManagerObject.Log(STREAM("Number of chemical reactions = " << ChemicalReactions.size()));

        LoggersManagerObject.Log(STREAM("Maximal number of reactants = " << MaxNumberOfReactants));

        for (const auto& ChemicalReactionObject : ChemicalReactions)
            LoggersManagerObject.Log(STREAM("ReactionId = " << ChemicalReactionObject.ChemicalReactionIdNum << " ReactantsStr = |" << ChemicalReactionObject.ReactantsStr << "| ReactionIdStr = " << ChemicalReactionObject.ChemicalReactionIdStr << " Reactants Size " << ChemicalReactionObject.Reactants.size() << " Products Size " << ChemicalReactionObject.Products.size()));
    }
};

inline ChemicalReactionsManager ChemicalReactionsManagerObject;

#endif
