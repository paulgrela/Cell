
#ifndef CELL_ENGINE_REACTION_H
#define CELL_ENGINE_REACTION_H

#include <string>
#include <vector>

#include <functional>

#include "CellEngineTypes.h"
#include "CellEngineUseful.h"

class ParticleKind;

class CellEngineChemicalReactionsInSimulationSpace;

class ParticleKindForChemicalReaction
{
    using SpecialCompareFunctionType = std::function<bool (UnsignedInt)>;
public:
    UniqueIdUInt32Type ParticleKindId{};
    UnsignedInt Counter{};
    bool ToRemoveInReaction{};
    std::vector<UniqueIdUInt32Type> LinkedParticleTypes;
public:
    std::string SequenceStr;
    std::vector<ChainIdUInt16Type> Sequence;
public:
    SpecialCompareFunctionType SpecialCompareFunction = nullptr;
public:
    ParticleKindForChemicalReaction(const UniqueIdUInt32Type ParticleKindIdParam, const UnsignedInt CounterParam, std::string SequenceStrParam, const bool ToRemoveInReactionParam) : ParticleKindId(ParticleKindIdParam), Counter(CounterParam), SequenceStr(std::move(SequenceStrParam)), ToRemoveInReaction(ToRemoveInReactionParam)
    {
        Sequence = CellEngineUseful::ConvertStringSequenceToChainIdSequence(SequenceStr);
    }
    ParticleKindForChemicalReaction(const UniqueIdUInt32Type ParticleKindIdParam, const UnsignedInt CounterParam, std::string SequenceStrParam, const bool ToRemoveInReactionParam, std::vector<UniqueIdUInt32Type> LinkedParticlesTypesParam) : ParticleKindForChemicalReaction(ParticleKindIdParam, CounterParam, std::move(SequenceStrParam), ToRemoveInReactionParam)
    {
        LinkedParticleTypes = std::move(LinkedParticlesTypesParam);
    }
    ParticleKindForChemicalReaction(const UniqueIdUInt32Type ParticleKindIdParam, const UnsignedInt CounterParam, std::string SequenceStrParam, const bool ToRemoveInReactionParam, SpecialCompareFunctionType SpecialCompareFunctionParam) : ParticleKindForChemicalReaction(ParticleKindIdParam, CounterParam, std::move(SequenceStrParam), ToRemoveInReactionParam)
    {
        SpecialCompareFunction = std::move(SpecialCompareFunctionParam);
    }
    ParticleKindForChemicalReaction(const UniqueIdUInt32Type ParticleKindIdParam, const UnsignedInt CounterParam, std::string SequenceStrParam, const bool ToRemoveInReactionParam, const std::vector<UniqueIdUInt32Type>& LinkedParticlesTypesParam, SpecialCompareFunctionType SpecialCompareFunctionParam) : ParticleKindForChemicalReaction(ParticleKindIdParam, CounterParam, std::move(SequenceStrParam), ToRemoveInReactionParam, LinkedParticlesTypesParam)
    {
        SpecialCompareFunction = std::move(SpecialCompareFunctionParam);
    }
    ParticleKindForChemicalReaction() = default;
};

class ChemicalReaction
{
    using SpecialReactionFunctionType = std::function<bool (CellEngineChemicalReactionsInSimulationSpace*, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>&, const std::vector<std::pair<UniqueIdUInt64Type, UnsignedInt>>&, const ChemicalReaction&)>;
public:
    UnsignedInt ChemicalReactionIdNum{};
    std::string ChemicalReactionIdStr;
    std::string ChemicalReactionName;
public:
    std::string ReactantsStr;
public:
    std::uint32_t Duration{};
public:
    bool Reversible{};
    std::string UpperFluxBound;
    std::string LowerFluxBound;
public:
    // [DIMENSIONALITY 2026-12] NEW - the propensity of an association is k/(N_A * V) in solution but k/(N_A * SURFACE AREA) on a membrane
    // and k/(N_A * LENGTH) along DNA, so a rate means nothing without the dimension it belongs to. The field is filled when the reaction is
    // read from the file, from the compartments of its species, and it is read by the voxel simulation space only.
    enum class DimensionsOfChemicalReaction : std::uint8_t
    {
        ThreeDimensionalInCytoplasm = 0,
        TwoDimensionalOnMembrane = 1,
        OneDimensionalOnDNA = 2
    };
    DimensionsOfChemicalReaction DimensionOfReaction{ DimensionsOfChemicalReaction::ThreeDimensionalInCytoplasm };
    // true when the species of the reaction stand on both sides of the membrane, so the reaction moves something across it
    bool IsTransportThroughMembrane{};

    UnsignedInt AdditionalParameter1 = 0;
    UnsignedInt AdditionalParameter2 = 0;
public:
    SpecialReactionFunctionType SpecialReactionFunction;
public:
    std::vector<ParticleKindForChemicalReaction> Reactants;
    std::vector<ParticleKindForChemicalReaction> Products;
public:
    std::string Comment;
public:
    ChemicalReaction() = default;
public:
    ChemicalReaction(const UnsignedInt IdNumParam, std::string ReactionNameParam, std::string ReactantsStrParam, std::vector<ParticleKindForChemicalReaction> ReactantsParam, std::vector<ParticleKindForChemicalReaction> ProductsParam, SpecialReactionFunctionType SpecialReactionFunctionParam, std::string CommentParam = "") : ChemicalReactionIdNum(IdNumParam), ChemicalReactionName(std::move(ReactionNameParam)), ReactantsStr(std::move(ReactantsStrParam)), Reactants(std::move(ReactantsParam)), Products(std::move(ProductsParam)), SpecialReactionFunction(std::move(SpecialReactionFunctionParam)), Comment(std::move(CommentParam))
    {
    }
    ChemicalReaction(const UnsignedInt IdNumParam, std::string ReactionNameParam, std::string ReactantsStrParam, UnsignedInt AdditionalParameterParam1, UnsignedInt AdditionalParameterParam2, std::vector<ParticleKindForChemicalReaction> ReactantsParam, std::vector<ParticleKindForChemicalReaction> ProductsParam, SpecialReactionFunctionType SpecialReactionFunctionParam, std::string CommentParam = "") : ChemicalReactionIdNum(IdNumParam), ChemicalReactionName(std::move(ReactionNameParam)), ReactantsStr(std::move(ReactantsStrParam)), Reactants(std::move(ReactantsParam)), Products(std::move(ProductsParam)), AdditionalParameter1(AdditionalParameterParam1), AdditionalParameter2(AdditionalParameterParam2), SpecialReactionFunction(std::move(SpecialReactionFunctionParam)), Comment(std::move(CommentParam))
    {
    }
};

#endif
