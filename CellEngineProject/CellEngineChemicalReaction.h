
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
    // [AD 4 2026-12] A SECOND SIGNATURE WHICH MUST STAND BEFORE THE FIRST ONE ON THE SAME STRAND.
    //
    // What it is for: a promoter is not one box of six letters but TWO of them - the box at minus ten, where the two strands are pulled apart,
    // and the box at minus thirty five, which the polymerase holds on to first. Six letters alone stand somewhere in a genome of this size by
    // pure chance about two hundred and sixty five times, so one box can never say "this is a promoter". The two boxes together, at the
    // distance which separates them, are as good as unique.
    //
    // How it is written: SecondSequenceStr holds the letters of the earlier box (IUPAC codes are allowed, so N stands for any letter), and
    // NumberOfLettersFromStartOfSecondSequenceToStartOfFirst says how many letters lie between the beginning of that earlier box and the
    // beginning of the first one. The distance between the two boxes of a real promoter is not fixed to the letter, so the test is allowed to
    // look that many letters nearer and that many further, which NumberOfLettersTheDistanceMayDifferBy sets.
    std::string SecondSequenceStr;
    std::vector<ChainIdUInt16Type> SecondSequence;
    UnsignedInt NumberOfLettersFromStartOfSecondSequenceToStartOfFirst{};
    UnsignedInt NumberOfLettersTheDistanceMayDifferBy{};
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
    // [AD 4 2026-12] the reactant with TWO signatures: the second one stands this many letters before the first, give or take
    ParticleKindForChemicalReaction(const UniqueIdUInt32Type ParticleKindIdParam, const UnsignedInt CounterParam, std::string SequenceStrParam, const bool ToRemoveInReactionParam, std::string SecondSequenceStrParam, const UnsignedInt NumberOfLettersFromStartOfSecondSequenceToStartOfFirstParam, const UnsignedInt NumberOfLettersTheDistanceMayDifferByParam, SpecialCompareFunctionType SpecialCompareFunctionParam) : ParticleKindForChemicalReaction(ParticleKindIdParam, CounterParam, std::move(SequenceStrParam), ToRemoveInReactionParam)
    {
        SecondSequenceStr = std::move(SecondSequenceStrParam);
        SecondSequence = CellEngineUseful::ConvertStringSequenceToChainIdSequence(SecondSequenceStr);
        NumberOfLettersFromStartOfSecondSequenceToStartOfFirst = NumberOfLettersFromStartOfSecondSequenceToStartOfFirstParam;
        NumberOfLettersTheDistanceMayDifferBy = NumberOfLettersTheDistanceMayDifferByParam;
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
