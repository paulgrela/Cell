

#include <cmath>

#include "DateTimeUtils.h"

#include "CellEngineConstants.h"
#include "CellEngineDataFile.h"
#include "CellEngineParticlesKindsManager.h"
#include "CellEngineRealRandomParticlesInVoxelSpaceGenerator.h"
#include "CellEngineParticlesPhysicalSizesInVoxelSpace.h"

#ifdef USING_MODULES
import CellEngineColors;
#else
#include "CellEngineColors.h"
#endif

using namespace std;

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::UpdateSequence(ParticlesTypes ParticleTypeParam) const
{
    try
    {
        FOR_EACH_PARTICLE_IN_SECTORS_XYZ
            if (ParticleObject.second.ParticleKindId != 0)
            {
                auto ParticleKindObject = ParticlesKindsManagerObject.GetParticleKind(ParticleObject.second.ParticleKindId);
                if (ParticleKindObject.ParticleKindSpecialDataSector.empty() == false)
                    for (const auto& ParticleKindSpecialDataObject : ParticleKindObject.ParticleKindSpecialDataSector)
                        if (auto GeneIter = ParticlesKindsManagerObject.Genes.find(ParticleKindSpecialDataObject.GeneId); GeneIter != ParticlesKindsManagerObject.Genes.end())
                            ParticleObject.second.SequenceStr = GeneIter->second.Sequence;
                        else
                            ParticleObject.second.SequenceStr = "";
            }
    }
    CATCH("updating sequence")
}

UnsignedInt CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetNumberOfRealParticlesOfKind(const ParticlesTypes ParticleTypeParam) const
{
    UnsignedInt ParticlesCounter = 0;

    try
    {
        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
            if (ParticleObject.second.ParticleKindId != 0)
            {
                auto ParticleKindObject = ParticlesKindsManagerObject.GetParticleKind(ParticleObject.second.ParticleKindId);
                if (ParticleKindObject.ParticleKindSpecialDataSector.empty() == false)
                    for (const auto& ParticleKindSpecialDataObject : ParticleKindObject.ParticleKindSpecialDataSector)
                        if (ParticleKindSpecialDataObject.ParticleType == ParticleTypeParam)
                            ParticlesCounter++;
            }
    }
    CATCH("getting number of particles of type")

    return ParticlesCounter;
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::ShowParticlesKindsData(const ParticlesTypes ParticleTypeParam)
{
    try
    {
        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            if (ParticleKindObject.second.ParticleKindSpecialDataSector.empty() == false)
                for (const auto& ParticleKindSpecialDataObject: ParticleKindObject.second.ParticleKindSpecialDataSector)
                    if (ParticleKindSpecialDataObject.ParticleType == ParticleTypeParam)
                        LoggersManagerObject.Log(STREAM("ParticleKind IdStr = " << ParticleKindObject.second.IdStr << " Formula = " << ParticleKindObject.second.Formula));
    }
    CATCH("show particles kinds data")
}

tuple<UnsignedInt, UnsignedInt> CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetNumberOfParticlesKind(const ParticlesTypes ParticleTypeParam, const bool AddToTotalNumberOfAllParticles)
{
    UnsignedInt ParticlesCounter = 0;
    UnsignedInt ParticlesKindsCounter = 0;

    try
    {
        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            if (ParticleKindObject.second.ParticleKindSpecialDataSector.empty() == false)
                for (const auto& ParticleKindSpecialDataObject: ParticleKindObject.second.ParticleKindSpecialDataSector)
                    if (ParticleKindSpecialDataObject.ParticleType == ParticleTypeParam)
                    {
                        if (AddToTotalNumberOfAllParticles == true)
                            TotalNumberOfAllParticles += ParticleKindSpecialDataObject.CounterAtStartOfSimulation;
                        ParticlesCounter += ParticleKindSpecialDataObject.CounterAtStartOfSimulation;
                        ParticlesKindsCounter++;
                    }
    }
    CATCH("getting number of particles kinds")

    return { ParticlesKindsCounter, ParticlesCounter };
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::PrintNumberOfParticlesForAllMainTypesOfParticles()
{
    try
    {
        LoggersManagerObject.Log(STREAM("Number Of Ribosomes = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::Ribosome, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::Ribosome, false))));
        LoggersManagerObject.Log(STREAM("Number Of RNAPolymerases = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::RNAPolymerase, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::RNAPolymerase, false))));
        LoggersManagerObject.Log(STREAM("Number Of DNAPolymerases = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::DNAPolymerase, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::DNAPolymerase, false))));

        LoggersManagerObject.Log(STREAM("Number Of Membrane Proteins = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::MembraneProtein, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::MembraneProtein, false))));
        LoggersManagerObject.Log(STREAM("Number Of Ribosomes Proteins = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::RibosomeProtein, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::RibosomeProtein, false))));
        LoggersManagerObject.Log(STREAM("Number Of RNA Polymerase Proteins = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::RNAPolymeraseProtein, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::RNAPolymeraseProtein, false))));
        LoggersManagerObject.Log(STREAM("Number Of Polymerase Proteins = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::PolymeraseProtein, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::PolymeraseProtein, false))));
        LoggersManagerObject.Log(STREAM("Number Of Proteins Frac = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::ProteinFrac, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::ProteinFrac, false))));
        LoggersManagerObject.Log(STREAM("Number Of Other Proteins = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::OtherProtein, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::OtherProtein, false))));

        LoggersManagerObject.Log(STREAM("Number Of TRNA_uncharged = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::tRNA_uncharged, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::tRNA_uncharged, false))));
        LoggersManagerObject.Log(STREAM("Number Of TRNA_charged = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::tRNA_charged, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::tRNA_charged, false))));
        LoggersManagerObject.Log(STREAM("Number Of MRNA = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::mRNA, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::mRNA, false))));
        LoggersManagerObject.Log(STREAM("Number Of RRNA = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::rRNA, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::rRNA, false))));

        LoggersManagerObject.Log(STREAM("Number Of Basic = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::Basic, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::Basic, false))));
        LoggersManagerObject.Log(STREAM("Number Of Lipids = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::Lipid, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::Lipid, false))));
        LoggersManagerObject.Log(STREAM("Number Of Other = " << get<0>(GetNumberOfParticlesKind(ParticlesTypes::Other, true)) << " Total Number = " << get<1>(GetNumberOfParticlesKind(ParticlesTypes::Other, false))));

        PrintInformationAboutRibosomesProteins();

        LoggersManagerObject.Log(STREAM("Total Number Of All Particles At Start = " << TotalNumberOfAllParticles));
        LoggersManagerObject.Log(STREAM("Particles.size() = " << Particles.size()));

        UnsignedInt OldParticlesKindsCounter = 0;
        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            if (ParticleKindObject.second.ParticleKindId < StartParticleKindId)
                OldParticlesKindsCounter++;
        LoggersManagerObject.Log(STREAM("Old Particles Kinds Counter = " << OldParticlesKindsCounter));

        UniqueIdUInt64Type OldParticlesCounter = 0;
        set<UniqueIdUInt64Type> TestSet;
        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
        {
            if (ParticleObject.second.ParticleKindId < StartParticleKindId)
            {
                TestSet.insert(ParticleObject.second.ParticleKindId);
                OldParticlesCounter++;
            }
        }
        LoggersManagerObject.Log(STREAM("Old Particles Counter = " << OldParticlesCounter));

        for (const auto& TestSetElementObject : TestSet)
            LoggersManagerObject.Log(STREAM("Test set element id = " << TestSetElementObject));

        UnsignedInt CountMultiParticleKind = 0;
        for (auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            if (ParticleKindObject.second.ParticleKindSpecialDataSector.size() > 1)
                if (ParticleKindObject.second.ParticleKindSpecialDataSector[0].ParticleType == ParticlesTypes::Basic && ParticleKindObject.second.ParticleKindSpecialDataSector[1].ParticleType != ParticlesTypes::Basic)
                {
                    CountMultiParticleKind++;
                    ParticleKindObject.second.ParticleKindSpecialDataSector.erase(ParticleKindObject.second.ParticleKindSpecialDataSector.begin());
                }

        LoggersManagerObject.Log(STREAM("CountMultiParticleKind = " << CountMultiParticleKind));

        LoggersManagerObject.Log(STREAM("Number Of Ribosomes P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::Ribosome)));
        LoggersManagerObject.Log(STREAM("Number Of RNAPolymerases P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::RNAPolymerase)));
        LoggersManagerObject.Log(STREAM("Number Of DNAPolymerases P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::DNAPolymerase)));

        LoggersManagerObject.Log(STREAM("Number Of Membrane Proteins P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::MembraneProtein)));
        LoggersManagerObject.Log(STREAM("Number Of Ribosomes Proteins P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::RibosomeProtein)));
        LoggersManagerObject.Log(STREAM("Number Of RNA Polymerase Proteins P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::RNAPolymeraseProtein)));
        LoggersManagerObject.Log(STREAM("Number Of Polymerase Proteins P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::PolymeraseProtein)));
        LoggersManagerObject.Log(STREAM("Number Of Proteins Frac P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::ProteinFrac)));
        LoggersManagerObject.Log(STREAM("Number Of Other Proteins P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::OtherProtein)));

        LoggersManagerObject.Log(STREAM("Number Of TRNA_uncharged P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::tRNA_uncharged)));
        LoggersManagerObject.Log(STREAM("Number Of TRNA_charged P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::tRNA_charged)));
        LoggersManagerObject.Log(STREAM("Number Of MRNA P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::mRNA)));
        LoggersManagerObject.Log(STREAM("Number Of RRNA P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::rRNA)));

        LoggersManagerObject.Log(STREAM("Number Of Basic P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::Basic)));
        LoggersManagerObject.Log(STREAM("Number Of Lipids P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::Lipid)));
        LoggersManagerObject.Log(STREAM("Number Of Other P = " << GetNumberOfRealParticlesOfKind(ParticlesTypes::Other)));
    }
    CATCH("printing number of particles for all main types of particles")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::PrintInformationAboutRibosomesProteins()
{
    try
    {
        double Average30SLength = 0;
        for (const auto& GeneId : ParticlesKindsManagerObject.Ribosomes30SProteinsList)
            Average30SLength += (double) ParticlesKindsManagerObject.Genes[GeneId].Sequence.length();
        Average30SLength /= (double)ParticlesKindsManagerObject.Ribosomes30SProteinsList.size();

        double Average50SLength = 0;
        for (const auto& GeneId : ParticlesKindsManagerObject.Ribosomes50SProteinsList)
            Average50SLength += (double) ParticlesKindsManagerObject.Genes[GeneId].Sequence.length();
        Average50SLength /= (double)ParticlesKindsManagerObject.Ribosomes50SProteinsList.size();

        LoggersManagerObject.Log(STREAM("Number of 30S proteins = " << ParticlesKindsManagerObject.Ribosomes30SProteinsList.size() << " AVERAGE SIZE = " << (UnsignedInt)Average30SLength << " " << static_cast<UnsignedInt>(pow(Average30SLength, (1.0 / 3.0)))));
        LoggersManagerObject.Log(STREAM("Number of 50S proteins = " << ParticlesKindsManagerObject.Ribosomes50SProteinsList.size() << " AVERAGE SIZE = " << (UnsignedInt)Average50SLength << " " << static_cast<UnsignedInt>(pow(Average50SLength, (1.0 / 3.0)))));
    }
    CATCH("printing information about ribosomes proteins")
}

tuple<UnsignedInt, UnsignedInt, UnsignedInt> CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetRandomPositionInsideSphere(const UnsignedInt Radius, const UnsignedInt RadiusSize)
{
    try
    {
        const UnsignedInt PosXStart = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension / 2;
        const UnsignedInt PosYStart = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension / 2;
        const UnsignedInt PosZStart = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension / 2;

        uniform_int_distribution<SignedInt> UniformDistributionObjectMoveParticleDirection_int64t(0, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

        UnsignedInt TryFindNewRandomPositionCounter = 0;

        while (TryFindNewRandomPositionCounter < MaxNumberOfTriesToFindARandomPositionInCell)
        {
            TryFindNewRandomPositionCounter++;

            const SignedInt dx = static_cast<SignedInt>(Radius) - GetRandomValue<std::uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t);
            const SignedInt dy = static_cast<SignedInt>(Radius) - GetRandomValue<std::uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t);
            const SignedInt dz = static_cast<SignedInt>(Radius) - GetRandomValue<std::uniform_int_distribution, SignedInt>(UniformDistributionObjectMoveParticleDirection_int64t);

            if ((dx * dx + dy * dy + dz * dz >= (Radius - RadiusSize) * (Radius - RadiusSize)) && (dx * dx + dy * dy + dz * dz) <= (Radius * Radius))
                return { PosXStart + dx, PosYStart + dy, PosZStart + dz };
        }
    }
    CATCH("getting random position inside cell")

    return { 0, 0, 0 };
}

bool CellEngineRealRandomParticlesInVoxelSpaceGenerator::TryToGenerateRandomParticlesForType(const pair<const UniqueIdUInt32Type, ParticleKind>& ParticleKindObject, const UniqueIdUInt32Type ParticleKindId, const UnsignedInt Radius, const UnsignedInt RadiusSize, UnsignedInt& NumberOfErrors, const GeneIdUInt64Type GeneNumId, const string& GeneSequence, const UnsignedInt GeneSequenceLength)
{
    try
    {
        LoggersManagerObject.Log(STREAM("Gene Number = " << GeneNumId));

        UnsignedInt SizeX, SizeY, SizeZ;

        // [SIZES 2026-12] CHANGED - the size of a particle now comes from the mass of what the particle is, and not from a divisor of the
        // radius of the cell. See CellEngineParticlesPhysicalSizesInVoxelSpace.h for the rule and for the volume budget it produces. The
        // old formula is kept and is used when UsePhysicalSizesOfParticlesInVoxelSpace is switched off, so the two can be compared.
        if (CellEngineConfigDataObject.UsePhysicalSizesOfParticlesInVoxelSpace == true)
        {
            ParticlesTypes ParticleTypeOfGeneratedParticle = ParticlesTypes::Other;

            if (ParticleKindObject.second.ParticleKindSpecialDataSector.empty() == false)
                ParticleTypeOfGeneratedParticle = ParticleKindObject.second.ParticleKindSpecialDataSector[0].ParticleType;

            SizeX = SizeY = SizeZ = CellEngineParticlesPhysicalSizesInVoxelSpace::GetRadiusInVoxelsOfParticleOfType(ParticleTypeOfGeneratedParticle, GeneNumId != 0 ? GeneSequenceLength : 0, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
        }
        else
        if (GeneNumId != 0)
            SizeX = SizeY = SizeZ = static_cast<UnsignedInt>(pow((GeneSequenceLength / pow(CellEngineConfigDataObject.DivisionFactorForGeneratingPositionsOfParticles, 3.0)), (1.0 / 3.0)));
        else
            SizeX = SizeY = SizeZ = GeneSequenceLength;

        if (ParticleKindId == CellEngineConfigDataObject.RNAIdentifier)
            SizeY = SizeZ = 1;

        UnsignedInt PosX, PosY, PosZ;
        bool TryResult = false;

        UnsignedInt TryInsertNewParticleCounter = 0;

        while (TryInsertNewParticleCounter < MaxNumberOfTriesToInsertNewParticle && TryResult == false)
        {
            UniqueIdUInt64Type LastParticleUniqueId;
            tie(PosX, PosY, PosZ) = GetRandomPositionInsideSphere(Radius, RadiusSize);
            if (SizeX > 1)
                TryResult = GenerateParticleVoxelsWhenSelectedSpaceIsFree(LastParticleUniqueId = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ParticleKindId, 1, -1, 1, ParticleKindObject.second.ElectricCharge, GeneSequence, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor()))), PosX, PosY, PosZ, SizeX, SizeY, SizeZ, 0, 0, 0, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, &CellEngineParticlesVoxelsShapesGenerator::CheckFreeSpaceForEllipsoidSelectedSpace, &CellEngineParticlesVoxelsShapesGenerator::SetValueToVoxelsForEllipsoidSelectedSpace);
            else
                TryResult = GenerateParticleVoxelsWhenSelectedSpaceIsFree(LastParticleUniqueId = AddNewParticle(Particle(GetNewFreeParticleUniqueId(), ParticleKindId, 1, -1, 1, ParticleKindObject.second.ElectricCharge, GeneSequence, CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor()))), PosX, PosY, PosZ, SizeX, SizeY, SizeZ, 0, 0, 0, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, &CellEngineParticlesVoxelsShapesGenerator::CheckFreeSpaceInCuboidSelectedSpace, &CellEngineParticlesVoxelsShapesGenerator::SetValueToVoxelsForCuboidSelectedSpace);
            if (TryResult == false)
                RemoveParticle(LastParticleUniqueId, true, false, true);
            TryInsertNewParticleCounter++;
        }

        if (TryInsertNewParticleCounter == MaxNumberOfTriesToInsertNewParticle)
        {
            NumberOfErrors++;
            LoggersManagerObject.Log(STREAM("ERROR Tried insert too many times - Gene Length = " << GeneSequenceLength << " PosX = " << PosX << " PosY = " << PosY << " PosZ = " << PosZ << " Size " << SizeX << " " << SizeY << " " << SizeZ << endl));

            return false;
        }
        else
            LoggersManagerObject.Log(STREAM("Try Insert = " << TryInsertNewParticleCounter << " Gene Length = " << GeneSequenceLength << " PosX = " << PosX << " PosY = " << PosY << " PosZ = " << PosZ << " Size " << SizeX << " " << SizeY << " " << SizeZ << endl));
    }
    CATCH("trying to generate random particle for type")

    return true;
}

UnsignedInt GetSizeOfGeneratedParticle(const ParticlesTypes ParticlesTypesObject)
{
    switch (ParticlesTypesObject)
    {
        case ParticlesTypes::Ribosome : return static_cast<UnsignedInt>(CellEngineConfigDataObject.Radius1ForGenerationOfParticles / 20.0f);
        case ParticlesTypes::RNAPolymerase : return static_cast<UnsignedInt>(CellEngineConfigDataObject.Radius1ForGenerationOfParticles / 24.0f);
        case ParticlesTypes::DNAPolymerase : return static_cast<UnsignedInt>(CellEngineConfigDataObject.Radius1ForGenerationOfParticles / 24.0f);

        case ParticlesTypes::Basic : return 1;

        default : return 3;
    }
}

UniqueIdUInt32Type GetParticleKindIdForRNA(const UniqueIdUInt32Type ParticleKindId, const ParticlesTypes ParticleTypeParam, const bool ModifyRNAParticleKindId)
{
    if (ModifyRNAParticleKindId == true)
    {
        if (ParticleTypeParam == ParticlesTypes::mRNA || ParticleTypeParam == ParticlesTypes::rRNA || ParticleTypeParam == ParticlesTypes::tRNA_uncharged || ParticleTypeParam == ParticlesTypes::tRNA_charged)
            return CellEngineConfigDataObject.RNAIdentifier;
        else
            return ParticleKindId;
    }
    else
        return ParticleKindId;
}

// [COMPARTMENTS 2026-12] NEW - true when the kind of particle belongs to the compartment which is being filled. A kind with an empty
// compartment is treated as cytoplasmic, because that is what every kind added by hand in CellEngineIllinoisDataCreator is.
bool IsParticleKindOfCompartment(const ParticleKind& ParticleKindObject, const string& CompartmentOfParticles)
{
    if (ParticleKindObject.Compartment.empty() == true)
        return CompartmentOfParticles == "c";

    return ParticleKindObject.Compartment == CompartmentOfParticles;
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::InsertNewRandomParticlesForType(const ParticlesTypes ParticleTypeParam, const bool ModifyParticleKindIdForRNA, const UnsignedInt Radius, const UnsignedInt RadiusSize, const string& CompartmentOfParticles)
{
    try
    {
        UnsignedInt NumberOfGeneratedParticles = 0;
        UnsignedInt NumberOfErrors = 0;

        CellEngineUseful::SwitchOffLogs();

        const auto start_time = chrono::high_resolution_clock::now();

        for (const auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            if (ParticleKindObject.second.ParticleKindSpecialDataSector.empty() == false)
            // [COMPARTMENTS 2026-12] ADDED - the reactions file gives every species a compartment, c for the cytoplasm and e for the space
            // outside the cell. Until now the compartment was not read here, so all 86 extracellular species of Syn3A_updated.xml were
            // placed INSIDE the cell, where they do not belong. The caller now says which compartment it is filling, and the position of
            // the particle comes from a shell of the matching radius.
            if (IsParticleKindOfCompartment(ParticleKindObject.second, CompartmentOfParticles) == true)
                for (const auto& ParticleKindSpecialDataObject: ParticleKindObject.second.ParticleKindSpecialDataSector)
                    if (ParticleKindSpecialDataObject.ParticleType == ParticleTypeParam)
                        for (UnsignedInt ParticleCounter = 1; ParticleCounter <= ParticleKindSpecialDataObject.CounterAtStartOfSimulation; ParticleCounter++)
                        {
                            LoggersManagerObject.Log(STREAM("Particle Type = " << ParticlesKindsManagerObject.ConvertParticleTypeToString(ParticleKindSpecialDataObject.ParticleType) << " Counter = " << ParticleCounter));

                            const UniqueIdUInt32Type ParticleKindId = GetParticleKindIdForRNA(ParticleKindObject.second.ParticleKindId, ParticleKindSpecialDataObject.ParticleType, ModifyParticleKindIdForRNA);

                            bool Success = false;

                            const auto GeneIter = ParticlesKindsManagerObject.Genes.find(ParticleKindSpecialDataObject.GeneId);
                            if (GeneIter != ParticlesKindsManagerObject.Genes.end())
                                Success = TryToGenerateRandomParticlesForType(ParticleKindObject, ParticleKindId, Radius, RadiusSize, NumberOfErrors, GeneIter->second.NumId, GeneIter->second.Sequence, GeneIter->second.Sequence.length());
                            else
                                Success = TryToGenerateRandomParticlesForType(ParticleKindObject, ParticleKindId, Radius, RadiusSize, NumberOfErrors, 0, "NO GENE", GetSizeOfGeneratedParticle(ParticleKindSpecialDataObject.ParticleType));

                            if (Success == true)
                                NumberOfGeneratedParticles++;
                        }

        const auto stop_time = chrono::high_resolution_clock::now();

        CellEngineUseful::SwitchOnLogs();

        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, string("Execution of generating all " + ParticlesKindsManagerObject.ConvertParticleTypeToString(ParticleTypeParam) + " particles from file has taken time: ").c_str(), "executing printing duration_time")));

        LoggersManagerObject.Log(STREAM("NUMBER OF GENERATED AND ADDED PARTICLES = " << NumberOfGeneratedParticles));
        LoggersManagerObject.Log(STREAM("NUMBER OF ERRORS = " << NumberOfErrors));
    }
    CATCH("inserting new random particle for type")
}

// [COMPARTMENTS 2026-12] NEW (moved out of GenerateAllRealRandomParticles) - the 86 extracellular species of the reactions file are placed
// OUTSIDE the membrane, so the reactions of the compartment e have their substrates where they belong and a transport reaction has one side
// of the membrane on each side of it. The shell ends three quarters of the way from the membrane to the wall of the box: a particle is drawn
// around its centre, and a centre at the very wall would put its voxels outside the space, where the index of a voxel wraps round and writes
// over another particle.
void CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateExtracellularParticlesOutsideMembrane()
{
    try
    {
        const UnsignedInt Radius2 = CellEngineConfigDataObject.Radius2ForGenerationOfParticles;
        const UnsignedInt HalfOfTheEdgeOfTheBox = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension / 2;
        const UnsignedInt RadiusOfExtracellularSpace = Radius2 + (HalfOfTheEdgeOfTheBox > Radius2 ? (HalfOfTheEdgeOfTheBox - Radius2) * 3 / 4 : 1);
        const UnsignedInt SizeOfExtracellularSpace = RadiusOfExtracellularSpace > Radius2 ? RadiusOfExtracellularSpace - Radius2 : 1;

        LoggersManagerObject.Log(STREAM("GENERATING EXTRACELLULAR PARTICLES IN THE SHELL FROM RADIUS " << Radius2 << " TO RADIUS " << RadiusOfExtracellularSpace));

        for (const auto ParticleTypeOfExtracellularSpecies : { ParticlesTypes::Basic, ParticlesTypes::Other, ParticlesTypes::Lipid, ParticlesTypes::OtherProtein })
            InsertNewRandomParticlesForType(ParticleTypeOfExtracellularSpecies, false, RadiusOfExtracellularSpace, SizeOfExtracellularSpace, "e");
    }
    CATCH("generating extracellular particles outside membrane")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::GenerateAllRealRandomParticles()
{
    try
    {
        // [PHASES 2026-12] CHANGED - this used to clear the space unconditionally, which silently destroyed a chromosome generated before
        // it. ClearEverything behaves exactly as before and is still the default, so the old button acts as it always did.
        if (CellEngineConfigDataObject.TypeOfClearingOfSpaceBeforeGeneration == CellEngineConfigData::TypesOfClearingOfSpaceBeforeGeneration::ClearEverything)
            ClearVoxelSpaceAndParticles();
        else
        if (CellEngineConfigDataObject.TypeOfClearingOfSpaceBeforeGeneration == CellEngineConfigData::TypesOfClearingOfSpaceBeforeGeneration::KeepChromosomeAndClearTheRest)
            ClearAllParticlesExceptNucleicAcids();

        CellEngineUseful::SwitchOffLogs();

        const auto start_time = chrono::high_resolution_clock::now();

        const UnsignedInt Radius1 = CellEngineConfigDataObject.Radius1ForGenerationOfParticles;
        const UnsignedInt Radius1Size = CellEngineConfigDataObject.Radius1SizeForGenerationOfParticles;
        const UnsignedInt Radius2 = CellEngineConfigDataObject.Radius2ForGenerationOfParticles;
        const UnsignedInt Radius2Size = CellEngineConfigDataObject.Radius2SizeForGenerationOfParticles;

        InsertNewRandomParticlesForType(ParticlesTypes::Ribosome, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::RNAPolymerase, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::DNAPolymerase, false, Radius1, Radius1Size);

        InsertNewRandomParticlesForType(ParticlesTypes::MembraneProtein, false, Radius2, Radius2Size);
        InsertNewRandomParticlesForType(ParticlesTypes::RibosomeProtein, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::PolymeraseProtein, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::RNAPolymeraseProtein, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::ProteinFrac, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::OtherProtein, false, Radius1, Radius1Size);

        InsertNewRandomParticlesForType(ParticlesTypes::tRNA_uncharged, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::tRNA_charged, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::mRNA, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::rRNA, false, Radius1, Radius1Size);

        InsertNewRandomParticlesForType(ParticlesTypes::tRNA_uncharged, true, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::tRNA_charged, true, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::mRNA, true, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::rRNA, true, Radius1, Radius1Size);

        InsertNewRandomParticlesForType(ParticlesTypes::Basic, false, Radius1, Radius1Size);

        GenerateExtracellularParticlesOutsideMembrane();
        InsertNewRandomParticlesForType(ParticlesTypes::Lipid, false, Radius1, Radius1Size);
        InsertNewRandomParticlesForType(ParticlesTypes::Other, false, Radius1, Radius1Size);

        const auto stop_time = chrono::high_resolution_clock::now();

        CellEngineUseful::SwitchOnLogs();

        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, "Execution of generating all random particles from file has taken time: ", "executing printing duration_time")));

        PrintNumberOfParticlesForAllMainTypesOfParticles();
    }
    CATCH("generating all random particles")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::RemoveParticlesWithChosenParticleKindId(const UniqueIdUInt32Type ParticleKindId, const UnsignedInt NumberOfParticlesToBeRemoved)
{
    try
    {
        UnsignedInt ParticleUniqueIdCounter = 0;
        for (const auto& ParticleUniqueId : GetAllParticlesWithChosenParticleKindId(ParticleKindId))
        {
            if (ParticleUniqueIdCounter + 1 > NumberOfParticlesToBeRemoved)
                break;

            RemoveParticle(ParticleUniqueId, true, false, true);
            ParticleUniqueIdCounter++;
        }
    }
    CATCH("removing number of particles with chosen entity id")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::RemoveAllParticlesWithChosenParticleKindId(const UniqueIdUInt32Type ParticleKindId)
{
    try
    {
        for (const auto& ParticleUniqueId : GetAllParticlesWithChosenParticleKindId(ParticleKindId))
            RemoveParticle(ParticleUniqueId, true, false, true);
    }
    CATCH("removing all of particles with chosen entity id")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::RemoveParticlesWithChosenParticleType(const ParticlesTypes ParticleTypeParam, const UnsignedInt NumberOfParticlesToBeRemoved)
{
    try
    {
        UnsignedInt ParticleUniqueIdCounter = 0;

        for (const auto& ParticleUniqueId : GetAllParticlesWithChosenParticleType(ParticleTypeParam))
        {
            if (ParticleUniqueIdCounter + 1 > NumberOfParticlesToBeRemoved)
                break;

            RemoveParticle(ParticleUniqueId, true, false, true);
            ParticleUniqueIdCounter++;
        }
    }
    CATCH("removing number of particles with chosen entity id")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::RemoveAllParticlesWithChosenParticleType(const ParticlesTypes ParticleTypeParam)
{
    try
    {
        for (const auto& ParticleUniqueId : GetAllParticlesWithChosenParticleType(ParticleTypeParam))
            RemoveParticle(ParticleUniqueId, true, false, true);
    }
    CATCH("removing all of particles with chosen particle type")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::RemoveAllRNAParticles()
{
    try
    {
        RemoveAllmRNAParticles();
        RemoveAlltRNAParticles();
        RemoveAllrRNAParticles();
    }
    CATCH("removing all rna particles")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::RemoveAllmRNAParticles()
{
    try
    {
        RemoveAllParticlesWithChosenParticleType(ParticlesTypes::mRNA);
    }
    CATCH("removing all mrna particles")
}
void CellEngineRealRandomParticlesInVoxelSpaceGenerator::RemoveAlltRNAParticles()
{
    try
    {
        RemoveAllParticlesWithChosenParticleType(ParticlesTypes::tRNA_uncharged);
        RemoveAllParticlesWithChosenParticleType(ParticlesTypes::tRNA_charged);
    }
    CATCH("removing all trna particles")
}

void CellEngineRealRandomParticlesInVoxelSpaceGenerator::RemoveAllrRNAParticles()
{
    try
    {
        RemoveAllParticlesWithChosenParticleType(ParticlesTypes::rRNA);
    }
    CATCH("removing all trna particles")
}