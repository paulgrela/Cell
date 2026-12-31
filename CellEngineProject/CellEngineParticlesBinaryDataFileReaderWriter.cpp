
#include <fstream>

#include "DateTimeUtils.h"
#include "DestinationPlatform.h"
#include "CellEngineAminoAcids.h"
#include "CellEngineChemicalReactionsManager.h"
#include "CellEngineParticlesBinaryDataFileReaderWriter.h"

#include "CellEngineImGuiMenu.h"

using namespace std;

constexpr bool AdditionalInfoPrinting = false;
constexpr bool AddReactionsOfSuddenAppearanceAndDisappearance = false;

static void SavePointerToBinaryFile(ofstream& ParticlesDataFile, const Particle* PointerToParticle)
{
    try
    {
        if (PointerToParticle != nullptr)
            ParticlesDataFile.write(reinterpret_cast<const char*>(&PointerToParticle->ParticleUniqueId), sizeof(UniqueIdUInt64Type));
        else
        {
            UniqueIdUInt64Type ValueToWrite = 0;
            ParticlesDataFile.write(reinterpret_cast<char*>(&ValueToWrite), sizeof(UniqueIdUInt64Type));
        }
    }
    CATCH("saving pointer to binary file")
}

static void SaveStringToBinaryFile(ofstream& ParticlesDataFile, const string& StringToBeSaved)
{
    try
    {
        UniqueIdUInt64Type Length = StringToBeSaved.length();
        ParticlesDataFile.write(reinterpret_cast<char*>(&Length), sizeof(Length));
        ParticlesDataFile.write(StringToBeSaved.c_str(), Length);
    }
    CATCH("saving string to binary file")
}

template <class TElement>
static void SaveVectorToBinaryFile(ofstream& ParticlesDataFile, const vector<TElement>& VectorToBeSaved)
{
    try
    {
        UnsignedInt Size = VectorToBeSaved.size();
        ParticlesDataFile.write(reinterpret_cast<char*>(&Size), sizeof(Size));
        for (const auto& Object : VectorToBeSaved)
            if constexpr(std::is_pointer_v<TElement>)
                SavePointerToBinaryFile(ParticlesDataFile, Object);
            else
                ParticlesDataFile.write(reinterpret_cast<const char*>(&Object), sizeof(Object));
    }
    CATCH("saving vector to binary file")
}

void CellEngineParticlesBinaryDataFileReaderWriter::SaveParticlesKindsToBinaryFile(ofstream& ParticlesDataFile)
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF SAVING PARTICLES KINDS TO BINARY FILE"));

        UnsignedInt ParticlesKindsSize = ParticlesKindsManagerObject.ParticlesKinds.size();
        ParticlesDataFile.write(reinterpret_cast<char*>(&ParticlesKindsSize), sizeof(ParticlesKindsSize));
        for (auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
        {
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.ParticleKindId), sizeof(ParticleKindObject.second.ParticleKindId));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.GeneId), sizeof(ParticleKindObject.second.GeneId));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.ElectricCharge), sizeof(ParticleKindObject.second.ElectricCharge));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.Counter), sizeof(ParticleKindObject.second.Counter));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.GraphicData.SizeX), sizeof(ParticleKindObject.second.GraphicData.SizeX));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.GraphicData.SizeY), sizeof(ParticleKindObject.second.GraphicData.SizeY));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.GraphicData.SizeZ), sizeof(ParticleKindObject.second.GraphicData.SizeZ));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.GraphicData.AtomColor), sizeof(ParticleKindObject.second.GraphicData.AtomColor));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.GraphicData.ParticleColor), sizeof(ParticleKindObject.second.GraphicData.ParticleColor));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.GraphicData.RandomParticleColor), sizeof(ParticleKindObject.second.GraphicData.RandomParticleColor));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.XSizeDiv2), sizeof(ParticleKindObject.second.XSizeDiv2));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.YSizeDiv2), sizeof(ParticleKindObject.second.YSizeDiv2));
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindObject.second.ZSizeDiv2), sizeof(ParticleKindObject.second.ZSizeDiv2));

            SaveStringToBinaryFile(ParticlesDataFile, ParticleKindObject.second.IdStr);
            SaveStringToBinaryFile(ParticlesDataFile, ParticleKindObject.second.Name);
            SaveStringToBinaryFile(ParticlesDataFile, ParticleKindObject.second.Formula);
            SaveStringToBinaryFile(ParticlesDataFile, ParticleKindObject.second.Compartment);
            SaveStringToBinaryFile(ParticlesDataFile, ParticleKindObject.second.GraphicData.NameFromXML);
            SaveStringToBinaryFile(ParticlesDataFile, ParticleKindObject.second.GraphicData.NameFromDataFile);

            UnsignedInt ParticleKindSpecialDataSectorSize = ParticleKindObject.second.ParticleKindSpecialDataSector.size();
            ParticlesDataFile.write(reinterpret_cast<char*>(&ParticleKindSpecialDataSectorSize), sizeof(ParticleKindSpecialDataSectorSize));
            for (const auto& ParticleKindSpecialDataSectorObject : ParticleKindObject.second.ParticleKindSpecialDataSector)
            {
                SaveStringToBinaryFile(ParticlesDataFile, ParticleKindSpecialDataSectorObject.Description);
                SaveStringToBinaryFile(ParticlesDataFile, ParticleKindSpecialDataSectorObject.AddedParticle);
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleKindSpecialDataSectorObject.GeneId), sizeof(ParticleKindSpecialDataSectorObject.GeneId));
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleKindSpecialDataSectorObject.IsProtein), sizeof(ParticleKindSpecialDataSectorObject.IsProtein));
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleKindSpecialDataSectorObject.ParticleType), sizeof(ParticleKindSpecialDataSectorObject.ParticleType));
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleKindSpecialDataSectorObject.CleanProductOfTranscription), sizeof(ParticleKindSpecialDataSectorObject.CleanProductOfTranscription));
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleKindSpecialDataSectorObject.CounterAtStartOfSimulation), sizeof(ParticleKindSpecialDataSectorObject.CounterAtStartOfSimulation));
            }

            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
                SaveVectorToBinaryFile<vector3_16>(ParticlesDataFile, ParticleKindObject.second.ListOfVoxels);
            else
                SaveVectorToBinaryFile<CellEngineAtom>(ParticlesDataFile, ParticleKindObject.second.ListOfAtoms);
        }

        LoggersManagerObject.Log(STREAM("END OF SAVING PARTICLES KINDS TO BINARY FILE - SAVED = " << ParticlesKindsManagerObject.ParticlesKinds.size()));
    }
    CATCH("saving particles to file")
};

void CellEngineParticlesBinaryDataFileReaderWriter::SaveParticlesToBinaryFile(ofstream& ParticlesDataFile) const
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF SAVING PARTICLES TO BINARY FILE"));

        UnsignedInt ParticlesSize = 0;
        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
            ParticlesSize++;
        LoggersManagerObject.Log(STREAM("Number of Particles to be saved = " << ParticlesSize));
        ParticlesDataFile.write(reinterpret_cast<char*>(&ParticlesSize), sizeof(ParticlesSize));

        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
        {
            ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleObject.second.ParticleKindId), sizeof(ParticleObject.second.ParticleKindId));
            ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleObject.second.ChainId), sizeof(ParticleObject.second.ChainId));
            ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleObject.second.ParticleUniqueId), sizeof(ParticleObject.second.ParticleUniqueId));
            ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleObject.second.GenomeIndex), sizeof(ParticleObject.second.GenomeIndex));
            ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleObject.second.ElectricCharge), sizeof(ParticleObject.second.ElectricCharge));
            ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleObject.second.Center), sizeof(ParticleObject.second.Center));
            ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleObject.second.UniqueParticleColor), sizeof(ParticleObject.second.UniqueParticleColor));
            ParticlesDataFile.write(reinterpret_cast<const char*>(&ParticleObject.second.SelectedForReaction), sizeof(ParticleObject.second.SelectedForReaction));

            SaveStringToBinaryFile(ParticlesDataFile, ParticleObject.second.SequenceStr);

            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
                SaveVectorToBinaryFile<vector3_16>(ParticlesDataFile, ParticleObject.second.ListOfVoxels);
            else
                SaveVectorToBinaryFile<CellEngineAtom>(ParticlesDataFile, ParticleObject.second.ListOfAtoms);

            SavePointerToBinaryFile(ParticlesDataFile, ParticleObject.second.Prev);
            SavePointerToBinaryFile(ParticlesDataFile, ParticleObject.second.Next);
            SavePointerToBinaryFile(ParticlesDataFile, ParticleObject.second.PairedNucleotidePtr);

            SaveVectorToBinaryFile<Particle*>(ParticlesDataFile, ParticleObject.second.LinkedParticlesPointersList);
        }

        LoggersManagerObject.Log(STREAM("END OF SAVING PARTICLES TO BINARY FILE - SAVED = " << ParticlesSize));
    }
    CATCH("saving particles to file")
};

void CellEngineParticlesBinaryDataFileReaderWriter::SaveChemicalReactionsToBinaryFile(ofstream& ParticlesDataFile)
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF SAVING CHEMICAL REACTIONS TO BINARY FILE"));

        UnsignedInt ChemicalReactionsSize = ChemicalReactionsManagerObject.ChemicalReactions.size();
        LoggersManagerObject.Log(STREAM("Number of chemical reactions to be saved = " << ChemicalReactionsSize));
        ParticlesDataFile.write(reinterpret_cast<char*>(&ChemicalReactionsSize), sizeof(ChemicalReactionsSize));

        for (const auto& ChemicalReactionObject : ChemicalReactionsManagerObject.ChemicalReactions)
            if (ChemicalReactionObject.SpecialReactionFunction == nullptr)
            {
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionObject.ChemicalReactionIdNum), sizeof(ChemicalReactionObject.ChemicalReactionIdNum));
                SaveStringToBinaryFile(ParticlesDataFile, ChemicalReactionObject.ChemicalReactionIdStr);
                SaveStringToBinaryFile(ParticlesDataFile, ChemicalReactionObject.ChemicalReactionName);
                SaveStringToBinaryFile(ParticlesDataFile, ChemicalReactionObject.ReactantsStr);
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionObject.Duration), sizeof(ChemicalReactionObject.Duration));
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionObject.Reversible), sizeof(ChemicalReactionObject.Reversible));
                SaveStringToBinaryFile(ParticlesDataFile, ChemicalReactionObject.UpperFluxBound);
                SaveStringToBinaryFile(ParticlesDataFile, ChemicalReactionObject.LowerFluxBound);
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionObject.AdditionalParameter1), sizeof(ChemicalReactionObject.AdditionalParameter1));
                ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionObject.AdditionalParameter2), sizeof(ChemicalReactionObject.AdditionalParameter2));
                SaveStringToBinaryFile(ParticlesDataFile, ChemicalReactionObject.Comment);

                UnsignedInt ChemicalReactionReactantsSize = ChemicalReactionObject.Reactants.size();
                ParticlesDataFile.write(reinterpret_cast<char*>(&ChemicalReactionReactantsSize), sizeof(ChemicalReactionReactantsSize));
                for (const auto& ChemicalReactionReactantObject : ChemicalReactionObject.Reactants)
                {
                    ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionReactantObject.ParticleKindId), sizeof(ChemicalReactionReactantObject.ParticleKindId));
                    ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionReactantObject.Counter), sizeof(ChemicalReactionReactantObject.Counter));
                    ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionReactantObject.ToRemoveInReaction), sizeof(ChemicalReactionReactantObject.ToRemoveInReaction));
                    SaveStringToBinaryFile(ParticlesDataFile, ChemicalReactionReactantObject.SequenceStr);
                    SaveVectorToBinaryFile<ChainIdUInt16Type>(ParticlesDataFile, ChemicalReactionReactantObject.Sequence);

                    SaveVectorToBinaryFile<UniqueIdUInt32Type>(ParticlesDataFile, ChemicalReactionReactantObject.LinkedParticleTypes);
                }

                UnsignedInt ChemicalReactionProductsSize = ChemicalReactionObject.Products.size();
                ParticlesDataFile.write(reinterpret_cast<char*>(&ChemicalReactionProductsSize), sizeof(ChemicalReactionProductsSize));
                for (const auto& ChemicalReactionProductObject : ChemicalReactionObject.Products)
                {
                    ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionProductObject.ParticleKindId), sizeof(ChemicalReactionProductObject.ParticleKindId));
                    ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionProductObject.Counter), sizeof(ChemicalReactionProductObject.Counter));
                    ParticlesDataFile.write(reinterpret_cast<const char*>(&ChemicalReactionProductObject.ToRemoveInReaction), sizeof(ChemicalReactionProductObject.ToRemoveInReaction));
                    SaveStringToBinaryFile(ParticlesDataFile, ChemicalReactionProductObject.SequenceStr);
                    SaveVectorToBinaryFile<ChainIdUInt16Type>(ParticlesDataFile, ChemicalReactionProductObject.Sequence);

                    SaveVectorToBinaryFile<UniqueIdUInt32Type>(ParticlesDataFile, ChemicalReactionProductObject.LinkedParticleTypes);
                }
            }

        LoggersManagerObject.Log(STREAM("END OF SAVING CHEMICAL REACTIONS TO BINARY FILE"));
    }
    CATCH("saving chemical reactions to file")
};

void CellEngineParticlesBinaryDataFileReaderWriter::SaveGenesToBinaryFile(ofstream& ParticlesDataFile)
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF SAVING GENES TO BINARY FILE"));

        UnsignedInt GenesSize = ParticlesKindsManagerObject.Genes.size();
        LoggersManagerObject.Log(STREAM("Number of genes to be saved = " << GenesSize));
        ParticlesDataFile.write(reinterpret_cast<char*>(&GenesSize), sizeof(GenesSize));

        for (const auto& GeneObject : ParticlesKindsManagerObject.Genes)
        {
            ParticlesDataFile.write(reinterpret_cast<const char*>(&GeneObject.second.NumId), sizeof(GeneObject.second.NumId));
            SaveStringToBinaryFile(ParticlesDataFile, GeneObject.second.StrId);
            SaveStringToBinaryFile(ParticlesDataFile, GeneObject.second.Description);
            SaveStringToBinaryFile(ParticlesDataFile, GeneObject.second.ProteinId);
            SaveStringToBinaryFile(ParticlesDataFile, GeneObject.second.Sequence);
            ParticlesDataFile.write(reinterpret_cast<const char*>(&GeneObject.second.StartPosInGenome), sizeof(GeneObject.second.StartPosInGenome));
            ParticlesDataFile.write(reinterpret_cast<const char*>(&GeneObject.second.EndPosInGenome), sizeof(GeneObject.second.EndPosInGenome));
        }

        LoggersManagerObject.Log(STREAM("END OF SAVING GENES TO BINARY FILE"));
    }
    CATCH("saving chemical genes to file")
};

void CellEngineParticlesBinaryDataFileReaderWriter::SaveParticlesKindsAndParticlesAndChemicalReactionsAndGenesToBinaryFile() const
{
    try
    {
        LoggersManagerObject.Log(STREAM("SAVING OF SAVING DATA TO BINARY FILE"));

        const string ParticlesDataFileName = string(".") + OS_DIR_SEP + string("data") + OS_DIR_SEP + string("binary") + OS_DIR_SEP + string("ParticlesDataFile.dat");
        ofstream ParticlesDataFile(ParticlesDataFileName, ios_base::out | ios_base::trunc | ios_base::binary);

        SaveChemicalReactionsToBinaryFile(ParticlesDataFile);
        SaveParticlesKindsToBinaryFile(ParticlesDataFile);
        SaveParticlesToBinaryFile(ParticlesDataFile);
        SaveGenesToBinaryFile(ParticlesDataFile);

        ParticlesDataFile.close();

        LoggersManagerObject.Log(STREAM("END OF SAVING DATA TO BINARY FILE"));
    }
    CATCH("saving particles to file")
};

void CellEngineParticlesBinaryDataFileReaderWriter::SaveDataToFile()
{
    try
    {
        const auto start_time = chrono::high_resolution_clock::now();

        SaveParticlesKindsAndParticlesAndChemicalReactionsAndGenesToBinaryFile();

        const auto stop_time = chrono::high_resolution_clock::now();

        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, "Execution of saving data to file has taken time: ", "executing printing duration_time")));
    }
    CATCH("saving data to file")
};

void CellEngineParticlesBinaryDataFileReaderWriter::PrepareParticlesAfterReadingFromBinaryFile()
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF PREPARING PARTICLES"));

        FOR_EACH_PARTICLE_IN_SECTORS_XYZ
            if (CellEngineUseful::IsDNA(ParticleObject.second.ParticleKindId) == false)
            {
                if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
                CellEngineVoxelSimulationSpaceObjectPointer->SetAllVoxelsInListOfVoxelsToValueForOuterClass(ParticleObject.second.ListOfVoxels, ParticleObject.second.ParticleUniqueId);

                ParticleObject.second.Prev = ParticleObject.second.PrevTemporary != 0 ? &GetParticleFromUniqueIdData(ParticleObject.second.PrevTemporary) : nullptr;
                ParticleObject.second.Next = ParticleObject.second.NextTemporary != 0 ? &GetParticleFromUniqueIdData(ParticleObject.second.NextTemporary) : nullptr;
                ParticleObject.second.PairedNucleotidePtr = ParticleObject.second.PairedNucleotideTemporary != 0 ? &GetParticleFromUniqueIdData(ParticleObject.second.PairedNucleotideTemporary) : nullptr;

                // [LINKS BY UNIQUE NUMBER 2026-12] CHANGED - the links read back from the file are written into BOTH lists: the addresses and
                // the unique numbers. The numbers are exactly what the file holds, so nothing has to be worked out here. Without this a cell
                // read back from a file would carry links in the list of addresses and NOTHING in the list of unique numbers, and everything
                // which now reads a link by its number - the test of the ingredients of a reaction among them - would find no link at all.
                ParticleObject.second.ClearAllLinksToParticles();

                for (const auto& LinkedParticlesPointerObjectTemporary : ParticleObject.second.LinkedParticlesPointersListTemporary)
                {
                    ParticleObject.second.LinkedParticlesPointersList.emplace_back(&GetParticleFromUniqueIdData(LinkedParticlesPointerObjectTemporary));
                    ParticleObject.second.LinkedParticlesUniqueIdsList.emplace_back(LinkedParticlesPointerObjectTemporary);
                    ParticleObject.second.LinkedParticlesKindsList.emplace_back(GetParticleFromUniqueIdData(LinkedParticlesPointerObjectTemporary).ParticleKindId);
                }
            }

        LoggersManagerObject.Log(STREAM("END OF PREPARING PARTICLES"));
    }
    CATCH("preparing particles after reading from file")
};

static void ReadStringFromBinaryFile(ifstream& ParticlesDataFile, string& StringToRead)
{
    try
    {
        UniqueIdUInt32Type Length = 0;

        ParticlesDataFile.read(reinterpret_cast<char*>(&Length), sizeof(Length));
        StringToRead.resize(Length);
        ParticlesDataFile.read(const_cast<char*>(StringToRead.c_str()), Length);
    }
    CATCH("reading string from binary file")
}

template <class TElement>
static void ReadVectorFromBinaryFile(ifstream& ParticlesDataFile, vector<TElement>& VectorToBeRead)
{
    try
    {
        VectorToBeRead.clear();

        UnsignedInt Size;
        ParticlesDataFile.read(reinterpret_cast<char*>(&Size), sizeof(Size));
        for (UnsignedInt Index = 1; Index <= Size; Index++)
        {
            TElement Object{};
            ParticlesDataFile.read(reinterpret_cast<char*>(&Object), sizeof(Object));
            VectorToBeRead.emplace_back(Object);
        }
    }
    CATCH("reading vector from binary file")
}

template <class TElement>
static void ReadVectorFromBinaryFileTemporary(ifstream& ParticlesDataFile, vector<TElement>& VectorToBeRead)
{
    try
    {
        VectorToBeRead.clear();

        UnsignedInt Size;
        ParticlesDataFile.read(reinterpret_cast<char*>(&Size), sizeof(Size));
        for (UnsignedInt Index = 1; Index <= Size; Index++)
        {
            UniqueIdUInt32Type Object{};
            ParticlesDataFile.read(reinterpret_cast<char*>(&Object), sizeof(Object));
            VectorToBeRead.emplace_back(Object);
        }
    }
    CATCH("reading vector from binary file")
}

void CellEngineParticlesBinaryDataFileReaderWriter::ReadParticlesKindsFromBinaryFile(ifstream& ParticlesDataFile)
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF READING PARTICLES KINDS FROM BINARY FILE"));

        UnsignedInt ParticlesKindsSize;
        ParticlesDataFile.read(reinterpret_cast<char*>(&ParticlesKindsSize), sizeof(ParticlesKindsSize));
        LoggersManagerObject.Log(STREAM("Number of Particles Kinds to be read = " << ParticlesKindsSize));

        for (UnsignedInt ParticleKindObjectIndex = 1; ParticleKindObjectIndex <= ParticlesKindsSize; ParticleKindObjectIndex++)
        {
            ParticleKind ParticleKindObject;

            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.ParticleKindId), sizeof(ParticleKindObject.ParticleKindId));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.GeneId), sizeof(ParticleKindObject.GeneId));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.ElectricCharge), sizeof(ParticleKindObject.ElectricCharge));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.Counter), sizeof(ParticleKindObject.Counter));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.GraphicData.SizeX), sizeof(ParticleKindObject.GraphicData.SizeX));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.GraphicData.SizeY), sizeof(ParticleKindObject.GraphicData.SizeY));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.GraphicData.SizeZ), sizeof(ParticleKindObject.GraphicData.SizeZ));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.GraphicData.AtomColor), sizeof(ParticleKindObject.GraphicData.AtomColor));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.GraphicData.ParticleColor), sizeof(ParticleKindObject.GraphicData.ParticleColor));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindObject.GraphicData.RandomParticleColor), sizeof(ParticleKindObject.GraphicData.RandomParticleColor));
            ParticleKindObject.GraphicData.ParticleColor = ParticlesKindsManagerObject.GetParticleKindGraphicDataFromConfigXMLData(ParticleKindObject.ParticleKindId);

            float XSizeDiv2, YSizeDiv2, ZSizeDiv2;
            ParticlesDataFile.read(reinterpret_cast<char*>(&XSizeDiv2), sizeof(XSizeDiv2));
            ParticlesDataFile.read(reinterpret_cast<char*>(&YSizeDiv2), sizeof(YSizeDiv2));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ZSizeDiv2), sizeof(ZSizeDiv2));
            ParticleKindObject.XSizeDiv2 = XSizeDiv2;
            ParticleKindObject.YSizeDiv2 = YSizeDiv2;
            ParticleKindObject.ZSizeDiv2 = ZSizeDiv2;

            ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindObject.IdStr);
            ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindObject.Name);
            ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindObject.Formula);
            ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindObject.Compartment);
	        ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindObject.GraphicData.NameFromXML);
	        ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindObject.GraphicData.NameFromDataFile);

	        UnsignedInt ParticleKindSpecialDataSectorSize;
	        ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindSpecialDataSectorSize), sizeof(ParticleKindSpecialDataSectorSize));
	        for (UnsignedInt ParticleKindSpecialDataSectorIndex = 0; ParticleKindSpecialDataSectorIndex < ParticleKindSpecialDataSectorSize; ParticleKindSpecialDataSectorIndex++)
            {
                ParticleKindSpecialData ParticleKindSpecialDataSectorObject;
                ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindSpecialDataSectorObject.Description);
                ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindSpecialDataSectorObject.AddedParticle);
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindSpecialDataSectorObject.GeneId), sizeof(ParticleKindSpecialDataSectorObject.GeneId));
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindSpecialDataSectorObject.IsProtein), sizeof(ParticleKindSpecialDataSectorObject.IsProtein));
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindSpecialDataSectorObject.ParticleType), sizeof(ParticleKindSpecialDataSectorObject.ParticleType));
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindSpecialDataSectorObject.CleanProductOfTranscription), sizeof(ParticleKindSpecialDataSectorObject.CleanProductOfTranscription));
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindSpecialDataSectorObject.CounterAtStartOfSimulation), sizeof(ParticleKindSpecialDataSectorObject.CounterAtStartOfSimulation));
                ParticleKindObject.ParticleKindSpecialDataSector.emplace_back(ParticleKindSpecialDataSectorObject);
            }

            if (CellEngineConfigDataObject.MixedFullAtomWithVoxelSpace == true || CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
                ReadVectorFromBinaryFile<vector3_16>(ParticlesDataFile, ParticleKindObject.ListOfVoxels);
            else
            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
                ReadVectorFromBinaryFile<CellEngineAtom>(ParticlesDataFile, ParticleKindObject.ListOfAtoms);

            ParticleKindObject.GraphicData.Visible = true;

            ParticlesKindsManagerObject.ParticlesKinds[ParticleKindObject.ParticleKindId] = ParticleKindObject;
        }

        LoggersManagerObject.Log(STREAM("END OF READING PARTICLES KINDS FROM BINARY FILE"));
    }
    CATCH("reading particles from binary file")
}

static void ReadVoxelsVectorDividedByStepsFromBinaryFile(ifstream& ParticlesDataFile, ListOfVoxelsType& VectorToBeRead, const RealType DivideFactor)
{
    try
    {
        const PositionUInt16Type Step = DivideFactor * DivideFactor * DivideFactor;

        VectorToBeRead.clear();

        UnsignedInt Size;
        ParticlesDataFile.read(reinterpret_cast<char*>(&Size), sizeof(Size));
        for (UnsignedInt Index = 0; Index < Size; Index++)
        {
            vector3_16 Object{};
            ParticlesDataFile.read(reinterpret_cast<char*>(&Object), sizeof(Object));
            if (Index % Step == 0)
                VectorToBeRead.emplace_back(vector3_16{ static_cast<PositionUInt16Type>(static_cast<RealType>(Object.X) / DivideFactor), static_cast<PositionUInt16Type>(static_cast<RealType>(Object.Y) / DivideFactor), static_cast<PositionUInt16Type>(static_cast<RealType>(Object.Z) / DivideFactor) });
        }
    }
    CATCH("reading vector from binary file")
}

void CellEngineParticlesBinaryDataFileReaderWriter::ReadParticlesFromBinaryFile(ifstream& ParticlesDataFile)
{
    try
    {
        UnsignedInt BadParticlesCenters = 0;

        LoggersManagerObject.Log(STREAM("START OF READING PARTICLES FROM BINARY FILE"));

        UnsignedInt ParticlesSize;
        ParticlesDataFile.read(reinterpret_cast<char*>(&ParticlesSize), sizeof(ParticlesSize));
        LoggersManagerObject.Log(STREAM("Number of Particles to be read = " << ParticlesSize));

        for (UnsignedInt ParticleObjectIndex = 1; ParticleObjectIndex <= ParticlesSize; ParticleObjectIndex++)
        {
            Particle ParticleObject;

            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleObject.ParticleKindId), sizeof(ParticleObject.ParticleKindId));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleObject.ChainId), sizeof(ParticleObject.ChainId));

            UniqueIdUInt32Type LocalParticleObjectIndex;
            ParticlesDataFile.read(reinterpret_cast<char*>(&LocalParticleObjectIndex), sizeof(LocalParticleObjectIndex));
            ParticleObject.ParticleUniqueId = LocalParticleObjectIndex;

            if constexpr(AdditionalInfoPrinting == true)
                LoggersManagerObject.Log(STREAM(ParticleObject.ParticleUniqueId << " " << LocalParticleObjectIndex));

            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleObject.GenomeIndex), sizeof(ParticleObject.GenomeIndex));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleObject.ElectricCharge), sizeof(ParticleObject.ElectricCharge));

            vector3_Real32 CenterReadObject{};
            ParticlesDataFile.read(reinterpret_cast<char*>(&CenterReadObject), sizeof(CenterReadObject));
            ParticleObject.Center = { .X = static_cast<RealType>(CenterReadObject.X), .Y = static_cast<RealType>(CenterReadObject.Y), .Z = static_cast<RealType>(CenterReadObject.Z) };

            ParticleObject.Center.X /= CellEngineConfigDataObject.DivisionFactorForReadingPositionsOfParticles;
            ParticleObject.Center.Y /= CellEngineConfigDataObject.DivisionFactorForReadingPositionsOfParticles;
            ParticleObject.Center.Z /= CellEngineConfigDataObject.DivisionFactorForReadingPositionsOfParticles;

            if (CellEngineConfigDataObject.MixedFullAtomWithVoxelSpace == false && CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
            {
                if (ParticleObject.Center.X > CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension || ParticleObject.Center.Y > CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension || ParticleObject.Center.Z > CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension)
                {
                    LoggersManagerObject.Log(STREAM(ParticleObject.ParticleKindId << " " << ParticleObject.Center.X << " " << ParticleObject.Center.Y << " " << ParticleObject.Center.Z << endl));
                    BadParticlesCenters++;
                }
            }

            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleObject.UniqueParticleColor), sizeof(ParticleObject.UniqueParticleColor));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleObject.SelectedForReaction), sizeof(ParticleObject.SelectedForReaction));

            ReadStringFromBinaryFile(ParticlesDataFile, ParticleObject.SequenceStr);

            if (CellEngineConfigDataObject.MixedFullAtomWithVoxelSpace == true || CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
            {
                ReadVoxelsVectorDividedByStepsFromBinaryFile(ParticlesDataFile, ParticleObject.ListOfVoxels, CellEngineConfigDataObject.DivisionFactorForReadingPositionsOfParticles);
                if (ParticleObject.ListOfVoxels.empty() == true)
                    LoggersManagerObject.Log(STREAM("Error for particle type = " << ParticleObject.ParticleKindId << " " << ParticleObject.ParticleUniqueId));
            }
            else
            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
                ReadVectorFromBinaryFile<CellEngineAtom>(ParticlesDataFile, ParticleObject.ListOfAtoms);

            UniqueIdUInt32Type LocalParticleObjectPrevTemporary;
            UniqueIdUInt32Type LocalParticleObjectNextTemporary;
            UniqueIdUInt32Type LocalParticleObjectPairedNucleotideTemporary;
            ParticlesDataFile.read(reinterpret_cast<char*>(&LocalParticleObjectPrevTemporary), sizeof(LocalParticleObjectPrevTemporary));
            ParticlesDataFile.read(reinterpret_cast<char*>(&LocalParticleObjectNextTemporary), sizeof(LocalParticleObjectNextTemporary));
            ParticlesDataFile.read(reinterpret_cast<char*>(&LocalParticleObjectPairedNucleotideTemporary), sizeof(LocalParticleObjectPairedNucleotideTemporary));
            ParticleObject.PrevTemporary = LocalParticleObjectPrevTemporary;
            ParticleObject.NextTemporary = LocalParticleObjectNextTemporary;
            ParticleObject.PairedNucleotideTemporary = LocalParticleObjectPairedNucleotideTemporary;

            ReadVectorFromBinaryFileTemporary<UniqueIdUInt64Type>(ParticlesDataFile, ParticleObject.LinkedParticlesPointersListTemporary);

            if (ParticleObject.ParticleUniqueId != 0)
            {
                ParticleObject.ParticleColor = ParticlesKindsManagerObject.GetGraphicParticleKind(ParticleObject.ParticleKindId).ParticleColor;
                ParticleObject.RandomParticleKindColor = ParticlesKindsManagerObject.GetGraphicParticleKind(ParticleObject.ParticleKindId).RandomParticleColor;
            }

            if (CellEngineConfigDataObject.MixedFullAtomWithVoxelSpace == false)
            {
                auto ParticleSectorPos = CellEngineUseful::GetSectorPos(ParticleObject.Center.X, ParticleObject.Center.Y, ParticleObject.Center.Z);

                if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace && (ParticleSectorPos.PosX == -1 || ParticleSectorPos.PosY == -1 || ParticleSectorPos.PosZ == -1))
                {
                    LoggersManagerObject.Log(STREAM("Particle outside the sectors of simulation space = " << ParticleObject.ParticleUniqueId << " " << ParticleObject.Center.X << " " << ParticleObject.Center.Y << " " << ParticleObject.Center.Z));
                    BadParticlesCenters++;
                    continue;
                }

                if constexpr(AdditionalInfoPrinting == true)
                    LoggersManagerObject.Log(STREAM(ParticleSectorPos.PosX << " " << ParticleSectorPos.PosY << " " << ParticleSectorPos.PosZ << " " << ParticleObject.Center.X << " " << ParticleObject.Center.Y << " " << ParticleObject.Center.Z));

                if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
                    SetCurrentSectorPos(ParticleSectorPos);

                if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
                {
                    if (Particles[ParticleSectorPos.PosX][ParticleSectorPos.PosY][ParticleSectorPos.PosZ].ParallelTaskIndex == MPIProcessDataObject.CurrentMPIProcessIndex)
                    {
                        const auto [SectorPosX, SectorPosY, SectorPosZ] = CellEngineUseful::GetSectorPos(ParticleObject.Center.X, ParticleObject.Center.Y, ParticleObject.Center.Z);
                        if (make_tuple(SectorPosX, SectorPosY, SectorPosZ) == make_tuple(ParticleSectorPos.PosX, ParticleSectorPos.PosY, ParticleSectorPos.PosZ))
                        {
                            if constexpr(AdditionalInfoPrinting == true)
                                LoggersManagerObject.Log(STREAM(ParticleSectorPos.PosX << " " << ParticleSectorPos.PosY << " " << ParticleSectorPos.PosZ << " " << ParticleObject.ParticleKindId << " " << ParticleObject.ParticleUniqueId));

                            AddNewParticle(ParticleObject);
                        }
                    }
                }
                else
                    AddNewParticle(ParticleObject);

                if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == false)
                    if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
                        CellEngineUseful::CheckCenterForSector<Particle>(ParticleObject, GetParticles(), "CA2");
            }

            if (ParticleObject.ParticleUniqueId == 0)
                LoggersManagerObject.Log(STREAM("Particle with Index 0 = " << ParticleObject.ParticleUniqueId << " " << ParticleObject.Center.X << " " << ParticleObject.Center.Y << " " << ParticleObject.Center.Z));
        }

        LoggersManagerObject.Log(STREAM("END OF READING PARTICLES FROM BINARY FILE - bad particles = " << BadParticlesCenters));

        ParticlesSize = 0;
        FOR_EACH_PARTICLE_IN_SECTORS_XYZ_CONST
            ParticlesSize++;
        LoggersManagerObject.Log(STREAM("Number of Particles read = " << ParticlesSize));
    }
    CATCH("reading particles from binary file")
}

void CellEngineParticlesBinaryDataFileReaderWriter::ReadChemicalReactionsFromBinaryFile(ifstream& ParticlesDataFile)
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF READING CHEMICAL REACTIONS FROM BINARY FILE"));

        UnsignedInt ChemicalReactionsSize;
        ParticlesDataFile.read(reinterpret_cast<char*>(&ChemicalReactionsSize), sizeof(ChemicalReactionsSize));
        LoggersManagerObject.Log(STREAM("Number of chemical reactions to be read = " << ChemicalReactionsSize));

        for (UnsignedInt ChemicalReactionObjectIndex = 1; ChemicalReactionObjectIndex <= ChemicalReactionsSize; ChemicalReactionObjectIndex++)
        {
            ChemicalReaction ChemicalReactionObject;

            ParticlesDataFile.read(reinterpret_cast<char*>(&ChemicalReactionObject.ChemicalReactionIdNum), sizeof(ChemicalReactionObject.ChemicalReactionIdNum));
            ReadStringFromBinaryFile(ParticlesDataFile, ChemicalReactionObject.ChemicalReactionIdStr);
            ReadStringFromBinaryFile(ParticlesDataFile, ChemicalReactionObject.ChemicalReactionName);
            ReadStringFromBinaryFile(ParticlesDataFile, ChemicalReactionObject.ReactantsStr);
            ParticlesDataFile.read(reinterpret_cast<char*>(&ChemicalReactionObject.Duration), sizeof(ChemicalReactionObject.Duration));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ChemicalReactionObject.Reversible), sizeof(ChemicalReactionObject.Reversible));
            ReadStringFromBinaryFile(ParticlesDataFile, ChemicalReactionObject.UpperFluxBound);
            ReadStringFromBinaryFile(ParticlesDataFile, ChemicalReactionObject.LowerFluxBound);
            ParticlesDataFile.read(reinterpret_cast<char*>(&ChemicalReactionObject.AdditionalParameter1), sizeof(ChemicalReactionObject.AdditionalParameter1));
            ParticlesDataFile.read(reinterpret_cast<char*>(&ChemicalReactionObject.AdditionalParameter2), sizeof(ChemicalReactionObject.AdditionalParameter2));
            ReadStringFromBinaryFile(ParticlesDataFile, ChemicalReactionObject.Comment);

            UnsignedInt ChemicalReactionReactantsSize;
            ParticlesDataFile.read(reinterpret_cast<char*>(&ChemicalReactionReactantsSize), sizeof(ChemicalReactionReactantsSize));
            for (UnsignedInt ChemicalReactionReactantIndex = 0; ChemicalReactionReactantIndex < ChemicalReactionReactantsSize; ChemicalReactionReactantIndex++)
            {
                ParticleKindForChemicalReaction ParticleKindForChemicalReactionObject;

                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindForChemicalReactionObject.ParticleKindId), sizeof(ParticleKindForChemicalReactionObject.ParticleKindId));
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindForChemicalReactionObject.Counter), sizeof(ParticleKindForChemicalReactionObject.Counter));
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindForChemicalReactionObject.ToRemoveInReaction), sizeof(ParticleKindForChemicalReactionObject.ToRemoveInReaction));
                ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindForChemicalReactionObject.SequenceStr);
                ReadVectorFromBinaryFile<ChainIdUInt16Type>(ParticlesDataFile, ParticleKindForChemicalReactionObject.Sequence);
                ReadVectorFromBinaryFile<UniqueIdUInt32Type>(ParticlesDataFile, ParticleKindForChemicalReactionObject.LinkedParticleTypes);

                ChemicalReactionObject.Reactants.emplace_back(ParticleKindForChemicalReactionObject);
            }

            UnsignedInt ChemicalReactionProductsSize;
            ParticlesDataFile.read(reinterpret_cast<char*>(&ChemicalReactionProductsSize), sizeof(ChemicalReactionProductsSize));
            for (UnsignedInt ChemicalReactionProductIndex = 0; ChemicalReactionProductIndex < ChemicalReactionProductsSize; ChemicalReactionProductIndex++)
            {
                ParticleKindForChemicalReaction ParticleKindForChemicalReactionObject;

                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindForChemicalReactionObject.ParticleKindId), sizeof(ParticleKindForChemicalReactionObject.ParticleKindId));
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindForChemicalReactionObject.Counter), sizeof(ParticleKindForChemicalReactionObject.Counter));
                ParticlesDataFile.read(reinterpret_cast<char*>(&ParticleKindForChemicalReactionObject.ToRemoveInReaction), sizeof(ParticleKindForChemicalReactionObject.ToRemoveInReaction));
                ReadStringFromBinaryFile(ParticlesDataFile, ParticleKindForChemicalReactionObject.SequenceStr);
                ReadVectorFromBinaryFile<ChainIdUInt16Type>(ParticlesDataFile, ParticleKindForChemicalReactionObject.Sequence);
                ReadVectorFromBinaryFile<UniqueIdUInt32Type>(ParticlesDataFile, ParticleKindForChemicalReactionObject.LinkedParticleTypes);

                ChemicalReactionObject.Products.emplace_back(ParticleKindForChemicalReactionObject);
            }

            if (ChemicalReactionObject.ChemicalReactionName.substr(0,2) != "EX" || AddReactionsOfSuddenAppearanceAndDisappearance == true)
                ChemicalReactionsManagerObject.AddChemicalReaction(ChemicalReactionObject);
        }

        LoggersManagerObject.Log(STREAM("END OF READING CHEMICAL REACTIONS FROM BINARY FILE"));
    }
    CATCH("reading chemical reactions from binary file")
}

void CellEngineParticlesBinaryDataFileReaderWriter::ReadGenesFromBinaryFile(ifstream& ParticlesDataFile)
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF READING GENES FROM BINARY FILE"));

        UnsignedInt GenesSize;
        ParticlesDataFile.read(reinterpret_cast<char*>(&GenesSize), sizeof(GenesSize));
        LoggersManagerObject.Log(STREAM("Number of genes to be read = " << GenesSize));

        for (UnsignedInt GeneObjectIndex = 1; GeneObjectIndex <= GenesSize; GeneObjectIndex++)
        {
            Gene GeneObject;

            ParticlesDataFile.read(reinterpret_cast<char*>(&GeneObject.NumId), sizeof(GeneObject.NumId));
            ReadStringFromBinaryFile(ParticlesDataFile, GeneObject.StrId);
            ReadStringFromBinaryFile(ParticlesDataFile, GeneObject.Description);
            ReadStringFromBinaryFile(ParticlesDataFile, GeneObject.ProteinId);
            ReadStringFromBinaryFile(ParticlesDataFile, GeneObject.Sequence);
            ParticlesDataFile.read(reinterpret_cast<char*>(&GeneObject.StartPosInGenome), sizeof(GeneObject.StartPosInGenome));
            ParticlesDataFile.read(reinterpret_cast<char*>(&GeneObject.EndPosInGenome), sizeof(GeneObject.EndPosInGenome));

            ParticlesKindsManagerObject.Genes[GeneObject.NumId] = GeneObject;

            if (GeneObject.ProteinId.starts_with("30S"))
                ParticlesKindsManagerObject.Ribosomes30SProteinsList.emplace_back(GeneObject.NumId);
            else
            if (GeneObject.ProteinId.starts_with("50S"))
                ParticlesKindsManagerObject.Ribosomes50SProteinsList.emplace_back(GeneObject.NumId);
        }

        LoggersManagerObject.Log(STREAM("END OF READING GENES FROM BINARY FILE"));
    }
    CATCH("reading genes from binary file")
}

void CellEngineParticlesBinaryDataFileReaderWriter::ReadParticlesKindsAndParticlesAndChemicalReactionsAndGenesFromBinaryFile(CellEngineConfigData::TypesOfFileToRead Type)
{
    try
    {
        LoggersManagerObject.Log(STREAM("START OF READING DATA FROM BINARY FILE"));

        FOR_EACH_SECTOR_IN_XYZ_ONLY
            Particles[ParticleSectorXIndex][ParticleSectorYIndex][ParticleSectorZIndex].Particles.clear();

        ParticlesKindsManagerObject.Genes.clear();
        ParticlesKindsManagerObject.ParticlesKinds.clear();
        ChemicalReactionsManagerObject.ClearAllChemicalReactions();

        string OpenFileName = (Type == CellEngineConfigData::TypesOfFileToRead::CIFFile ? CellEngineConfigDataObject.CellStateFileName : CellEngineConfigDataObject.CellStateFileNameBackup);
        if (CellEngineConfigDataObject.MixedFullAtomWithVoxelSpace == true)
            OpenFileName = CellEngineConfigDataObject.CellStateFileNameBackup;

        ifstream ParticlesDataFile(OpenFileName, ios_base::in | ios_base::binary);

        ReadChemicalReactionsFromBinaryFile(ParticlesDataFile);
        ReadParticlesKindsFromBinaryFile(ParticlesDataFile);
        ReadParticlesFromBinaryFile(ParticlesDataFile);
        ReadGenesFromBinaryFile(ParticlesDataFile);

        ParticlesDataFile.close();

        LoggersManagerObject.Log(STREAM("END OF READING DATA FROM BINARY FILE"));
    }
    CATCH("reading particles from binary file")
}

void CellEngineParticlesBinaryDataFileReaderWriter::PreprocessLinkAndAssociateEveryParticleKindWithProperChemicalReaction()
{
    try
    {
        for (auto& PartcileKindObject : ParticlesKindsManagerObject.ParticlesKinds | views::values)
        {
            PartcileKindObject.AssociatedChemicalReactions.clear();

            for (const auto &ChemicalReactionObject : ChemicalReactionsManagerObject.ChemicalReactions)
                for (const auto& ReactantObject : ChemicalReactionObject.Reactants)
                    if (ReactantObject.ParticleKindId == PartcileKindObject.ParticleKindId)
                    {
                        PartcileKindObject.AssociatedChemicalReactions.insert(ChemicalReactionObject.ChemicalReactionIdNum);
                        break;
                    }
        }

        for (auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds | views::values)
        {
            string ListOfAssociatedReactions;
            for (const auto& AssociatedChemicalReactionId : ParticleKindObject.AssociatedChemicalReactions)
                ListOfAssociatedReactions += to_string(AssociatedChemicalReactionId) + " " + ChemicalReactionsManagerObject.GetReactionFromNumId(AssociatedChemicalReactionId).ReactantsStr + " | ";

            LoggersManagerObject.Log(STREAM("PARTICLE KIND = " << to_string(ParticleKindObject.ParticleKindId) << " " << ParticleKindObject.IdStr << " " << ParticleKindObject.Name));
            LoggersManagerObject.Log(STREAM("ListOfAssociatedReactions = " << ListOfAssociatedReactions));
        }
    }
    CATCH("preprocessing linking and associating every particle kind with proper chemical reaction")
}

void CellEngineParticlesBinaryDataFileReaderWriter::FindNucleotidesIdentifiers()
{
    try
    {
        // [G2 2026-12] CORRECTED, with your permission - each of these five lookups read ->ParticleKindId straight from the answer WITHOUT asking
        // whether a kind of that name is registered at all. When it is not, nothing is read from nothing, which is the kind of fault that stops a
        // program for no visible reason. The run showed the symptom plainly: it printed thymidine with guanosine's number, because the reading of
        // M_ttp_c went wrong - that kind is not in the data of this cell.
        //
        // The number is now written only when the kind really exists, and what is missing is said out loud instead of being passed over.
        const auto SetTheNumberOfOneBuildingBlock = [](const char* const NameOfKind, UniqueIdUInt32Type& NumberToSet)
        {
            if (const auto ParticleKindOfBuildingBlock = ParticlesKindsManagerObject.GetParticleKindFromStrId(NameOfKind); ParticleKindOfBuildingBlock.has_value() == true)
                NumberToSet = ParticleKindOfBuildingBlock.value().ParticleKindId;
            else
                LoggersManagerObject.Log(STREAM("THE BUILDING BLOCK " << NameOfKind << " IS NOT REGISTERED IN THIS CELL, so its number was left as it was"));
        };

        SetTheNumberOfOneBuildingBlock("M_atp_c", CellEngineConfigDataObject.ATP_ID);
        SetTheNumberOfOneBuildingBlock("M_ctp_c", CellEngineConfigDataObject.CTP_ID);
        SetTheNumberOfOneBuildingBlock("M_gtp_c", CellEngineConfigDataObject.GTP_ID);
        SetTheNumberOfOneBuildingBlock("M_ttp_c", CellEngineConfigDataObject.TTP_ID);
        SetTheNumberOfOneBuildingBlock("M_utp_c", CellEngineConfigDataObject.UTP_ID);
    }
    CATCH("finding nucleotides identifiers")
}

void CellEngineParticlesBinaryDataFileReaderWriter::FindGenomeParameters() const
{
    try
    {
        if (CellEngineConfigDataObject.MixedFullAtomWithVoxelSpace == false && CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
        {
            CellEngineVoxelSimulationSpaceObjectPointer->ReadGenomeDataFromFile(CellEngineConfigDataObject.DNAPaired);
            CellEngineVoxelSimulationSpaceObjectPointer->ReadGenomeSequenceFromFile(CellEngineConfigDataObject.DNAPaired);
            CellEngineVoxelSimulationSpaceObjectPointer->TestDifferentKindsOfPromotersFindingsAndTerminatorsFindingsAlgorithms();
        }
        else
        if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
        {
            CellEngineFullAtomSimulationSpaceObjectPointer->ReadGenomeSequenceFromFile(CellEngineConfigDataObject.DNAPaired);
            CellEngineFullAtomSimulationSpaceObjectPointer->TestDifferentKindsOfPromotersFindingsAndTerminatorsFindingsAlgorithms();
        }
    }
    CATCH("finding genome parameters")
}

void CellEngineParticlesBinaryDataFileReaderWriter::ReadAllDataFromBinaryFileAndPrepareData(const bool StartValuesBool, const bool UpdateParticleKindListOfVoxelsBool, const CellEngineConfigData::TypesOfFileToRead Type)
{
    try
    {
        if (StartValuesBool == true)
            SetStartValues();

        LoggersManagerObject.Log(STREAM("START OF READING ALL DATA FROM BINARY FILE AND PREPARING DATA"));

        ReadParticlesKindsAndParticlesAndChemicalReactionsAndGenesFromBinaryFile(Type);

        if (CellEngineConfigDataObject.MixedFullAtomWithVoxelSpace == false)
        PrepareParticlesAfterReadingFromBinaryFile();

        PreprocessData(UpdateParticleKindListOfVoxelsBool);

        PrintStatistics();

        ChemicalReactionsManagerObject.PreprocessAllChemicalReactions(CellEngineConfigDataObject.ReverseReactantsAndProductsBecauseOfFormerErrorBool);

        PreprocessLinkAndAssociateEveryParticleKindWithProperChemicalReaction();

        CellEngineVoxelSimulationSpaceObjectPointer->AddSpecialParticlesKinds();

        FindNucleotidesIdentifiers();

        CellEngineAminoAcidsManagerObject.MapAminoAcidsForProperCodons();

        CellEngineAminoAcidsManagerObject.MapAminoAcidsIdToAminoAcidsObject();

        FindGenomeParameters();

        CellEngineConfigDataObject.GenomeReadFromFile = true;

        LoggersManagerObject.Log(STREAM("END OF PREPROCESSING DATA"));

        LoggersManagerObject.Log(STREAM("END OF READING ALL DATA FROM BINARY FILE AND PREPARING DATA"));
    }
    CATCH("reading particles from file")
};
