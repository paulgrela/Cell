
#ifndef CELL_ENGINE_ILLINOIS_DATA_CREATOR_H
#define CELL_ENGINE_ILLINOIS_DATA_CREATOR_H

#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/xml_parser.hpp>
#include <boost/property_tree/json_parser.hpp>

#include "CellEngineConstants.h"
#include "CellEngineParticleKind.h"
#include "CellEngineChemicalReactionsEngine.h"

class CellEngineIllinoisDataCreator
{
private:
    UniqueIdUInt32Type ParticleKindId = StartParticleKindId;
    UniqueIdUInt32Type ChemicalReactionId = StartChemicalReactionId;
private:
    std::map<std::string, std::string> MappedNamesOfProteins;
    std::multimap<std::string, ParticleKindSpecialData> ParticlesDataForGenerator;
public:
    void ReadAllIllinoisDataFromFiles();
public:
    // [SIZES 2026-12] NEW: the data is loaded for both spaces, so the number of ribosomes is chosen by the space which is being simulated
    [[nodiscard]] static UnsignedInt GetNumberOfRibosomesForCurrentTypeOfSpace();
    // [COMPLEXES 2026-12] NEW: which file of reactions to read - the complexes are only in the versions read by the voxel space
    [[nodiscard]] static std::string GetNameOfFileOfReactionsForCurrentTypeOfSpace();
    // [DIMENSIONALITY 2026-12] NEW: fills DimensionOfReaction and IsTransportThroughMembrane from the compartments of the species
    static void SetDimensionAndTransportOfChemicalReaction(ChemicalReaction& ReactionObject);
public:
    void ReadChemicalReactionsFromFiles();
    void ReadNewChemicalReactionsFromFiles();
    // [TRANSCRIPTION AND TRANSLATION 2026-12] NEW: the four special reactions, registered beside the reactions of the data of Illinois
    static void AddChemicalReactionsOfTranscriptionAndTranslation();
    // [MISSING STARTING COUNTS 2026-12] NEW: gives a starting number of copies to those kinds of particles which some reaction asks for as an
    // ingredient but which the data leaves with no copies at all. Gives back how many kinds were given copies.
    static UnsignedInt AddStartingCountsForSpeciesWhichAreAskedForByReactionsButHaveNoCopies();
    static UnsignedInt RaiseStartingCountsOfTheFourNucleotideTriphosphates();
    // [PROTEASE 2026-12] NEW: the two reactions which break a protein down into single amino acids, one at a time
    static void MakeSureTheKindOfProteinBeingBuiltIsRegisteredAndTheSettingAgrees();
    static void AddChemicalReactionsOfDigestionOfProteinsByProtease();
    static void ReadReactionsFromJSONFile(const std::string& FileName, bool ReadFromFile);
    void ReadReactionsFromXMLFile(const std::string& FileName);
    void ReadNewReactionsFromXMLFile(const std::string& FileName);
    void GetParticlesFromXMLFile(const boost::property_tree::ptree& ReactionsPropertyTreeXMLTreeElement);
    void GetNewParticlesFromXMLFile(const boost::property_tree::ptree& ReactionsPropertyTreeXMLTreeElement);
    void GetProteinsFromXMLFile(const boost::property_tree::ptree& ReactionsPropertyTreeXMLTreeElement);
    void GetNewProteinsFromXMLFile(const boost::property_tree::ptree& ReactionsPropertyTreeXMLTreeElement);
    void GetProperReactionsListFromXMLFile(const boost::property_tree::ptree& ReactionsPropertyTreeXMLTreeElement);
    void AddXMLChemicalReaction(ChemicalReaction& ReactionObject);
public:
    static void ReadGenes();
    static void PrintGenesFile();
    void PrintAllParticlesData();
public:
    void CheckHowManyParticleDataForGeneratorIsNotInParticleKindsAndAddThem(bool UpdateParticleKinds);
    static void CheckHowManyParticlesKindsHasCounterAtStartOfSimulationEquZeroAndAddThem(bool UpdateParticleKinds);
    static void ReadAndParseGenesFile(const std::string& FileName);
    void RemapProteinsNames(const std::string& ParticlesDirectory);
    void GetRemappingNamesForProteins(const std::string& ParticlesDirectory);
    void ParticlesDataFromParsedCSVStructure(const std::vector<std::vector<std::string>>& ParsedCSVFileStructure, UnsignedInt StartRow, UnsignedInt EndRow, UnsignedInt NameCol, SignedInt GeneCol, SignedInt AddedParticleCol, SignedInt CleanTranscriptionProductCol, SignedInt CounterCol, bool FromConcentration, bool IsProtein, UnsignedInt CounterParam, const std::string& NamePrefix, const std::string& Description, UnsignedInt s1, UnsignedInt s2, ParticlesTypes ParticleType);
public:
    void ReadCSVFiles(bool Read, const std::string& ParticlesDirectory);
    void ReadTSVFiles(bool Read, const std::string& ParticlesDirectory);
};

#endif
