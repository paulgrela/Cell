
#include <fstream>
#include <sstream>

#include "CellEngineParticlesKindsManager.h"
#include "CellEngineComplexesLocationsOfGenomeLoader.h"

using namespace std;

// [TRANSMEMBRANE 2026-12] NEW FILE - see the header for why the location of a complex cannot travel in the reactions file.

namespace
{
    vector<string> SplitLineIntoFieldsOfTable(const string& LineOfFile, const char Separator)
    {
        vector<string> FieldsOfLine;
        FieldsOfLine.reserve(7);

        string FieldOfLine;
        istringstream StreamOfLine(LineOfFile);

        while (getline(StreamOfLine, FieldOfLine, Separator))
            FieldsOfLine.emplace_back(FieldOfLine);

        return FieldsOfLine;
    }
}

LocationOfComplexOfProteins CellEngineComplexesLocationsOfGenomeLoader::GetLocationFromString(const string& LocationStr)
{
    if (LocationStr == "transmembrane")
        return LocationOfComplexOfProteins::CrossingMembrane;
    if (LocationStr == "membrane")
        return LocationOfComplexOfProteins::OnMembrane;

    return LocationOfComplexOfProteins::Cytoplasm;
}

bool CellEngineComplexesLocationsOfGenomeLoader::ReadOneComplexFromFields(const vector<string>& FieldsOfLine, ComplexOfProteinsFromTable& ComplexObject)
{
    constexpr UnsignedInt NumberOfFieldsOfOneComplex = 7;

    if (FieldsOfLine.size() < NumberOfFieldsOfOneComplex)
        return false;

    try
    {
        ComplexObject.NameOfComplex = FieldsOfLine[0];
        ComplexObject.SpeciesIdStr = FieldsOfLine[1];
        ComplexObject.Location = GetLocationFromString(FieldsOfLine[2]);
        ComplexObject.NumberOfCopiesAtStartOfCellCycle = stoull(FieldsOfLine[3]);
        ComplexObject.NumberOfKindsOfSubunits = stoull(FieldsOfLine[4]);
        ComplexObject.NumberOfCopiesOfSubunits = stoull(FieldsOfLine[5]);
        ComplexObject.FunctionOfComplex = FieldsOfLine[6];
    }
    catch (const exception&)
    {
        return false;
    }

    return true;
}

void CellEngineComplexesLocationsOfGenomeLoader::CountStatisticsOfOneComplex(const ComplexOfProteinsFromTable& ComplexObject)
{
    Statistics.NumberOfComplexesRead++;

    switch (ComplexObject.Location)
    {
        case LocationOfComplexOfProteins::CrossingMembrane : Statistics.NumberOfComplexesCrossingMembrane++; break;
        case LocationOfComplexOfProteins::OnMembrane : Statistics.NumberOfComplexesOnMembrane++; break;

        default : Statistics.NumberOfComplexesInCytoplasm++; break;
    }
}

bool CellEngineComplexesLocationsOfGenomeLoader::ReadComplexesFromTableFile(const string& NameOfFileWithComplexes)
{
    Complexes.clear();
    Statistics = StatisticsOfComplexesLocations{};

    ifstream FileWithComplexes(NameOfFileWithComplexes);
    if (FileWithComplexes.is_open() == false)
        return false;

    string LineOfFile;

    while (getline(FileWithComplexes, LineOfFile))
    {
        while (LineOfFile.empty() == false && (LineOfFile.back() == '\r' || LineOfFile.back() == '\n'))
            LineOfFile.pop_back();

        if (LineOfFile.empty() == true || LineOfFile[0] == '#' || LineOfFile.compare(0, 7, "complex") == 0)
            continue;

        ComplexOfProteinsFromTable ComplexObject;

        if (ReadOneComplexFromFields(SplitLineIntoFieldsOfTable(LineOfFile, '\t'), ComplexObject) == false)
        {
            Statistics.NumberOfLinesRejected++;

            continue;
        }

        CountStatisticsOfOneComplex(ComplexObject);

        Complexes.emplace_back(std::move(ComplexObject));
    }

    LoggersManagerObject.Log(STREAM("LOCATIONS OF COMPLEXES READ = " << Statistics.NumberOfComplexesRead << ": crossing the membrane = " << Statistics.NumberOfComplexesCrossingMembrane << ", on the membrane = " << Statistics.NumberOfComplexesOnMembrane << ", in the cytoplasm = " << Statistics.NumberOfComplexesInCytoplasm << ", lines rejected = " << Statistics.NumberOfLinesRejected));

    return Complexes.empty() == false;
}

vector<UniqueIdUInt32Type> CellEngineComplexesLocationsOfGenomeLoader::GetParticlesKindsIdsOfComplexesCrossingMembrane() const
{
    vector<UniqueIdUInt32Type> ParticlesKindsIdsCrossingMembrane;

    for (const auto& ComplexObject : Complexes)
    {
        if (ComplexObject.IsCrossingMembrane() == false)
            continue;

        if (const auto ParticleKindObject = ParticlesKindsManagerObject.GetParticleKindFromStrId(ComplexObject.SpeciesIdStr); ParticleKindObject.has_value() == true)
            ParticlesKindsIdsCrossingMembrane.emplace_back(ParticleKindObject.value().ParticleKindId);
    }

    return ParticlesKindsIdsCrossingMembrane;
}

bool CellEngineComplexesLocationsOfGenomeLoader::IsParticleKindCrossingMembrane(const UniqueIdUInt32Type ParticleKindId) const
{
    for (const auto ParticleKindIdCrossingMembrane : GetParticlesKindsIdsOfComplexesCrossingMembrane())
        if (ParticleKindIdCrossingMembrane == ParticleKindId)
            return true;

    return false;
}
