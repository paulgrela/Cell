
#ifndef CELL_ENGINE_COMPLEXES_LOCATIONS_OF_GENOME_LOADER_H
#define CELL_ENGINE_COMPLEXES_LOCATIONS_OF_GENOME_LOADER_H

#include <string>
#include <vector>

#include "CellEngineTypes.h"

// [TRANSMEMBRANE 2026-12] NEW FILE
//
// WHY THIS FILE EXISTS
//
// SBML knows only compartments, and both Transmembrane and Membrane complexes end up in the compartment m, so the reactions file alone
// cannot tell a CHANNEL THAT CROSSES THE BILAYER from a protein that merely hangs off the membrane. That difference decides everything
// about transport: a potassium channel must have one end inside the cell and the other outside, or nothing can pass through it and the
// 124 transport reactions of the model have no geometric meaning at all.
//
// COMPLEXES_LOCATIONS_SYN3A.DAT carries the distinction, taken from Supplementary Data S1, which gives one of three locations for each of
// the 26 complexes:
//
//   transmembrane  14 complexes - KtrCD (potassium uptake), the ECF core and five ECF transporters (riboflavin, pyridoxal phosphate,
//                  5-formyl-THF, coenzyme A, nicotinate), the ABC transporters Pst (phosphate), ThiBPQ (thiamine), rnsBACD (nucleoside),
//                  Opp (oligopeptide) and sprmABC (spermine), the Sec translocon, and ATP synthase.
//                  These are placed ALONG THE RADIUS of the cell, from the inner face of the bilayer to the outer face.
//   membrane       3 complexes - Degradosome, Fak1, Fak2. They sit on the membrane without crossing it, in the peripheral layer.
//   cytoplasm      9 complexes - TopoIV, Gyrase, ExoVII, RNDR, RNAP, Ribosome, SMC, UvrABD, Dehydrogenase.
//
// HOW AN ORIENTATION IS EXPRESSED WITHOUT A ROTATION
//
// A particle of CellEngine holds a centre, a radius and a list of voxels, and NO rotation and no axis. None is needed: the list of voxels
// is the shape. A transmembrane complex is drawn as a line of voxels along the radius of the cell, so its orientation is implicit in where
// its voxels are, and which end faces out is simply which voxel lies at the greater distance from the centre of the cell.

enum class LocationOfComplexOfProteins : std::uint8_t
{
    Cytoplasm = 0,
    OnMembrane = 1,
    CrossingMembrane = 2
};

class ComplexOfProteinsFromTable
{
public:
    std::string NameOfComplex;
    std::string SpeciesIdStr;
    LocationOfComplexOfProteins Location{ LocationOfComplexOfProteins::Cytoplasm };
    UnsignedInt NumberOfCopiesAtStartOfCellCycle{};
    UnsignedInt NumberOfKindsOfSubunits{};
    UnsignedInt NumberOfCopiesOfSubunits{};
    std::string FunctionOfComplex;
public:
    [[nodiscard]] bool IsCrossingMembrane() const { return Location == LocationOfComplexOfProteins::CrossingMembrane; }
};

class StatisticsOfComplexesLocations
{
public:
    UnsignedInt NumberOfComplexesRead{};
    UnsignedInt NumberOfComplexesCrossingMembrane{};
    UnsignedInt NumberOfComplexesOnMembrane{};
    UnsignedInt NumberOfComplexesInCytoplasm{};
    UnsignedInt NumberOfLinesRejected{};
};

class CellEngineComplexesLocationsOfGenomeLoader
{
private:
    std::vector<ComplexOfProteinsFromTable> Complexes;
    StatisticsOfComplexesLocations Statistics;
private:
    [[nodiscard]] static LocationOfComplexOfProteins GetLocationFromString(const std::string& LocationStr);
    [[nodiscard]] static bool ReadOneComplexFromFields(const std::vector<std::string>& FieldsOfLine, ComplexOfProteinsFromTable& ComplexObject);
    void CountStatisticsOfOneComplex(const ComplexOfProteinsFromTable& ComplexObject);
public:
    bool ReadComplexesFromTableFile(const std::string& NameOfFileWithComplexes);
    // the kinds of particle which cross the bilayer, so the generator can place them along the radius instead of at a random point
    [[nodiscard]] std::vector<UniqueIdUInt32Type> GetParticlesKindsIdsOfComplexesCrossingMembrane() const;
    [[nodiscard]] bool IsParticleKindCrossingMembrane(UniqueIdUInt32Type ParticleKindId) const;
public:
    [[nodiscard]] const std::vector<ComplexOfProteinsFromTable>& GetComplexes() const { return Complexes; }
    [[nodiscard]] const StatisticsOfComplexesLocations& GetStatistics() const { return Statistics; }
};

inline CellEngineComplexesLocationsOfGenomeLoader ComplexesLocationsOfGenomeLoaderObject;

#endif
