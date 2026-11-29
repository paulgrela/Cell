
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_FORCE_FIELD_PARAMETERS_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_FORCE_FIELD_PARAMETERS_H

// Parameters of the interactions: properties of chemical elements, charges of chemical groups at the pH of the cytoplasm,
// constants of the structure based models and switches of the non-bonded interactions.

#include <cctype>
#include <cstring>
#include <string>
#include <string_view>

#include "CellEngineMolecularDynamicsSimulationTypes.h"

namespace CellEngineMDS
{
    // ---------------------------------------------------------------------------------------------------------------------------------
    // chemical elements
    // ---------------------------------------------------------------------------------------------------------------------------------
    struct ChemicalElementProperties
    {
        const char* Symbol;
        MDSRealType Mass;           // CellEngine structures have no hydrogen atoms, so the mass of C, N and O includes the average mass of the hydrogens bound to them ("united atoms")
        MDSRealType CovalentRadius; // used to find covalent bonds from distances; 0 for ions which make no covalent bonds
        MDSRealType Sigma;          // Lennard-Jones diameter of the united atom (AMBER / OPLS united atom like values)
        MDSRealType Epsilon;        // Lennard-Jones well depth
        std::uint32_t MaximalNumberOfBonds;
    };

    inline const ChemicalElementProperties& GetChemicalElementProperties(const ChemicalElement Element)
    {
        static const ChemicalElementProperties Table[static_cast<UnsignedInt>(ChemicalElement::NumberOfElements)] =
        {
            { "X", 14.0, 0.76, 3.50, 0.10, 4 },    // Unknown
            { "H", 1.008, 0.31, 2.00, 0.02, 1 },   // Hydrogen (normally absent)
            { "C", 13.5, 0.76, 3.75, 0.105, 4 },   // Carbon + on average 1.5 H
            { "N", 15.0, 0.71, 3.25, 0.17, 4 },    // Nitrogen + on average 1 H
            { "O", 16.2, 0.66, 3.00, 0.17, 2 },    // Oxygen + on average 0.2 H
            { "P", 30.97, 1.07, 3.74, 0.20, 5 },
            { "S", 32.5, 1.05, 3.60, 0.25, 4 },
            { "SE", 78.97, 1.20, 3.80, 0.29, 2 },
            { "MG", 24.305, 0.0, 2.00, 0.10, 0 },
            { "MN", 54.94, 0.0, 2.00, 0.10, 0 },
            { "FE", 55.85, 0.0, 2.00, 0.10, 0 },
            { "ZN", 65.38, 0.0, 2.00, 0.10, 0 },
            { "CA", 40.08, 0.0, 2.80, 0.10, 0 },
            { "K", 39.10, 0.0, 3.00, 0.10, 0 },
            { "NA", 22.99, 0.0, 2.60, 0.10, 0 },
            { "CL", 35.45, 0.0, 4.00, 0.10, 0 },
            { "CU", 63.55, 0.0, 2.00, 0.10, 0 },
            { "NI", 58.69, 0.0, 2.00, 0.10, 0 },
            { "CO", 58.93, 0.0, 2.00, 0.10, 0 },
            { "BEAD", 110.0, 0.0, 6.00, 0.20, 0 }  // one bead per residue (the real mass and size are computed for every bead)
        };
        return Table[static_cast<UnsignedInt>(Element)];
    }

    inline std::string MakeTrimmedUpperCaseName(const char* Name)
    {
        std::string Result;
        for (const char* Character = Name; *Character != 0; ++Character)
            if (std::isspace(static_cast<unsigned char>(*Character)) == 0)
                Result += static_cast<char>(std::toupper(static_cast<unsigned char>(*Character)));
        return Result;
    }

    inline ChemicalElement GetIonElementFromResidueName(const std::string_view ResidueName)
    {
        if (ResidueName == "MG") return ChemicalElement::Magnesium;
        if (ResidueName == "MN") return ChemicalElement::Manganese;
        if (ResidueName == "FE" || ResidueName == "FE2") return ChemicalElement::Iron;
        if (ResidueName == "ZN") return ChemicalElement::Zinc;
        if (ResidueName == "CA") return ChemicalElement::Calcium;
        if (ResidueName == "K") return ChemicalElement::Potassium;
        if (ResidueName == "NA") return ChemicalElement::Sodium;
        if (ResidueName == "CL") return ChemicalElement::Chlorine;
        if (ResidueName == "CU") return ChemicalElement::Copper;
        if (ResidueName == "NI") return ChemicalElement::Nickel;
        if (ResidueName == "CO") return ChemicalElement::Cobalt;
        return ChemicalElement::Unknown;
    }

    // CellEngineAtom stores only the name of the atom ("CA", "OD1", "OP1" ...) and the name of the residue, so the element is recognized from them:
    // a single-atom residue named like an ion is the ion (residue "CA" = calcium), otherwise the first letter of the atom name is the element (atom "CA" in residue "ALA" = carbon alpha)
    inline ChemicalElement DetermineChemicalElement(const std::string_view AtomName, const std::string_view ResidueName)
    {
        if (const ChemicalElement Ion = GetIonElementFromResidueName(ResidueName); Ion != ChemicalElement::Unknown && AtomName == ResidueName.substr(0, AtomName.size()))
            return Ion;
        if (ResidueName == "MSE" && AtomName == "SE")
            return ChemicalElement::Selenium;
        for (const char Character : AtomName)
        {
            if (std::isdigit(static_cast<unsigned char>(Character)) != 0)
                continue;
            switch (Character)
            {
                case 'C': return ChemicalElement::Carbon;
                case 'N': return ChemicalElement::Nitrogen;
                case 'O': return ChemicalElement::Oxygen;
                case 'P': return ChemicalElement::Phosphorus;
                case 'S': return ChemicalElement::Sulfur;
                case 'H': case 'D': return ChemicalElement::Hydrogen;
                default: return ChemicalElement::Unknown;
            }
        }
        return ChemicalElement::Unknown;
    }

    inline bool IsNucleicAcidResidueName(const std::string_view ResidueName)
    {
        return ResidueName == "A" || ResidueName == "C" || ResidueName == "G" || ResidueName == "U" || ResidueName == "T" || ResidueName == "DA" || ResidueName == "DC" || ResidueName == "DG" || ResidueName == "DT" || ResidueName == "DU" ||
               ResidueName == "ADE" || ResidueName == "CYT" || ResidueName == "GUA" || ResidueName == "URA" || ResidueName == "THY" || ResidueName == "RA" || ResidueName == "RC" || ResidueName == "RG" || ResidueName == "RU";
    }

    // backbone atoms of proteins and of nucleic acids (used to give backbone dihedral angles a larger weight than side chain ones)
    inline bool IsBackboneAtomName(const std::string_view AtomName)
    {
        return AtomName == "N" || AtomName == "CA" || AtomName == "C" || AtomName == "O" || AtomName == "OXT" || AtomName == "P" || AtomName == "OP1" || AtomName == "OP2" || AtomName == "O1P" || AtomName == "O2P" ||
               AtomName == "O5'" || AtomName == "C5'" || AtomName == "C4'" || AtomName == "C3'" || AtomName == "O3'" || AtomName == "O5*" || AtomName == "C5*" || AtomName == "C4*" || AtomName == "C3*" || AtomName == "O3*";
    }

    // Charge of an atom at the pH of the cytoplasm (about 7.4). Hydrogens are absent, so the whole charge of a chemical group is put on its heavy atoms:
    // carboxyl groups of Asp and Glu (-1), amino group of Lys (+1), guanidinium group of Arg (+1), phosphate groups of nucleic acids and nucleotides (-1 each), metal ions.
    // Histidine is neutral at this pH. Charges of chain ends are not assigned, because CellEngineAtom has no residue numbers and ends cannot be recognized reliably.
    inline MDSRealType GetFormalChargeOfAtom(const std::string_view AtomName, const std::string_view ResidueName, const ChemicalElement Element)
    {
        switch (Element)
        {
            case ChemicalElement::Magnesium: case ChemicalElement::Manganese: case ChemicalElement::Iron: case ChemicalElement::Zinc: case ChemicalElement::Calcium:
            case ChemicalElement::Copper: case ChemicalElement::Nickel: case ChemicalElement::Cobalt: return 2.0;
            case ChemicalElement::Potassium: case ChemicalElement::Sodium: return 1.0;
            case ChemicalElement::Chlorine: return -1.0;
            default: break;
        }
        if (ResidueName == "ASP" && (AtomName == "OD1" || AtomName == "OD2")) return -0.5;
        if (ResidueName == "GLU" && (AtomName == "OE1" || AtomName == "OE2")) return -0.5;
        if (ResidueName == "LYS" && AtomName == "NZ") return 1.0;
        if (ResidueName == "ARG" && (AtomName == "NH1" || AtomName == "NH2")) return 0.5;
        if (AtomName == "OP1" || AtomName == "OP2" || AtomName == "O1P" || AtomName == "O2P") return -0.5;
        if (ResidueName == "PO4" && Element == ChemicalElement::Oxygen) return -0.4;
        if (AtomName == "O1A" || AtomName == "O2A" || AtomName == "O1B" || AtomName == "O2B") return -0.5;
        if (AtomName == "O1G" || AtomName == "O2G" || AtomName == "O3G") return -2.0 / 3.0;
        return 0.0;
    }

    // ---------------------------------------------------------------------------------------------------------------------------------
    // STRUCTURE BASED MODEL WITH ALL HEAVY ATOMS
    // Functional form after Whitford, Noel, Gosavi, Schug, Sanbonmatsu, Onuchic, Proteins 75:430 (2009) - the model used for dynamics of the ribosome.
    // Every energy is a multiple of one energy unit E = EnergyUnitInUnitsOfThermalEnergy * kB * T. The sum of the energies of all native contacts and of all
    // flexible dihedral angles of a molecule equals (number of atoms) * E, which makes molecules of every size equally stable per atom.
    // ---------------------------------------------------------------------------------------------------------------------------------
    struct StructureBasedAllAtomModelParameters
    {
        MDSRealType EnergyUnitInUnitsOfThermalEnergy{ 2.0 };          // the molecule is simulated at half of its "folding temperature": native state stable, thermal fluctuations realistic
        MDSRealType BondForceConstantInEnergyUnits{ 100.0 };          // V = K (r - r0)^2          [E / A^2]   (value of Whitford et al.)
        MDSRealType AngleForceConstantInEnergyUnits{ 20.0 };          // V = K (theta - theta0)^2  [E / rad^2] (value of Whitford et al.)
        MDSRealType RingDihedralForceConstantInEnergyUnits{ 20.0 };   // stiff dihedrals around bonds that belong to rings, per central bond [E / rad^2]
        MDSRealType ImproperForceConstantInEnergyUnits{ 10.0 };       // keeps planarity and chirality of atoms with three bonded heavy atoms [E / rad^2]
        MDSRealType ContactToDihedralEnergyRatio{ 2.0 };
        MDSRealType BackboneToSideChainDihedralEnergyRatio{ 2.0 };
        MDSRealType NativeContactCutoffDistance{ 4.5 };               // two atoms are in contact in the native structure when they are closer than this [A]
        std::uint32_t MinimalResidueSeparationForNativeContact{ 3 };
        MDSRealType NonNativeRepulsionDistance{ 2.5 };                // V = 0.01 E (2.5 A / r)^12 between atoms of the same molecule that are not in native contact
        MDSRealType NonNativeRepulsionEnergyInEnergyUnits{ 0.01 };
        // an atom without covalent bonds inside a molecule (a bound metal ion) is tied to the atoms it touches by springs V = K (r - r0)^2 instead of native contacts,
        // so that a machine never loses its ions during a simulation [E / A^2]
        MDSRealType CoordinationSpringForceConstantInEnergyUnits{ 5.0 };
        bool DistributeParticleChargeOverAtomsWhenNoAtomChargeIsKnown{ true };
    };

    // ---------------------------------------------------------------------------------------------------------------------------------
    // STRUCTURE BASED MODEL WITH ONE BEAD PER RESIDUE (amino acid or nucleotide)
    // Functional form after Clementi, Nymeyer, Onuchic, J. Mol. Biol. 298:937 (2000). About 8-20 times fewer particles than heavy atoms and a 5-10 times longer time step.
    // ---------------------------------------------------------------------------------------------------------------------------------
    struct StructureBasedCoarseGrainedModelParameters
    {
        MDSRealType EnergyUnitInUnitsOfThermalEnergy{ 2.0 };
        MDSRealType BondForceConstantInEnergyUnits{ 100.0 };          // [E / A^2]
        MDSRealType AngleForceConstantInEnergyUnits{ 20.0 };          // [E / rad^2]
        MDSRealType DihedralEnergyInEnergyUnits{ 1.0 };               // V = E [(1 - cos d) + 0.5 (1 - cos 3d)], d = phi - phi0
        MDSRealType ContactEnergyInEnergyUnits{ 1.0 };                // V = e [5 (r0/r)^12 - 6 (r0/r)^10], e = this value * E for a molecule with the usual number of contacts
        // Folded proteins have about 2.7 native contacts per residue. Molecules with fewer contacts per bead (short double helices of DNA and RNA have about 1)
        // would be much less stable with the same energy per contact, so their contacts are made stronger: the sum of all contact energies is at least
        // ContactEnergyPerBeadInEnergyUnits * (number of beads) * E, but one contact is never stronger than MaximalContactEnergyInEnergyUnits * E.
        MDSRealType ContactEnergyPerBeadInEnergyUnits{ 2.7 };
        MDSRealType MaximalContactEnergyInEnergyUnits{ 3.0 };
        MDSRealType NativeContactCutoffDistanceBetweenHeavyAtoms{ 4.5 };
        MDSRealType NonNativeRepulsionDistance{ 4.0 };                // V = E (4 A / r)^12
        MDSRealType NonNativeRepulsionEnergyInEnergyUnits{ 1.0 };
        MDSRealType CoordinationSpringForceConstantInEnergyUnits{ 5.0 }; // springs that hold beads without bonds (ions, small ligands) [E / A^2]
        MDSRealType VolumeOfOneHeavyAtom{ 13.0 };                     // [A^3] bead diameter = diameter of the sphere with the volume of all heavy atoms of the residue
    };

    // ---------------------------------------------------------------------------------------------------------------------------------
    // non-bonded interactions
    // ---------------------------------------------------------------------------------------------------------------------------------
    enum class IntermolecularInteractionKind : std::uint32_t
    {
        PurelyRepulsive = 0, // atoms of different molecules only push each other away when they touch (Weeks-Chandler-Andersen form of the Lennard-Jones potential) - fastest
        LennardJones = 1     // repulsion and weak attraction; atom types read from a force field file always use this form
    };

    enum class ElectrostaticsModelKind : std::uint32_t
    {
        None = 0,
        DebyeHueckel = 1,               // V = C q1 q2 exp(-r / DebyeLength) / (eps r)       water = dielectric constant, dissolved ions = screening; recommended
        DistanceDependentDielectric = 2 // V = C q1 q2 exp(-r / DebyeLength) / (s r * r)     eps = s * r, classical cheap water model for force fields with partial charges
    };

    struct NonbondedParameters
    {
        IntermolecularInteractionKind IntermolecularInteraction{ IntermolecularInteractionKind::PurelyRepulsive };
        MDSRealType IntermolecularEpsilonScale{ 1.0 };        // multiplies the depth of the well between atoms of different molecules
        MDSRealType LennardJonesCutoff{ 10.0 };               // used by attractive Lennard-Jones interactions
        MDSRealType NeighborListSkin{ 1.5 };                  // lists of neighbors are built with cutoff + skin and are rebuilt when an atom moved more than skin / 2
        MDSRealType SoftCoreInnerDistanceFraction{ 0.7 };     // below 0.7 sigma the repulsion continues as a straight line - forces stay finite even if atoms overlap at the start
        ElectrostaticsModelKind Electrostatics{ ElectrostaticsModelKind::DebyeHueckel };
        MDSRealType ElectrostaticsCutoff{ 0.0 };              // 0 = automatic: ElectrostaticsCutoffInDebyeLengths Debye lengths (limited to 10-40 A); 16 A without screening
        // at 2 Debye lengths (15.8 A in the cell) two unit charges interact with 0.06 kT - below the accuracy of the model; 3 costs about 3 times more
        MDSRealType ElectrostaticsCutoffInDebyeLengths{ 2.0 };
        MDSRealType DielectricConstantOverride{ 0.0 };        // 0 = dielectric constant of the cell environment
        MDSRealType DistanceDependentDielectricSlope{ 4.0 };  // eps = 4 r
        bool ScreenChargesByDissolvedIons{ true };
        bool UseCutoffs{ true };                              // false = every pair of atoms interacts (only for tests on small molecules)
        MDSRealType MinimalDistanceForElectrostatics{ 1.0 };
        ConfinementBox Confinement{};
    };
}

#endif
