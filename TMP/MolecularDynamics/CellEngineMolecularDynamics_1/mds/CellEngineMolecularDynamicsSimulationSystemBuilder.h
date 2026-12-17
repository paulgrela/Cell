
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_SYSTEM_BUILDER_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_SYSTEM_BUILDER_H

// BUILDING THE DESCRIPTION OF INTERACTIONS ("TOPOLOGY") FROM CELLENGINE PARTICLES
//
// CellEngine particles are lists of heavy atoms with names and positions. They contain no hydrogens, no list of bonds and no force field parameters.
// MolecularDynamicsSystemBuilder turns them into a MolecularDynamicsSystem in one of four ways:
//
//   StructureBasedAllHeavyAtoms     - bonds are found from distances between atoms; angles, dihedral angles and "native contacts" (pairs of atoms that touch in the
//                                     structure) are built from the bonds and distances; the structure given by the cell IS the minimum of the energy.
//                                     Nothing has to be prepared by other programs. Default.
//   StructureBasedOneBeadPerResidue - the same idea with one particle per amino acid or nucleotide; for the largest machines and the longest times.
//   ForceFieldFromFile              - for particle kinds for which a classical force field topology (AMBER "prmtop" file made by tleap, ParmEd, ACPYPE ...) was
//                                     registered: the bonded and non-bonded parameters and the hydrogens come from the file.
//   RigidBody                       - no internal interactions at all; every molecule is one rigid body (used by the rigid body simulation).
//
// BOUND IONS AND SMALL LIGANDS: an atom (or bead) of a molecule that has no covalent bond - a metal ion inside an enzyme - is tied by springs to the atoms it
// touches in the native structure. Native contacts alone are weak (about 0.5 kT each) and such ions would leave the molecule after some nanoseconds.
//
// THE NATIVE STRUCTURE IS REMEMBERED PER PARTICLE KIND. The first time a particle of some kind is seen (or when RegisterReferenceStructureForParticleKind is
// called with the atoms of the ParticleKind) its internal geometry is stored as "native". Every later simulation of any particle of that kind uses the same native
// geometry, so repeated local simulations do not slowly deform molecules (if the current shape were taken as native each time, every run would accept the
// deformation made by the previous one).

#include <map>
#include <mutex>
#include <tuple>
#include <memory>
#include <string>
#include <vector>

#include "CellEngineMolecularDynamicsSimulationTypes.h"
#include "CellEngineMolecularDynamicsSimulationParticlesProvider.h"
#include "CellEngineMolecularDynamicsSimulationForceFieldParameters.h"
#include "CellEngineMolecularDynamicsSimulationEnvironmentConstants.h"

namespace CellEngineMDS
{
    // interactions of one molecule with atoms numbered from 0; copied (with shifted atom numbers) into the system for every molecule of this kind
    struct MoleculeTemplate
    {
        MoleculeModelKind Model{ MoleculeModelKind::StructureBasedAllHeavyAtoms };
        AtomIndexType NumberOfAtoms{ 0 };       // atoms or beads that are simulated
        AtomIndexType NumberOfSourceAtoms{ 0 }; // atoms of the CellEngine particles
        std::vector<ChemicalElement> Elements;
        std::vector<MDSRealType> Masses, Charges;
        std::vector<std::uint16_t> NonbondedTypes;
        std::vector<AtomIndexType> SourceAtomOfAtom;       // number of the atom in the CellEngine particles or NoAtomIndex
        std::vector<MDSRealType> SourceAtomMasses;
        IndexLists SourceAtomsOfBeads;                     // one bead per residue model only
        std::vector<Vector3> ReferencePositions;           // force field model: positions from the coordinates file (used to place hydrogens)
        std::vector<HarmonicBondTerm> Bonds;
        std::vector<HarmonicAngleTerm> Angles;
        std::vector<PeriodicDihedralTerm> PeriodicDihedrals;
        std::vector<HarmonicDihedralTerm> HarmonicDihedrals;
        std::vector<NativeContactTerm> NativeContacts;
        std::vector<ScaledPairTerm> ScaledPairs;
        std::vector<std::pair<AtomIndexType, AtomIndexType>> ExcludedPairs;
        MDSRealType IntramolecularRepulsionSigma{ 0 }, IntramolecularRepulsionEpsilon{ 0 };
    };

    // classical force field description of one molecule read from AMBER files
    struct ForceFieldMoleculeTopology
    {
        std::string SourceFileName;
        std::vector<std::string> AtomNames, ResidueNamesOfAtoms;
        std::vector<MDSRealType> Charges, Masses;
        std::vector<std::uint8_t> IsHydrogen;
        std::vector<std::uint32_t> LocalTypes;
        std::uint32_t NumberOfTypes{ 0 };
        std::vector<MDSRealType> ACoefficients, BCoefficients; // NumberOfTypes x NumberOfTypes: V = A / r^12 - B / r^6
        std::vector<HarmonicBondTerm> Bonds;
        std::vector<HarmonicAngleTerm> Angles;
        std::vector<PeriodicDihedralTerm> PeriodicDihedrals;
        std::vector<ScaledPairTerm> ScaledPairs;
        std::vector<std::pair<AtomIndexType, AtomIndexType>> ExcludedPairs;
        std::vector<Vector3> ReferencePositions;

        [[nodiscard]] UnsignedInt GetNumberOfAtoms() const { return Charges.size(); }
        [[nodiscard]] UnsignedInt GetNumberOfHeavyAtoms() const;
    };

    // Reads an AMBER topology file (prmtop / parm7) and a coordinates file (inpcrd / rst7, text format) of ONE molecule.
    // Supported: bonds, angles, proper and improper dihedrals, Lennard-Jones 12-6, charges, exclusions and scaled 1-4 interactions (AMBER protein, nucleic acid,
    // lipid and GAFF force fields). Not supported and reported as an error: CHARMM-specific terms (Urey-Bradley, CMAP), 10-12 terms, periodic boxes are ignored.
    std::shared_ptr<ForceFieldMoleculeTopology> ReadForceFieldTopologyFromAmberFiles(const std::string& TopologyFileName, const std::string& CoordinatesFileName);

    // atoms from the ATOM and HETATM lines of a PDB file (for tests and for reference structures)
    std::vector<AtomInputData> ReadAtomsFromPDBFile(const std::string& FileName, bool SkipWater = true, bool SkipHydrogens = true, const std::string& OnlyChain = "");

    // The best rotation and shift (least squares) that put the points From onto the points To: To[i] ~ CenterTo + Rotation.Rotate(From[i] - CenterFrom).
    // Returns the root mean square deviation after the superposition.
    MDSRealType ComputeBestSuperposition(const std::vector<Vector3>& From, const std::vector<Vector3>& To, Quaternion& Rotation, Vector3& CenterFrom, Vector3& CenterTo);

    class MolecularDynamicsSystemBuilder
    {
    public:
        StructureBasedAllAtomModelParameters AllAtomModelParameters;
        StructureBasedCoarseGrainedModelParameters CoarseGrainedModelParameters;
    public:
        explicit MolecularDynamicsSystemBuilder(const CellEnvironment& EnvironmentParam) : Environment(EnvironmentParam)
        {
        }
    public:
        // particles of this kind will be simulated with the classical force field read from files whenever the model StructureBasedAllHeavyAtoms is requested
        void RegisterForceFieldTopologyForParticleKind(UnsignedInt ParticleKindId, std::shared_ptr<const ForceFieldMoleculeTopology> Topology);
        // native structure of a particle kind, normally ParticleKind::ListOfAtoms converted to AtomInputData; without it the first particle of the kind that is seen is used
        void RegisterReferenceStructureForParticleKind(UnsignedInt ParticleKindId, std::vector<AtomInputData> Atoms);
        void ForgetAllRememberedStructures();
    public:
        // RequestedModel: StructureBasedAllHeavyAtoms, StructureBasedOneBeadPerResidue or RigidBody
        [[nodiscard]] std::shared_ptr<MolecularDynamicsSystem> BuildSystem(const IParticlesProvider& Provider, MoleculeModelKind RequestedModel);
        // writes the positions of atoms of all mobile molecules back to the particles and recomputes the centers of the particles;
        // one bead per residue model: the atoms of a residue are moved and rotated as a rigid group together with their bead and its surroundings
        static void WritePositionsBackToParticles(MolecularDynamicsSystem& System, IParticlesProvider& Provider);
    private:
        struct TemplateKey
        {
            UnsignedInt KindId;
            UnsignedInt NumberOfSourceAtoms;
            MoleculeModelKind Model;
            bool operator<(const TemplateKey& Other) const
            {
                return std::tie(KindId, NumberOfSourceAtoms, Model) < std::tie(Other.KindId, Other.NumberOfSourceAtoms, Other.Model);
            }
        };
    private:
        std::uint16_t GetOrAddGenericNonbondedType(MDSRealType Sigma, MDSRealType Epsilon);
        std::uint16_t GetOrAddForceFieldTypes(const ForceFieldMoleculeTopology& Topology);
        std::shared_ptr<const MoleculeTemplate> BuildTemplate(const std::vector<AtomInputData>& Atoms, const std::vector<UnsignedInt>& ParticlesStarts, const std::vector<MDSRealType>& ParticlesCharges, const std::vector<bool>& ParticlesChargesKnown, MoleculeModelKind Model);
        std::shared_ptr<const MoleculeTemplate> BuildTemplateFromForceField(const ForceFieldMoleculeTopology& Topology, UnsignedInt NumberOfSourceAtoms);
    private:
        CellEnvironment Environment;
        std::mutex Mutex;
        std::map<TemplateKey, std::shared_ptr<const MoleculeTemplate>> RememberedTemplates;
        std::map<UnsignedInt, std::vector<AtomInputData>> ReferenceStructures;
        std::map<UnsignedInt, std::shared_ptr<const ForceFieldMoleculeTopology>> ForceFieldTopologies;
        std::map<const ForceFieldMoleculeTopology*, std::uint16_t> FirstTypeOfForceFieldTopology;
        std::vector<NonbondedTypeDescription> NonbondedTypesDescriptions;
        std::vector<ForceFieldSourceLennardJonesTable> ForceFieldSources;
    };
}

#endif
