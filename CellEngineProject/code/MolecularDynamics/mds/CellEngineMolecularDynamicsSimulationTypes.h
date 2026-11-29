
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_TYPES_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_TYPES_H

// Basic types of the local molecular dynamics module of CellEngine.
//
// UNITS USED EVERYWHERE IN THIS MODULE (the same as CellEngine coordinates and as AMBER):
//   length  - angstrom (A)            energy - kcal/mol
//   mass    - atomic mass unit (amu)  time   - picosecond (ps)
//   charge  - elementary charge (e)   angle  - radian
// With these units acceleration [A/ps^2] = force [kcal/mol/A] / mass [amu] * 418.4

#include <cmath>
#include <array>
#include <limits>
#include <string>
#include <vector>
#include <cstdint>
#include <stdexcept>

// the same aliases as in CellEngineTypes.h (repeating an identical alias is legal C++), so that this module compiles also without the rest of CellEngine
using SignedInt = std::int64_t;
using UnsignedInt = std::uint64_t;
using MDSRealType = double;

namespace CellEngineMDS
{
    using AtomIndexType = std::uint32_t;
    inline constexpr AtomIndexType NoAtomIndex = std::numeric_limits<AtomIndexType>::max();

    namespace Units
    {
        inline constexpr MDSRealType Pi = 3.14159265358979323846;
        inline constexpr MDSRealType BoltzmannConstantInKcalPerMolPerKelvin = 0.00198720425864083;
        inline constexpr MDSRealType CoulombConstantInKcalAngstromPerMolPerChargeSquared = 332.0637133;
        inline constexpr MDSRealType AccelerationFromForceDividedByMass = 418.4;
        inline constexpr MDSRealType BoltzmannConstantInJoulesPerKelvin = 1.380649e-23;
        inline constexpr MDSRealType AvogadroConstant = 6.02214076e23;
        inline constexpr MDSRealType ElementaryChargeInCoulombs = 1.602176634e-19;
        inline constexpr MDSRealType VacuumPermittivityInFaradsPerMeter = 8.8541878128e-12;
        inline constexpr MDSRealType AmberChargeScalingFactor = 18.2223;
    }

    struct Vector3
    {
        MDSRealType X{ 0 }, Y{ 0 }, Z{ 0 };

        constexpr Vector3() = default;
        constexpr Vector3(const MDSRealType XParam, const MDSRealType YParam, const MDSRealType ZParam) : X(XParam), Y(YParam), Z(ZParam)
        {
        }
        constexpr Vector3 operator+(const Vector3& V) const { return { X + V.X, Y + V.Y, Z + V.Z }; }
        constexpr Vector3 operator-(const Vector3& V) const { return { X - V.X, Y - V.Y, Z - V.Z }; }
        constexpr Vector3 operator-() const { return { -X, -Y, -Z }; }
        constexpr Vector3 operator*(const MDSRealType S) const { return { X * S, Y * S, Z * S }; }
        constexpr Vector3 operator/(const MDSRealType S) const { return { X / S, Y / S, Z / S }; }
        constexpr Vector3& operator+=(const Vector3& V) { X += V.X; Y += V.Y; Z += V.Z; return *this; }
        constexpr Vector3& operator-=(const Vector3& V) { X -= V.X; Y -= V.Y; Z -= V.Z; return *this; }
        constexpr Vector3& operator*=(const MDSRealType S) { X *= S; Y *= S; Z *= S; return *this; }
    };

    static_assert(sizeof(Vector3) == 3 * sizeof(MDSRealType), "Vector3 must be 3 packed real numbers because arrays of Vector3 are sent by MPI as arrays of MPI_DOUBLE");

    constexpr Vector3 operator*(const MDSRealType S, const Vector3& V) { return { V.X * S, V.Y * S, V.Z * S }; }
    constexpr MDSRealType Dot(const Vector3& A, const Vector3& B) { return A.X * B.X + A.Y * B.Y + A.Z * B.Z; }
    constexpr Vector3 Cross(const Vector3& A, const Vector3& B) { return { A.Y * B.Z - A.Z * B.Y, A.Z * B.X - A.X * B.Z, A.X * B.Y - A.Y * B.X }; }
    constexpr MDSRealType LengthSquared(const Vector3& A) { return Dot(A, A); }
    inline MDSRealType Length(const Vector3& A) { return std::sqrt(Dot(A, A)); }

    // unit quaternion describing the orientation of a rigid body
    struct Quaternion
    {
        MDSRealType W{ 1 }, X{ 0 }, Y{ 0 }, Z{ 0 };

        void Normalize()
        {
            const MDSRealType Norm = std::sqrt(W * W + X * X + Y * Y + Z * Z);
            W /= Norm; X /= Norm; Y /= Norm; Z /= Norm;
        }
        [[nodiscard]] Vector3 Rotate(const Vector3& V) const
        {
            const Vector3 U{ X, Y, Z };
            const Vector3 T = 2.0 * Cross(U, V);
            return V + W * T + Cross(U, T);
        }
        [[nodiscard]] Quaternion Conjugate() const { return { W, -X, -Y, -Z }; }
    };

    static_assert(sizeof(Quaternion) == 4 * sizeof(MDSRealType));

    inline Quaternion Multiply(const Quaternion& A, const Quaternion& B)
    {
        return { A.W * B.W - A.X * B.X - A.Y * B.Y - A.Z * B.Z, A.W * B.X + A.X * B.W + A.Y * B.Z - A.Z * B.Y, A.W * B.Y - A.X * B.Z + A.Y * B.W + A.Z * B.X, A.W * B.Z + A.X * B.Y - A.Y * B.X + A.Z * B.W };
    }

    // rotation by the angle |RotationVector| around the axis RotationVector
    inline Quaternion QuaternionFromRotationVector(const Vector3& RotationVector)
    {
        const MDSRealType Angle = Length(RotationVector);
        if (Angle < 1e-12)
        {
            Quaternion Result{ 1.0, 0.5 * RotationVector.X, 0.5 * RotationVector.Y, 0.5 * RotationVector.Z };
            Result.Normalize();
            return Result;
        }
        const MDSRealType S = std::sin(0.5 * Angle) / Angle;
        return { std::cos(0.5 * Angle), S * RotationVector.X, S * RotationVector.Y, S * RotationVector.Z };
    }

    // angle 1-2-3 in radians (atom 2 is the vertex)
    inline MDSRealType ComputeAngleBetweenThreeAtoms(const Vector3& Position1, const Vector3& Position2, const Vector3& Position3)
    {
        const Vector3 A = Position1 - Position2, B = Position3 - Position2;
        MDSRealType Cosine = Dot(A, B) / std::sqrt(LengthSquared(A) * LengthSquared(B));
        Cosine = Cosine > 1.0 ? 1.0 : (Cosine < -1.0 ? -1.0 : Cosine);
        return std::acos(Cosine);
    }

    // dihedral angle 1-2-3-4 in radians in (-pi, pi], IUPAC convention: 0 = cis, pi = trans, positive when bond 3-4 is rotated clockwise
    // relative to bond 2-1 while looking from atom 2 to atom 3. The force computation uses exactly the same formula.
    inline MDSRealType ComputeDihedralAngle(const Vector3& Position1, const Vector3& Position2, const Vector3& Position3, const Vector3& Position4)
    {
        const Vector3 F = Position1 - Position2, G = Position2 - Position3, H = Position4 - Position3;
        const Vector3 A = Cross(F, G), B = Cross(H, G);
        return std::atan2(Dot(Cross(B, A), G) / Length(G), Dot(A, B));
    }

    inline MDSRealType WrapAngleToMinusPiPlusPi(MDSRealType Angle)
    {
        while (Angle > Units::Pi) Angle -= 2.0 * Units::Pi;
        while (Angle <= -Units::Pi) Angle += 2.0 * Units::Pi;
        return Angle;
    }

    enum class ChemicalElement : std::uint8_t
    {
        Unknown = 0, Hydrogen, Carbon, Nitrogen, Oxygen, Phosphorus, Sulfur, Selenium, Magnesium, Manganese, Iron, Zinc, Calcium, Potassium, Sodium, Chlorine, Copper, Nickel, Cobalt, CoarseGrainedBead, NumberOfElements
    };

    enum class MoleculeModelKind : std::uint8_t
    {
        StructureBasedAllHeavyAtoms = 0,
        StructureBasedOneBeadPerResidue = 1,
        ForceFieldFromFile = 2,
        RigidBody = 3
    };

    enum class ParticleRoleInSimulation : std::uint8_t
    {
        Mobile = 0,
        FrozenEnvironment = 1
    };

    // ---------------------------------------------------------------------------------------------------------------------------------
    // interaction terms; all harmonic terms use the AMBER convention V = K * x^2 (there is no 1/2 in front)
    // ---------------------------------------------------------------------------------------------------------------------------------

    struct HarmonicBondTerm // V = K (r - r0)^2
    {
        AtomIndexType Atom1, Atom2;
        MDSRealType EquilibriumLength, ForceConstant;
    };

    struct HarmonicAngleTerm // V = K (theta - theta0)^2, Atom2 is the central atom
    {
        AtomIndexType Atom1, Atom2, Atom3;
        MDSRealType EquilibriumAngle, ForceConstant;
    };

    struct PeriodicDihedralTerm // V = K [1 + cos(n phi - phase)]
    {
        AtomIndexType Atom1, Atom2, Atom3, Atom4;
        MDSRealType ForceConstant, Phase;
        std::int32_t Periodicity;
        // 1 = the term is switched off smoothly when one of the angles 1-2-3 or 2-3-4 becomes straight (between 160 and 175 degrees). A dihedral angle is not
        // defined for three atoms on one line and its force would grow without limit there. Needed by the one bead per residue model, where chains are flexible.
        std::int32_t SwitchOffNearStraightAngles{ 0 };
    };

    struct HarmonicDihedralTerm // V = K d^2, d = (phi - phi0) wrapped to (-pi, pi]
    {
        AtomIndexType Atom1, Atom2, Atom3, Atom4;
        MDSRealType EquilibriumAngle, ForceConstant;
    };

    enum class ContactPotentialKind : std::uint32_t
    {
        LennardJones12_6 = 0, // V = e [(r0/r)^12 - 2 (r0/r)^6]     - all heavy atoms structure based model
        LennardJones12_10 = 1 // V = e [5 (r0/r)^12 - 6 (r0/r)^10]  - one bead per residue model
    };

    struct NativeContactTerm
    {
        AtomIndexType Atom1, Atom2;
        MDSRealType EquilibriumDistance, WellDepth;
        ContactPotentialKind Kind;
        std::uint32_t Padding{ 0 };
    };

    struct ScaledPairTerm // "1-4" pair of a classical force field: V = C12 / r^12 - C6 / r^6 + ChargeProduct * u(r)
    {
        AtomIndexType Atom1, Atom2;
        MDSRealType C12, C6, ChargeProduct;
    };

    // compressed lists: the items of object i are Items[Start[i]] ... Items[Start[i + 1] - 1]
    struct IndexLists
    {
        std::vector<UnsignedInt> Start;
        std::vector<AtomIndexType> Items;

        [[nodiscard]] UnsignedInt Begin(const UnsignedInt Index) const { return Start[Index]; }
        [[nodiscard]] UnsignedInt End(const UnsignedInt Index) const { return Start[Index + 1]; }
    };

    // description of one kind of atom for non-bonded interactions between molecules (and inside molecules described by a force field file)
    struct NonbondedTypeDescription
    {
        MDSRealType Sigma{ 3.5 };            // distance at which the Lennard-Jones potential is zero
        MDSRealType Epsilon{ 0.1 };          // depth of the Lennard-Jones well
        std::int32_t ForceFieldSource{ -1 }; // -1: generic (element or bead) type; >= 0 index of the force field file the type comes from
        std::int32_t LocalTypeInForceFieldSource{ -1 };
    };

    // exact Lennard-Jones coefficients between types read from one force field file
    struct ForceFieldSourceLennardJonesTable
    {
        std::uint32_t NumberOfTypes{ 0 };
        std::vector<MDSRealType> ACoefficients; // NumberOfTypes x NumberOfTypes
        std::vector<MDSRealType> BCoefficients;
    };

    struct MoleculeDescription
    {
        AtomIndexType FirstAtom{ 0 };
        AtomIndexType NumberOfAtoms{ 0 };
        std::uint32_t FirstParticleInProvider{ 0 };   // a molecule is built from NumberOfParticlesInProvider consecutive entries of ParticlesOfMolecules
        std::uint32_t NumberOfParticlesInProvider{ 0 };
        MoleculeModelKind Model{ MoleculeModelKind::StructureBasedAllHeavyAtoms };
        std::uint8_t Frozen{ 0 };
        std::uint8_t Padding[2]{};
    };

    // where an atom of the simulation comes from (to write positions back to CellEngine particles)
    struct AtomSourceReference
    {
        std::uint32_t ParticleIndexInProvider{ 0 };
        AtomIndexType AtomIndexInParticle{ NoAtomIndex }; // NoAtomIndex: the atom does not exist in the CellEngine particle (hydrogen added by a force field, or a bead)
    };

    // ---------------------------------------------------------------------------------------------------------------------------------
    // complete description of what is simulated; plain arrays so that it is fast, simple to split between threads and simple to send by MPI
    // ---------------------------------------------------------------------------------------------------------------------------------
    struct MolecularDynamicsSystem
    {
        // state
        std::vector<Vector3> Positions;
        std::vector<Vector3> Velocities;
        // per atom constants
        std::vector<MDSRealType> Masses;
        std::vector<MDSRealType> Charges;
        std::vector<std::uint16_t> NonbondedTypes;
        std::vector<std::uint8_t> Frozen;
        std::vector<ChemicalElement> Elements;
        std::vector<std::uint32_t> MoleculeOfAtom;
        std::vector<AtomSourceReference> Sources;
        // molecules
        std::vector<MoleculeDescription> Molecules;
        std::vector<std::uint32_t> ParticlesOfMolecules;
        // non-bonded types
        std::vector<NonbondedTypeDescription> NonbondedTypesDescriptions;
        std::vector<ForceFieldSourceLennardJonesTable> ForceFieldSources;
        // per molecule: repulsion V = Epsilon (Sigma / r)^12 between atoms of the same molecule that are neither excluded nor in native contact (structure based models);
        // Epsilon = 0 means that atoms of this molecule interact through their non-bonded types (molecules described by a force field file)
        std::vector<MDSRealType> IntramolecularRepulsionSigma;
        std::vector<MDSRealType> IntramolecularRepulsionEpsilon;
        // bonded interactions
        std::vector<HarmonicBondTerm> Bonds;
        std::vector<HarmonicAngleTerm> Angles;
        std::vector<PeriodicDihedralTerm> PeriodicDihedrals;
        std::vector<HarmonicDihedralTerm> HarmonicDihedrals;
        std::vector<NativeContactTerm> NativeContacts;
        std::vector<ScaledPairTerm> ScaledPairs;
        // pairs of atoms of the same molecule that have no generic non-bonded interaction (sorted for every atom)
        IndexLists Exclusions;
        // one bead per residue model: atoms of the CellEngine particles represented by every bead and positions of beads when the system was built
        IndexLists SourceAtomsOfBeads;         // Items are indexes into BeadSourceAtoms
        std::vector<AtomSourceReference> BeadSourceAtoms;
        std::vector<Vector3> PositionsWhenBuilt;
        // structure based energy unit used when the system was built (kcal/mol), for information
        MDSRealType StructureBasedEnergyUnit{ 0 };

        [[nodiscard]] UnsignedInt GetNumberOfAtoms() const { return Positions.size(); }
        [[nodiscard]] UnsignedInt GetNumberOfMolecules() const { return Molecules.size(); }
    };

    struct PotentialEnergyTerms
    {
        MDSRealType Bonds{ 0 }, Angles{ 0 }, PeriodicDihedrals{ 0 }, HarmonicDihedrals{ 0 }, NativeContacts{ 0 }, ScaledPairs{ 0 }, ShortRangeNonbonded{ 0 }, Electrostatics{ 0 }, Confinement{ 0 };

        static constexpr UnsignedInt NumberOfTerms = 9;

        [[nodiscard]] MDSRealType Total() const { return Bonds + Angles + PeriodicDihedrals + HarmonicDihedrals + NativeContacts + ScaledPairs + ShortRangeNonbonded + Electrostatics + Confinement; }
        PotentialEnergyTerms& operator+=(const PotentialEnergyTerms& Other)
        {
            Bonds += Other.Bonds; Angles += Other.Angles; PeriodicDihedrals += Other.PeriodicDihedrals; HarmonicDihedrals += Other.HarmonicDihedrals; NativeContacts += Other.NativeContacts;
            ScaledPairs += Other.ScaledPairs; ShortRangeNonbonded += Other.ShortRangeNonbonded; Electrostatics += Other.Electrostatics; Confinement += Other.Confinement;
            return *this;
        }
    };

    static_assert(sizeof(PotentialEnergyTerms) == PotentialEnergyTerms::NumberOfTerms * sizeof(MDSRealType));

    // rectangular region in which mobile atoms (flexible simulations) or centers of bodies (rigid body simulation) are kept, for example one sector of the cell
    struct ConfinementBox
    {
        bool Enabled{ false };
        Vector3 Minimum{}, Maximum{};
        MDSRealType ForceConstant{ 1.0 }; // V = K d^2 for the distance d outside the box [kcal/mol/A^2]
    };
}

#endif
