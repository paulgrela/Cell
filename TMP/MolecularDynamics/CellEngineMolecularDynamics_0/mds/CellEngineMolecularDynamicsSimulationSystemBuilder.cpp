
#include <cmath>
#include <tuple>
#include <fstream>
#include <numeric>
#include <sstream>
#include <algorithm>

#include "CellEngineMolecularDynamicsSimulationSystemBuilder.h"
#include "CellEngineMolecularDynamicsSimulationNeighborList.h"

using namespace std;

namespace CellEngineMDS
{
    namespace
    {
        // =============================================================================================================================
        // analysis of a structure given as a list of named atoms
        // =============================================================================================================================
        struct StructureAnalysis
        {
            UnsignedInt NumberOfAtoms{ 0 };
            vector<Vector3> Positions;
            vector<string> AtomNames, ResidueNames;
            vector<ChemicalElement> Elements;
            vector<MDSRealType> Masses, Charges;
            vector<uint32_t> ResidueOfAtom, ChainOfAtom;
            uint32_t NumberOfResidues{ 0 };
            vector<vector<AtomIndexType>> BondedNeighbors;
            vector<pair<AtomIndexType, AtomIndexType>> Bonds;
        };

        // CellEngineAtom has no residue number, so residues are recognized from the order of atoms: a new residue begins when the chain or the residue name changes,
        // when an atom name repeats (the second "N" of two neighboring alanines) or when the next particle of an assembly begins.
        void RecognizeResidues(StructureAnalysis& Structure, const vector<AtomInputData>& Atoms, const vector<UnsignedInt>& ParticlesStarts)
        {
            Structure.ResidueOfAtom.resize(Structure.NumberOfAtoms);
            Structure.ChainOfAtom.resize(Structure.NumberOfAtoms);
            uint32_t Residue = 0, Chain = 0;
            vector<string> NamesInResidue;
            UnsignedInt NextParticle = 1;
            for (UnsignedInt Atom = 0; Atom < Structure.NumberOfAtoms; ++Atom)
            {
                bool ParticleBegins = false;
                while (NextParticle < ParticlesStarts.size() && ParticlesStarts[NextParticle] <= Atom)
                {
                    ParticleBegins = ParticlesStarts[NextParticle] == Atom;
                    NextParticle++;
                }
                if (Atom > 0)
                {
                    const bool ChainChanges = strcmp(Atoms[Atom].Chain, Atoms[Atom - 1].Chain) != 0;
                    const bool NameRepeats = find(NamesInResidue.begin(), NamesInResidue.end(), Structure.AtomNames[Atom]) != NamesInResidue.end();
                    if (ChainChanges == true)
                        Chain++;
                    if (ChainChanges == true || ParticleBegins == true || NameRepeats == true || Structure.ResidueNames[Atom] != Structure.ResidueNames[Atom - 1])
                    {
                        Residue++;
                        NamesInResidue.clear();
                    }
                }
                NamesInResidue.push_back(Structure.AtomNames[Atom]);
                Structure.ResidueOfAtom[Atom] = Residue;
                Structure.ChainOfAtom[Atom] = Chain;
            }
            Structure.NumberOfResidues = Structure.NumberOfAtoms > 0 ? Residue + 1 : 0;
        }

        // Covalent bonds from geometry: two atoms are bonded when their distance is smaller than the sum of their covalent radii + 0.45 A (the rule used by
        // molecular viewers). Candidates are accepted from the shortest one and an atom never gets more bonds than its valence allows.
        void FindCovalentBonds(StructureAnalysis& Structure)
        {
            struct Candidate
            {
                MDSRealType Distance;
                AtomIndexType Atom1, Atom2;
            };
            vector<Candidate> Candidates;
            UniformCellGrid Grid;
            Grid.Build(Structure.Positions.data(), nullptr, Structure.NumberOfAtoms, 2.75);
            for (AtomIndexType Atom = 0; Atom < Structure.NumberOfAtoms; ++Atom)
            {
                const MDSRealType Radius1 = GetChemicalElementProperties(Structure.Elements[Atom]).CovalentRadius;
                if (Radius1 <= 0)
                    continue;
                Grid.ForEachAtomNear(Structure.Positions[Atom], [&](const AtomIndexType Other)
                {
                    if (Other <= Atom)
                        return;
                    const MDSRealType Radius2 = GetChemicalElementProperties(Structure.Elements[Other]).CovalentRadius;
                    if (Radius2 <= 0)
                        return;
                    const MDSRealType Distance = Length(Structure.Positions[Other] - Structure.Positions[Atom]);
                    if (Distance > 0.4 && Distance < Radius1 + Radius2 + 0.45)
                        Candidates.push_back({ Distance, Atom, Other });
                });
            }
            sort(Candidates.begin(), Candidates.end(), [](const Candidate& A, const Candidate& B){ return tie(A.Distance, A.Atom1, A.Atom2) < tie(B.Distance, B.Atom1, B.Atom2); });

            Structure.BondedNeighbors.assign(Structure.NumberOfAtoms, {});
            for (const Candidate& CandidateObject : Candidates)
            {
                auto& Neighbors1 = Structure.BondedNeighbors[CandidateObject.Atom1];
                auto& Neighbors2 = Structure.BondedNeighbors[CandidateObject.Atom2];
                if (Neighbors1.size() >= GetChemicalElementProperties(Structure.Elements[CandidateObject.Atom1]).MaximalNumberOfBonds || Neighbors2.size() >= GetChemicalElementProperties(Structure.Elements[CandidateObject.Atom2]).MaximalNumberOfBonds)
                    continue;
                Neighbors1.push_back(CandidateObject.Atom2);
                Neighbors2.push_back(CandidateObject.Atom1);
                Structure.Bonds.emplace_back(CandidateObject.Atom1, CandidateObject.Atom2);
            }
            for (auto& Neighbors : Structure.BondedNeighbors)
                sort(Neighbors.begin(), Neighbors.end());
            sort(Structure.Bonds.begin(), Structure.Bonds.end());
        }

        StructureAnalysis AnalyzeStructure(const vector<AtomInputData>& Atoms, const vector<UnsignedInt>& ParticlesStarts, const bool FindBonds)
        {
            StructureAnalysis Structure;
            Structure.NumberOfAtoms = Atoms.size();
            Structure.Positions.resize(Atoms.size());
            Structure.AtomNames.resize(Atoms.size());
            Structure.ResidueNames.resize(Atoms.size());
            Structure.Elements.resize(Atoms.size());
            Structure.Masses.resize(Atoms.size());
            Structure.Charges.resize(Atoms.size());
            for (UnsignedInt Atom = 0; Atom < Atoms.size(); ++Atom)
            {
                Structure.Positions[Atom] = Atoms[Atom].Position;
                Structure.AtomNames[Atom] = MakeTrimmedUpperCaseName(Atoms[Atom].Name);
                Structure.ResidueNames[Atom] = MakeTrimmedUpperCaseName(Atoms[Atom].ResidueName);
                Structure.Elements[Atom] = DetermineChemicalElement(Structure.AtomNames[Atom], Structure.ResidueNames[Atom]);
                Structure.Masses[Atom] = GetChemicalElementProperties(Structure.Elements[Atom]).Mass;
                Structure.Charges[Atom] = GetFormalChargeOfAtom(Structure.AtomNames[Atom], Structure.ResidueNames[Atom], Structure.Elements[Atom]);
            }
            RecognizeResidues(Structure, Atoms, ParticlesStarts);
            Structure.BondedNeighbors.assign(Structure.NumberOfAtoms, {});
            if (FindBonds == true)
                FindCovalentBonds(Structure);
            return Structure;
        }

        // for every vertex of a graph: the sorted list of vertices that can be reached through 1, 2 or 3 edges (atoms separated by at most three bonds)
        vector<vector<AtomIndexType>> FindVerticesWithinThreeEdges(const vector<vector<AtomIndexType>>& Neighbors)
        {
            vector<vector<AtomIndexType>> Result(Neighbors.size());
            for (AtomIndexType Vertex = 0; Vertex < Neighbors.size(); ++Vertex)
            {
                vector<AtomIndexType>& Reached = Result[Vertex];
                for (const AtomIndexType First : Neighbors[Vertex])
                {
                    Reached.push_back(First);
                    for (const AtomIndexType Second : Neighbors[First])
                    {
                        Reached.push_back(Second);
                        for (const AtomIndexType Third : Neighbors[Second])
                            Reached.push_back(Third);
                    }
                }
                sort(Reached.begin(), Reached.end());
                Reached.erase(unique(Reached.begin(), Reached.end()), Reached.end());
                Reached.erase(remove(Reached.begin(), Reached.end(), Vertex), Reached.end());
            }
            return Result;
        }

        // true when the bond Atom1-Atom2 closes a ring of at most six atoms (aromatic rings, proline, sugars of nucleotides, bases)
        bool IsBondInSmallRing(const vector<vector<AtomIndexType>>& Neighbors, const AtomIndexType Atom1, const AtomIndexType Atom2)
        {
            vector<AtomIndexType> Frontier{ Atom1 }, Visited{ Atom1 };
            for (UnsignedInt Depth = 1; Depth <= 5; ++Depth)
            {
                vector<AtomIndexType> NextFrontier;
                for (const AtomIndexType Current : Frontier)
                    for (const AtomIndexType Next : Neighbors[Current])
                    {
                        if (Current == Atom1 && Next == Atom2)
                            continue;
                        if (Next == Atom2)
                            return true;
                        if (find(Visited.begin(), Visited.end(), Next) == Visited.end())
                        {
                            Visited.push_back(Next);
                            NextFrontier.push_back(Next);
                        }
                    }
                Frontier.swap(NextFrontier);
            }
            return false;
        }

        // V = E [(1 - cos d) + 0.5 (1 - cos 3d)], d = phi - phi0, written with two general periodic terms K [1 + cos(n phi - phase)]
        void AddStructureBasedDihedral(vector<PeriodicDihedralTerm>& Dihedrals, const AtomIndexType Atom1, const AtomIndexType Atom2, const AtomIndexType Atom3, const AtomIndexType Atom4, const MDSRealType NativeAngle, const MDSRealType Energy, const int32_t SwitchOffNearStraightAngles)
        {
            Dihedrals.push_back({ Atom1, Atom2, Atom3, Atom4, Energy, NativeAngle + Units::Pi, 1, SwitchOffNearStraightAngles });
            Dihedrals.push_back({ Atom1, Atom2, Atom3, Atom4, 0.5 * Energy, 3.0 * NativeAngle + Units::Pi, 3, SwitchOffNearStraightAngles });
        }

        // Vertices (atoms or beads) of a molecule that have no covalent bond - bound metal ions, ligands that are one bead - would be held only by a few weak native
        // contacts and would escape after some nanoseconds. Their contacts are moved from Contacts to Springs (harmonic bonds). A vertex with fewer than three
        // partners is additionally tied to its nearest neighbors, so that its position is fully determined.
        void TieVerticesWithoutBonds(const vector<vector<AtomIndexType>>& Neighbors, const vector<Vector3>& Positions, vector<pair<AtomIndexType, AtomIndexType>>& Contacts, vector<pair<AtomIndexType, AtomIndexType>>& Springs)
        {
            const UnsignedInt NumberOfVertices = Neighbors.size();
            if (NumberOfVertices < 2)
                return;
            vector<uint8_t> HasNoBonds(NumberOfVertices);
            for (UnsignedInt Vertex = 0; Vertex < NumberOfVertices; ++Vertex)
                HasNoBonds[Vertex] = Neighbors[Vertex].empty() == true ? 1 : 0;
            if (find(HasNoBonds.begin(), HasNoBonds.end(), 1) == HasNoBonds.end())
                return;
            vector<UnsignedInt> NumberOfSprings(NumberOfVertices, 0);
            const auto NewEnd = remove_if(Contacts.begin(), Contacts.end(), [&](const pair<AtomIndexType, AtomIndexType>& Contact)
            {
                if (HasNoBonds[Contact.first] == 0 && HasNoBonds[Contact.second] == 0)
                    return false;
                Springs.push_back(Contact);
                NumberOfSprings[Contact.first]++;
                NumberOfSprings[Contact.second]++;
                return true;
            });
            Contacts.erase(NewEnd, Contacts.end());
            for (AtomIndexType Vertex = 0; Vertex < NumberOfVertices; ++Vertex)
            {
                if (HasNoBonds[Vertex] == 0 || NumberOfSprings[Vertex] >= 3)
                    continue;
                vector<pair<MDSRealType, AtomIndexType>> Candidates;
                for (AtomIndexType Other = 0; Other < NumberOfVertices; ++Other)
                    if (Other != Vertex)
                        Candidates.emplace_back(LengthSquared(Positions[Other] - Positions[Vertex]), Other);
                const UnsignedInt NumberOfNearest = min<UnsignedInt>(6, Candidates.size());
                partial_sort(Candidates.begin(), Candidates.begin() + static_cast<SignedInt>(NumberOfNearest), Candidates.end());
                for (UnsignedInt Index = 0; Index < NumberOfNearest && NumberOfSprings[Vertex] < 3; ++Index)
                {
                    const pair<AtomIndexType, AtomIndexType> Spring{ min(Vertex, Candidates[Index].second), max(Vertex, Candidates[Index].second) };
                    if (find(Springs.begin(), Springs.end(), Spring) == Springs.end())
                    {
                        Springs.push_back(Spring);
                        NumberOfSprings[Spring.first]++;
                        NumberOfSprings[Spring.second]++;
                    }
                }
            }
            sort(Springs.begin(), Springs.end());
            Springs.erase(unique(Springs.begin(), Springs.end()), Springs.end());
        }

        bool IsDihedralWellDefined(const Vector3& Position1, const Vector3& Position2, const Vector3& Position3, const Vector3& Position4)
        {
            const Vector3 F = Position1 - Position2, G = Position2 - Position3, H = Position4 - Position3;
            return LengthSquared(Cross(F, G)) > 1e-4 && LengthSquared(Cross(H, G)) > 1e-4 && LengthSquared(G) > 1e-4;
        }

        void AddExcludedPairsFromLists(vector<pair<AtomIndexType, AtomIndexType>>& ExcludedPairs, const vector<vector<AtomIndexType>>& WithinThreeEdges)
        {
            for (AtomIndexType Vertex = 0; Vertex < WithinThreeEdges.size(); ++Vertex)
                for (const AtomIndexType Other : WithinThreeEdges[Vertex])
                    if (Other > Vertex)
                        ExcludedPairs.emplace_back(Vertex, Other);
        }

        // =============================================================================================================================
        // reading of AMBER files
        // =============================================================================================================================
        struct AmberSection
        {
            char Type{ 'a' };
            vector<string> Fields;
        };

        string TrimSpaces(const string& Text)
        {
            const auto First = Text.find_first_not_of(" \t\r\n");
            if (First == string::npos)
                return "";
            return Text.substr(First, Text.find_last_not_of(" \t\r\n") - First + 1);
        }

        map<string, AmberSection> ReadAmberSections(const string& FileName)
        {
            ifstream File(FileName);
            if (File.is_open() == false)
                throw runtime_error("Molecular dynamics: cannot open AMBER topology file " + FileName);
            map<string, AmberSection> Sections;
            AmberSection* Current = nullptr;
            UnsignedInt Width = 0;
            string Line;
            while (getline(File, Line))
            {
                if (Line.rfind("%FLAG", 0) == 0)
                {
                    Current = &Sections[TrimSpaces(Line.substr(5))];
                    Width = 0;
                }
                else if (Line.rfind("%FORMAT", 0) == 0)
                {
                    // examples: %FORMAT(10I8) %FORMAT(5E16.8) %FORMAT(20a4)
                    UnsignedInt Position = Line.find('(') + 1;
                    while (Position < Line.size() && isdigit(static_cast<unsigned char>(Line[Position])) != 0)
                        Position++;
                    if (Current != nullptr && Position < Line.size())
                    {
                        Current->Type = static_cast<char>(toupper(static_cast<unsigned char>(Line[Position])));
                        Width = stoul(Line.substr(Position + 1));
                    }
                }
                else if (Line.rfind("%", 0) == 0)
                    continue;
                else if (Current != nullptr && Width > 0)
                    for (UnsignedInt Position = 0; Position < Line.size(); Position += Width)
                    {
                        const string Field = TrimSpaces(Line.substr(Position, Width));
                        if (Field.empty() == false)
                            Current->Fields.push_back(Field);
                    }
            }
            return Sections;
        }

        vector<MDSRealType> GetAmberReals(const map<string, AmberSection>& Sections, const string& Name, const bool Required = true)
        {
            vector<MDSRealType> Values;
            const auto Section = Sections.find(Name);
            if (Section == Sections.end())
            {
                if (Required == true)
                    throw runtime_error("Molecular dynamics: section " + Name + " is missing in the AMBER topology file");
                return Values;
            }
            Values.reserve(Section->second.Fields.size());
            for (const string& Field : Section->second.Fields)
                Values.push_back(stod(Field));
            return Values;
        }

        vector<SignedInt> GetAmberIntegers(const map<string, AmberSection>& Sections, const string& Name, const bool Required = true)
        {
            vector<SignedInt> Values;
            const auto Section = Sections.find(Name);
            if (Section == Sections.end())
            {
                if (Required == true)
                    throw runtime_error("Molecular dynamics: section " + Name + " is missing in the AMBER topology file");
                return Values;
            }
            Values.reserve(Section->second.Fields.size());
            for (const string& Field : Section->second.Fields)
                Values.push_back(stoll(Field));
            return Values;
        }

        // eigenvector of the largest eigenvalue of a symmetric 4 x 4 matrix (cyclic Jacobi rotations)
        array<MDSRealType, 4> ComputeEigenvectorOfLargestEigenvalue(array<array<MDSRealType, 4>, 4> Matrix)
        {
            array<array<MDSRealType, 4>, 4> Vectors{};
            for (UnsignedInt Index = 0; Index < 4; ++Index)
                Vectors[Index][Index] = 1.0;
            for (UnsignedInt Sweep = 0; Sweep < 64; ++Sweep)
            {
                MDSRealType OffDiagonal = 0;
                for (UnsignedInt P = 0; P < 4; ++P)
                    for (UnsignedInt Q = P + 1; Q < 4; ++Q)
                        OffDiagonal += Matrix[P][Q] * Matrix[P][Q];
                if (OffDiagonal < 1e-26)
                    break;
                for (UnsignedInt P = 0; P < 4; ++P)
                    for (UnsignedInt Q = P + 1; Q < 4; ++Q)
                    {
                        if (fabs(Matrix[P][Q]) < 1e-300)
                            continue;
                        const MDSRealType Theta = (Matrix[Q][Q] - Matrix[P][P]) / (2.0 * Matrix[P][Q]);
                        const MDSRealType T = (Theta >= 0 ? 1.0 : -1.0) / (fabs(Theta) + sqrt(Theta * Theta + 1.0));
                        const MDSRealType C = 1.0 / sqrt(T * T + 1.0), S = T * C;
                        for (UnsignedInt K = 0; K < 4; ++K)
                        {
                            const MDSRealType MKP = Matrix[K][P], MKQ = Matrix[K][Q];
                            Matrix[K][P] = C * MKP - S * MKQ;
                            Matrix[K][Q] = S * MKP + C * MKQ;
                        }
                        for (UnsignedInt K = 0; K < 4; ++K)
                        {
                            const MDSRealType MPK = Matrix[P][K], MQK = Matrix[Q][K];
                            Matrix[P][K] = C * MPK - S * MQK;
                            Matrix[Q][K] = S * MPK + C * MQK;
                        }
                        for (UnsignedInt K = 0; K < 4; ++K)
                        {
                            const MDSRealType VKP = Vectors[K][P], VKQ = Vectors[K][Q];
                            Vectors[K][P] = C * VKP - S * VKQ;
                            Vectors[K][Q] = S * VKP + C * VKQ;
                        }
                    }
            }
            UnsignedInt Largest = 0;
            for (UnsignedInt Index = 1; Index < 4; ++Index)
                if (Matrix[Index][Index] > Matrix[Largest][Largest])
                    Largest = Index;
            return { Vectors[0][Largest], Vectors[1][Largest], Vectors[2][Largest], Vectors[3][Largest] };
        }
    }

    // =================================================================================================================================
    // public helper functions
    // =================================================================================================================================

    UnsignedInt ForceFieldMoleculeTopology::GetNumberOfHeavyAtoms() const
    {
        return static_cast<UnsignedInt>(count(IsHydrogen.begin(), IsHydrogen.end(), 0));
    }

    // superposition by the method of Horn (J. Opt. Soc. Am. A 4:629, 1987): the rotation is the eigenvector of the largest eigenvalue of a 4 x 4 matrix
    MDSRealType ComputeBestSuperposition(const vector<Vector3>& From, const vector<Vector3>& To, Quaternion& Rotation, Vector3& CenterFrom, Vector3& CenterTo)
    {
        if (From.size() != To.size() || From.empty() == true)
            throw runtime_error("Molecular dynamics: superposition needs two sets with the same non-zero number of points");
        CenterFrom = CenterTo = Vector3{};
        for (UnsignedInt Index = 0; Index < From.size(); ++Index)
        {
            CenterFrom += From[Index];
            CenterTo += To[Index];
        }
        CenterFrom = CenterFrom / static_cast<MDSRealType>(From.size());
        CenterTo = CenterTo / static_cast<MDSRealType>(To.size());

        MDSRealType Sxx = 0, Sxy = 0, Sxz = 0, Syx = 0, Syy = 0, Syz = 0, Szx = 0, Szy = 0, Szz = 0;
        for (UnsignedInt Index = 0; Index < From.size(); ++Index)
        {
            const Vector3 A = From[Index] - CenterFrom, B = To[Index] - CenterTo;
            Sxx += A.X * B.X; Sxy += A.X * B.Y; Sxz += A.X * B.Z;
            Syx += A.Y * B.X; Syy += A.Y * B.Y; Syz += A.Y * B.Z;
            Szx += A.Z * B.X; Szy += A.Z * B.Y; Szz += A.Z * B.Z;
        }
        const array<array<MDSRealType, 4>, 4> Matrix =
        {{
            { Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx },
            { Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz },
            { Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy },
            { Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz }
        }};
        const array<MDSRealType, 4> Eigenvector = ComputeEigenvectorOfLargestEigenvalue(Matrix);
        Rotation = { Eigenvector[0], Eigenvector[1], Eigenvector[2], Eigenvector[3] };
        Rotation.Normalize();

        MDSRealType SumOfSquares = 0;
        for (UnsignedInt Index = 0; Index < From.size(); ++Index)
            SumOfSquares += LengthSquared(CenterTo + Rotation.Rotate(From[Index] - CenterFrom) - To[Index]);
        return sqrt(SumOfSquares / static_cast<MDSRealType>(From.size()));
    }

    vector<AtomInputData> ReadAtomsFromPDBFile(const string& FileName, const bool SkipWater, const bool SkipHydrogens, const string& OnlyChain)
    {
        ifstream File(FileName);
        if (File.is_open() == false)
            throw runtime_error("Molecular dynamics: cannot open PDB file " + FileName);
        vector<AtomInputData> Atoms;
        string Line;
        while (getline(File, Line))
        {
            if (Line.size() < 54 || (Line.rfind("ATOM", 0) != 0 && Line.rfind("HETATM", 0) != 0))
                continue;
            if (Line[16] != ' ' && Line[16] != 'A')
                continue;
            const string AtomName = TrimSpaces(Line.substr(12, 4)), ResidueName = TrimSpaces(Line.substr(17, 4)), Chain = TrimSpaces(Line.substr(21, 1));
            const string ElementSymbol = Line.size() >= 78 ? TrimSpaces(Line.substr(76, 2)) : "";
            if (SkipWater == true && (ResidueName == "HOH" || ResidueName == "WAT" || ResidueName == "H2O"))
                continue;
            if (SkipHydrogens == true && (ElementSymbol == "H" || ElementSymbol == "D" || (ElementSymbol.empty() == true && DetermineChemicalElement(AtomName, ResidueName) == ChemicalElement::Hydrogen)))
                continue;
            if (OnlyChain.empty() == false && Chain != OnlyChain)
                continue;
            AtomInputData Atom;
            CopyNameToFixedArray(Atom.Name, AtomName.c_str());
            CopyNameToFixedArray(Atom.ResidueName, ResidueName.c_str());
            CopyNameToFixedArray(Atom.Chain, Chain.c_str());
            Atom.Position = { stod(Line.substr(30, 8)), stod(Line.substr(38, 8)), stod(Line.substr(46, 8)) };
            Atoms.push_back(Atom);
        }
        return Atoms;
    }

    shared_ptr<ForceFieldMoleculeTopology> ReadForceFieldTopologyFromAmberFiles(const string& TopologyFileName, const string& CoordinatesFileName)
    {
        const map<string, AmberSection> Sections = ReadAmberSections(TopologyFileName);
        for (const auto& Section : Sections)
            if (Section.first.rfind("CHARMM_", 0) == 0 || Section.first.find("CMAP") != string::npos)
                throw runtime_error("Molecular dynamics: " + TopologyFileName + " contains CHARMM terms (" + Section.first + ") which are not supported; use an AMBER family force field");

        auto Topology = make_shared<ForceFieldMoleculeTopology>();
        Topology->SourceFileName = TopologyFileName;

        const vector<SignedInt> Pointers = GetAmberIntegers(Sections, "POINTERS");
        if (Pointers.size() < 12)
            throw runtime_error("Molecular dynamics: wrong POINTERS section in " + TopologyFileName);
        const UnsignedInt NumberOfAtoms = Pointers[0], NumberOfTypes = Pointers[1], NumberOfResidues = Pointers[11];

        const vector<MDSRealType> Charges = GetAmberReals(Sections, "CHARGE"), Masses = GetAmberReals(Sections, "MASS");
        const vector<SignedInt> AtomicNumbers = GetAmberIntegers(Sections, "ATOMIC_NUMBER", false), TypeIndexes = GetAmberIntegers(Sections, "ATOM_TYPE_INDEX"), ParameterIndexes = GetAmberIntegers(Sections, "NONBONDED_PARM_INDEX");
        const vector<MDSRealType> ACoefficients = GetAmberReals(Sections, "LENNARD_JONES_ACOEF"), BCoefficients = GetAmberReals(Sections, "LENNARD_JONES_BCOEF");
        if (Charges.size() != NumberOfAtoms || Masses.size() != NumberOfAtoms || TypeIndexes.size() != NumberOfAtoms || ParameterIndexes.size() != NumberOfTypes * NumberOfTypes)
            throw runtime_error("Molecular dynamics: inconsistent sizes of sections in " + TopologyFileName);

        Topology->Charges.resize(NumberOfAtoms);
        Topology->Masses = Masses;
        Topology->IsHydrogen.resize(NumberOfAtoms);
        Topology->LocalTypes.resize(NumberOfAtoms);
        for (UnsignedInt Atom = 0; Atom < NumberOfAtoms; ++Atom)
        {
            Topology->Charges[Atom] = Charges[Atom] / Units::AmberChargeScalingFactor;
            Topology->IsHydrogen[Atom] = AtomicNumbers.size() == NumberOfAtoms ? (AtomicNumbers[Atom] == 1 ? 1 : 0) : (Masses[Atom] < 1.5 ? 1 : 0);
            Topology->LocalTypes[Atom] = static_cast<uint32_t>(TypeIndexes[Atom] - 1);
        }

        Topology->NumberOfTypes = static_cast<uint32_t>(NumberOfTypes);
        Topology->ACoefficients.assign(NumberOfTypes * NumberOfTypes, 0.0);
        Topology->BCoefficients.assign(NumberOfTypes * NumberOfTypes, 0.0);
        for (UnsignedInt Index = 0; Index < NumberOfTypes * NumberOfTypes; ++Index)
            if (ParameterIndexes[Index] > 0)
            {
                Topology->ACoefficients[Index] = ACoefficients.at(ParameterIndexes[Index] - 1);
                Topology->BCoefficients[Index] = BCoefficients.at(ParameterIndexes[Index] - 1);
            }

        const auto NamesSection = Sections.find("ATOM_NAME");
        if (NamesSection != Sections.end() && NamesSection->second.Fields.size() == NumberOfAtoms)
            Topology->AtomNames = NamesSection->second.Fields;
        else
            Topology->AtomNames.assign(NumberOfAtoms, "");
        Topology->ResidueNamesOfAtoms.assign(NumberOfAtoms, "");
        const auto LabelsSection = Sections.find("RESIDUE_LABEL");
        const vector<SignedInt> ResiduePointers = GetAmberIntegers(Sections, "RESIDUE_POINTER", false);
        if (LabelsSection != Sections.end() && LabelsSection->second.Fields.size() == NumberOfResidues && ResiduePointers.size() == NumberOfResidues)
            for (UnsignedInt Residue = 0; Residue < NumberOfResidues; ++Residue)
                for (UnsignedInt Atom = ResiduePointers[Residue] - 1; Atom < (Residue + 1 < NumberOfResidues ? static_cast<UnsignedInt>(ResiduePointers[Residue + 1] - 1) : NumberOfAtoms); ++Atom)
                    Topology->ResidueNamesOfAtoms[Atom] = LabelsSection->second.Fields[Residue];

        const vector<MDSRealType> BondForceConstants = GetAmberReals(Sections, "BOND_FORCE_CONSTANT"), BondLengths = GetAmberReals(Sections, "BOND_EQUIL_VALUE");
        for (const char* SectionName : { "BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN" })
        {
            const vector<SignedInt> Values = GetAmberIntegers(Sections, SectionName);
            for (UnsignedInt Index = 0; Index + 2 < Values.size(); Index += 3)
                Topology->Bonds.push_back({ static_cast<AtomIndexType>(Values[Index] / 3), static_cast<AtomIndexType>(Values[Index + 1] / 3), BondLengths.at(Values[Index + 2] - 1), BondForceConstants.at(Values[Index + 2] - 1) });
        }

        const vector<MDSRealType> AngleForceConstants = GetAmberReals(Sections, "ANGLE_FORCE_CONSTANT"), AngleValues = GetAmberReals(Sections, "ANGLE_EQUIL_VALUE");
        for (const char* SectionName : { "ANGLES_INC_HYDROGEN", "ANGLES_WITHOUT_HYDROGEN" })
        {
            const vector<SignedInt> Values = GetAmberIntegers(Sections, SectionName);
            for (UnsignedInt Index = 0; Index + 3 < Values.size(); Index += 4)
                Topology->Angles.push_back({ static_cast<AtomIndexType>(Values[Index] / 3), static_cast<AtomIndexType>(Values[Index + 1] / 3), static_cast<AtomIndexType>(Values[Index + 2] / 3), AngleValues.at(Values[Index + 3] - 1), AngleForceConstants.at(Values[Index + 3] - 1) });
        }

        // A dihedral of AMBER is V = PK [1 + cos(n phi - phase)]. A negative third atom means "do not create the 1-4 pair again", a negative fourth atom marks an improper dihedral.
        // The first and the last atom of every proper dihedral (with positive third and fourth atom) are a "1-4 pair": Lennard-Jones divided by SCNB, electrostatics divided by SCEE.
        const vector<MDSRealType> DihedralForceConstants = GetAmberReals(Sections, "DIHEDRAL_FORCE_CONSTANT"), DihedralPeriodicities = GetAmberReals(Sections, "DIHEDRAL_PERIODICITY"), DihedralPhases = GetAmberReals(Sections, "DIHEDRAL_PHASE");
        const vector<MDSRealType> ElectrostaticScales = GetAmberReals(Sections, "SCEE_SCALE_FACTOR", false), LennardJonesScales = GetAmberReals(Sections, "SCNB_SCALE_FACTOR", false);
        for (const char* SectionName : { "DIHEDRALS_INC_HYDROGEN", "DIHEDRALS_WITHOUT_HYDROGEN" })
        {
            const vector<SignedInt> Values = GetAmberIntegers(Sections, SectionName);
            for (UnsignedInt Index = 0; Index + 4 < Values.size(); Index += 5)
            {
                const auto Atom1 = static_cast<AtomIndexType>(Values[Index] / 3), Atom2 = static_cast<AtomIndexType>(Values[Index + 1] / 3), Atom3 = static_cast<AtomIndexType>(llabs(Values[Index + 2]) / 3), Atom4 = static_cast<AtomIndexType>(llabs(Values[Index + 3]) / 3);
                const UnsignedInt Type = Values[Index + 4] - 1;
                if (DihedralForceConstants.at(Type) != 0.0)
                    Topology->PeriodicDihedrals.push_back({ Atom1, Atom2, Atom3, Atom4, DihedralForceConstants[Type], DihedralPhases.at(Type), static_cast<int32_t>(lround(fabs(DihedralPeriodicities.at(Type)))) });
                if (Values[Index + 2] >= 0 && Values[Index + 3] >= 0)
                {
                    const MDSRealType ElectrostaticScale = Type < ElectrostaticScales.size() ? ElectrostaticScales[Type] : 1.2, LennardJonesScale = Type < LennardJonesScales.size() ? LennardJonesScales[Type] : 2.0;
                    const UnsignedInt TableIndex = Topology->LocalTypes[Atom1] * NumberOfTypes + Topology->LocalTypes[Atom4];
                    ScaledPairTerm Pair{ Atom1, Atom4, 0.0, 0.0, 0.0 };
                    if (LennardJonesScale != 0.0)
                    {
                        Pair.C12 = Topology->ACoefficients[TableIndex] / LennardJonesScale;
                        Pair.C6 = Topology->BCoefficients[TableIndex] / LennardJonesScale;
                    }
                    if (ElectrostaticScale != 0.0)
                        Pair.ChargeProduct = Topology->Charges[Atom1] * Topology->Charges[Atom4] / ElectrostaticScale;
                    Topology->ScaledPairs.push_back(Pair);
                }
            }
        }

        const vector<SignedInt> NumbersOfExcludedAtoms = GetAmberIntegers(Sections, "NUMBER_EXCLUDED_ATOMS"), ExcludedAtoms = GetAmberIntegers(Sections, "EXCLUDED_ATOMS_LIST");
        UnsignedInt Position = 0;
        for (UnsignedInt Atom = 0; Atom < NumberOfAtoms && Atom < NumbersOfExcludedAtoms.size(); ++Atom)
            for (SignedInt Index = 0; Index < NumbersOfExcludedAtoms[Atom]; ++Index, ++Position)
                if (Position < ExcludedAtoms.size() && ExcludedAtoms[Position] > 0)
                    Topology->ExcludedPairs.emplace_back(static_cast<AtomIndexType>(min<UnsignedInt>(Atom, ExcludedAtoms[Position] - 1)), static_cast<AtomIndexType>(max<UnsignedInt>(Atom, ExcludedAtoms[Position] - 1)));

        // coordinates: title, number of atoms, then 6 numbers of width 12 in a line
        ifstream CoordinatesFile(CoordinatesFileName);
        if (CoordinatesFile.is_open() == false)
            throw runtime_error("Molecular dynamics: cannot open AMBER coordinates file " + CoordinatesFileName);
        string Line;
        getline(CoordinatesFile, Line);
        getline(CoordinatesFile, Line);
        vector<MDSRealType> Coordinates;
        while (getline(CoordinatesFile, Line) && Coordinates.size() < 3 * NumberOfAtoms)
            for (UnsignedInt Start = 0; Start + 1 < Line.size() && Coordinates.size() < 3 * NumberOfAtoms; Start += 12)
            {
                const string Field = TrimSpaces(Line.substr(Start, 12));
                if (Field.empty() == false)
                    Coordinates.push_back(stod(Field));
            }
        if (Coordinates.size() != 3 * NumberOfAtoms)
            throw runtime_error("Molecular dynamics: " + CoordinatesFileName + " does not contain the coordinates of all atoms of " + TopologyFileName);
        Topology->ReferencePositions.resize(NumberOfAtoms);
        for (UnsignedInt Atom = 0; Atom < NumberOfAtoms; ++Atom)
            Topology->ReferencePositions[Atom] = { Coordinates[3 * Atom], Coordinates[3 * Atom + 1], Coordinates[3 * Atom + 2] };

        return Topology;
    }

    // =================================================================================================================================
    // MolecularDynamicsSystemBuilder
    // =================================================================================================================================

    void MolecularDynamicsSystemBuilder::RegisterForceFieldTopologyForParticleKind(const UnsignedInt ParticleKindId, shared_ptr<const ForceFieldMoleculeTopology> Topology)
    {
        const lock_guard<mutex> Lock(Mutex);
        ForceFieldTopologies[ParticleKindId] = std::move(Topology);
    }

    void MolecularDynamicsSystemBuilder::RegisterReferenceStructureForParticleKind(const UnsignedInt ParticleKindId, vector<AtomInputData> Atoms)
    {
        const lock_guard<mutex> Lock(Mutex);
        ReferenceStructures[ParticleKindId] = std::move(Atoms);
    }

    void MolecularDynamicsSystemBuilder::ForgetAllRememberedStructures()
    {
        const lock_guard<mutex> Lock(Mutex);
        RememberedTemplates.clear();
    }

    uint16_t MolecularDynamicsSystemBuilder::GetOrAddGenericNonbondedType(const MDSRealType Sigma, const MDSRealType Epsilon)
    {
        for (UnsignedInt Type = 0; Type < NonbondedTypesDescriptions.size(); ++Type)
            if (NonbondedTypesDescriptions[Type].ForceFieldSource < 0 && fabs(NonbondedTypesDescriptions[Type].Sigma - Sigma) < 1e-9 && fabs(NonbondedTypesDescriptions[Type].Epsilon - Epsilon) < 1e-9)
                return static_cast<uint16_t>(Type);
        if (NonbondedTypesDescriptions.size() >= 65535)
            throw runtime_error("Molecular dynamics: too many kinds of atoms");
        NonbondedTypesDescriptions.push_back({ Sigma, Epsilon, -1, -1 });
        return static_cast<uint16_t>(NonbondedTypesDescriptions.size() - 1);
    }

    // types of a force field file are added once; sigma and epsilon of every type are recovered from the coefficients of the type with itself (A = 4 e s^12, B = 4 e s^6)
    // and are used only for interactions with atoms that do not come from the same file
    uint16_t MolecularDynamicsSystemBuilder::GetOrAddForceFieldTypes(const ForceFieldMoleculeTopology& Topology)
    {
        if (const auto Found = FirstTypeOfForceFieldTopology.find(&Topology); Found != FirstTypeOfForceFieldTopology.end())
            return Found->second;
        if (NonbondedTypesDescriptions.size() + Topology.NumberOfTypes >= 65535)
            throw runtime_error("Molecular dynamics: too many kinds of atoms");
        const auto FirstType = static_cast<uint16_t>(NonbondedTypesDescriptions.size());
        const auto Source = static_cast<int32_t>(ForceFieldSources.size());
        ForceFieldSources.push_back({ Topology.NumberOfTypes, Topology.ACoefficients, Topology.BCoefficients });
        for (uint32_t Type = 0; Type < Topology.NumberOfTypes; ++Type)
        {
            const MDSRealType A = Topology.ACoefficients[Type * Topology.NumberOfTypes + Type], B = Topology.BCoefficients[Type * Topology.NumberOfTypes + Type];
            NonbondedTypeDescription Description{ 0.0, 0.0, Source, static_cast<int32_t>(Type) };
            if (A > 0.0 && B > 0.0)
            {
                Description.Sigma = pow(A / B, 1.0 / 6.0);
                Description.Epsilon = B * B / (4.0 * A);
            }
            NonbondedTypesDescriptions.push_back(Description);
        }
        FirstTypeOfForceFieldTopology[&Topology] = FirstType;
        return FirstType;
    }

    shared_ptr<const MoleculeTemplate> MolecularDynamicsSystemBuilder::BuildTemplateFromForceField(const ForceFieldMoleculeTopology& Topology, const UnsignedInt NumberOfSourceAtoms)
    {
        auto Template = make_shared<MoleculeTemplate>();
        const UnsignedInt NumberOfAtoms = Topology.GetNumberOfAtoms();
        Template->Model = MoleculeModelKind::ForceFieldFromFile;
        Template->NumberOfAtoms = static_cast<AtomIndexType>(NumberOfAtoms);
        Template->NumberOfSourceAtoms = static_cast<AtomIndexType>(NumberOfSourceAtoms);
        Template->Masses = Topology.Masses;
        Template->Charges = Topology.Charges;
        Template->ReferencePositions = Topology.ReferencePositions;
        Template->Bonds = Topology.Bonds;
        Template->Angles = Topology.Angles;
        Template->PeriodicDihedrals = Topology.PeriodicDihedrals;
        Template->ScaledPairs = Topology.ScaledPairs;
        Template->ExcludedPairs = Topology.ExcludedPairs;
        Template->Elements.assign(NumberOfAtoms, ChemicalElement::Unknown);
        const uint16_t FirstType = GetOrAddForceFieldTypes(Topology);
        Template->NonbondedTypes.resize(NumberOfAtoms);
        Template->SourceAtomOfAtom.assign(NumberOfAtoms, NoAtomIndex);

        // The CellEngine particle has either all atoms of the file in the same order, or only the heavy atoms in the same order (hydrogens come from the file).
        const bool AllAtomsInParticle = NumberOfSourceAtoms == NumberOfAtoms;
        if (AllAtomsInParticle == false && NumberOfSourceAtoms != Topology.GetNumberOfHeavyAtoms())
            throw runtime_error("Molecular dynamics: force field file " + Topology.SourceFileName + " has " + to_string(NumberOfAtoms) + " atoms (" + to_string(Topology.GetNumberOfHeavyAtoms()) + " heavy) but the particle has " + to_string(NumberOfSourceAtoms));
        AtomIndexType NextSourceAtom = 0;
        for (UnsignedInt Atom = 0; Atom < NumberOfAtoms; ++Atom)
        {
            Template->NonbondedTypes[Atom] = static_cast<uint16_t>(FirstType + Topology.LocalTypes[Atom]);
            Template->Elements[Atom] = Topology.IsHydrogen[Atom] != 0 ? ChemicalElement::Hydrogen : ChemicalElement::Unknown;
            if (AllAtomsInParticle == true || Topology.IsHydrogen[Atom] == 0)
                Template->SourceAtomOfAtom[Atom] = NextSourceAtom++;
        }
        return Template;
    }

    shared_ptr<const MoleculeTemplate> MolecularDynamicsSystemBuilder::BuildTemplate(const vector<AtomInputData>& Atoms, const vector<UnsignedInt>& ParticlesStarts, const vector<MDSRealType>& ParticlesCharges, const vector<bool>& ParticlesChargesKnown, const MoleculeModelKind Model)
    {
        auto Template = make_shared<MoleculeTemplate>();
        Template->Model = Model;
        StructureAnalysis Structure = AnalyzeStructure(Atoms, ParticlesStarts, Model != MoleculeModelKind::RigidBody);
        const UnsignedInt NumberOfSourceAtoms = Structure.NumberOfAtoms;
        Template->NumberOfSourceAtoms = static_cast<AtomIndexType>(NumberOfSourceAtoms);
        Template->SourceAtomMasses = Structure.Masses;

        // when no chemical group with a known charge was recognized, the total charge of the particle known to CellEngine is spread over its atoms (correct total charge, approximate distribution)
        if (AllAtomModelParameters.DistributeParticleChargeOverAtomsWhenNoAtomChargeIsKnown == true)
            for (UnsignedInt ParticleIndex = 0; ParticleIndex + 1 < ParticlesStarts.size(); ++ParticleIndex)
            {
                const UnsignedInt First = ParticlesStarts[ParticleIndex], End = ParticlesStarts[ParticleIndex + 1];
                const bool NoCharges = all_of(Structure.Charges.begin() + static_cast<SignedInt>(First), Structure.Charges.begin() + static_cast<SignedInt>(End), [](const MDSRealType Charge){ return Charge == 0.0; });
                if (NoCharges == true && ParticlesChargesKnown[ParticleIndex] == true && ParticlesCharges[ParticleIndex] != 0.0 && End > First)
                    for (UnsignedInt Atom = First; Atom < End; ++Atom)
                        Structure.Charges[Atom] = ParticlesCharges[ParticleIndex] / static_cast<MDSRealType>(End - First);
            }

        const auto GetGenericTypeOfElement = [&](const ChemicalElement Element)
        {
            const ChemicalElementProperties& Properties = GetChemicalElementProperties(Element);
            return GetOrAddGenericNonbondedType(Properties.Sigma, Properties.Epsilon);
        };

        if (Model == MoleculeModelKind::RigidBody || Model == MoleculeModelKind::StructureBasedAllHeavyAtoms)
        {
            Template->NumberOfAtoms = static_cast<AtomIndexType>(NumberOfSourceAtoms);
            Template->Elements = Structure.Elements;
            Template->Masses = Structure.Masses;
            Template->Charges = Structure.Charges;
            Template->NonbondedTypes.resize(NumberOfSourceAtoms);
            Template->SourceAtomOfAtom.resize(NumberOfSourceAtoms);
            for (UnsignedInt Atom = 0; Atom < NumberOfSourceAtoms; ++Atom)
            {
                Template->NonbondedTypes[Atom] = GetGenericTypeOfElement(Structure.Elements[Atom]);
                Template->SourceAtomOfAtom[Atom] = static_cast<AtomIndexType>(Atom);
            }
        }
        if (Model == MoleculeModelKind::RigidBody)
            return Template;

        const vector<Vector3>& Positions = Structure.Positions;
        const auto& Neighbors = Structure.BondedNeighbors;

        if (Model == MoleculeModelKind::StructureBasedAllHeavyAtoms)
        {
            const StructureBasedAllAtomModelParameters& Parameters = AllAtomModelParameters;
            const MDSRealType EnergyUnit = Parameters.EnergyUnitInUnitsOfThermalEnergy * Environment.GetThermalEnergyInKcalPerMol();

            for (const auto& [Atom1, Atom2] : Structure.Bonds)
                Template->Bonds.push_back({ Atom1, Atom2, Length(Positions[Atom1] - Positions[Atom2]), Parameters.BondForceConstantInEnergyUnits * EnergyUnit });

            for (AtomIndexType Center = 0; Center < NumberOfSourceAtoms; ++Center)
                for (UnsignedInt First = 0; First < Neighbors[Center].size(); ++First)
                    for (UnsignedInt Second = First + 1; Second < Neighbors[Center].size(); ++Second)
                        Template->Angles.push_back({ Neighbors[Center][First], Center, Neighbors[Center][Second], ComputeAngleBetweenThreeAtoms(Positions[Neighbors[Center][First]], Positions[Center], Positions[Neighbors[Center][Second]]), Parameters.AngleForceConstantInEnergyUnits * EnergyUnit });

            // dihedral angles: all quadruples 1-2-3-4 around every bond 2-3; bonds in rings get stiff harmonic terms, the others the flexible structure based form
            struct FlexibleDihedralGroup
            {
                UnsignedInt FirstQuadruple, NumberOfQuadruples;
                MDSRealType Weight;
            };
            vector<array<AtomIndexType, 4>> FlexibleQuadruples;
            vector<FlexibleDihedralGroup> FlexibleGroups;
            for (const auto& [Atom2, Atom3] : Structure.Bonds)
            {
                vector<array<AtomIndexType, 4>> Quadruples;
                for (const AtomIndexType Atom1 : Neighbors[Atom2])
                    for (const AtomIndexType Atom4 : Neighbors[Atom3])
                        if (Atom1 != Atom3 && Atom4 != Atom2 && Atom1 != Atom4 && IsDihedralWellDefined(Positions[Atom1], Positions[Atom2], Positions[Atom3], Positions[Atom4]) == true)
                            Quadruples.push_back({ Atom1, Atom2, Atom3, Atom4 });
                if (Quadruples.empty() == true)
                    continue;
                if (IsBondInSmallRing(Neighbors, Atom2, Atom3) == true)
                    for (const auto& Quadruple : Quadruples)
                        Template->HarmonicDihedrals.push_back({ Quadruple[0], Quadruple[1], Quadruple[2], Quadruple[3], ComputeDihedralAngle(Positions[Quadruple[0]], Positions[Quadruple[1]], Positions[Quadruple[2]], Positions[Quadruple[3]]), Parameters.RingDihedralForceConstantInEnergyUnits * EnergyUnit / static_cast<MDSRealType>(Quadruples.size()) });
                else
                {
                    const bool Backbone = IsBackboneAtomName(Structure.AtomNames[Atom2]) && IsBackboneAtomName(Structure.AtomNames[Atom3]);
                    FlexibleGroups.push_back({ FlexibleQuadruples.size(), Quadruples.size(), Backbone == true ? Parameters.BackboneToSideChainDihedralEnergyRatio : 1.0 });
                    FlexibleQuadruples.insert(FlexibleQuadruples.end(), Quadruples.begin(), Quadruples.end());
                }
            }

            // improper dihedrals: an atom with exactly three bonded heavy atoms keeps its planar (sp2) or pyramidal (sp3 with one hydrogen) shape
            for (AtomIndexType Center = 0; Center < NumberOfSourceAtoms; ++Center)
                if (Neighbors[Center].size() == 3 && IsDihedralWellDefined(Positions[Center], Positions[Neighbors[Center][0]], Positions[Neighbors[Center][1]], Positions[Neighbors[Center][2]]) == true)
                    Template->HarmonicDihedrals.push_back({ Center, Neighbors[Center][0], Neighbors[Center][1], Neighbors[Center][2], ComputeDihedralAngle(Positions[Center], Positions[Neighbors[Center][0]], Positions[Neighbors[Center][1]], Positions[Neighbors[Center][2]]), Parameters.ImproperForceConstantInEnergyUnits * EnergyUnit });

            // native contacts: pairs of heavy atoms closer than the cutoff, separated by more than three bonds and (inside one chain) by at least three residues
            const vector<vector<AtomIndexType>> WithinThreeBonds = FindVerticesWithinThreeEdges(Neighbors);
            vector<pair<AtomIndexType, AtomIndexType>> Contacts;
            UniformCellGrid Grid;
            Grid.Build(Positions.data(), nullptr, NumberOfSourceAtoms, Parameters.NativeContactCutoffDistance);
            const MDSRealType ContactCutoffSquared = Parameters.NativeContactCutoffDistance * Parameters.NativeContactCutoffDistance;
            for (AtomIndexType Atom = 0; Atom < NumberOfSourceAtoms; ++Atom)
            {
                if (Structure.Elements[Atom] == ChemicalElement::Hydrogen)
                    continue;
                Grid.ForEachAtomNear(Positions[Atom], [&](const AtomIndexType Other)
                {
                    if (Other <= Atom || Structure.Elements[Other] == ChemicalElement::Hydrogen || LengthSquared(Positions[Other] - Positions[Atom]) >= ContactCutoffSquared)
                        return;
                    if (Structure.ChainOfAtom[Atom] == Structure.ChainOfAtom[Other] && Structure.ResidueOfAtom[Other] - Structure.ResidueOfAtom[Atom] < Parameters.MinimalResidueSeparationForNativeContact)
                        return;
                    if (binary_search(WithinThreeBonds[Atom].begin(), WithinThreeBonds[Atom].end(), Other) == true)
                        return;
                    Contacts.emplace_back(Atom, Other);
                });
            }
            sort(Contacts.begin(), Contacts.end());
            vector<pair<AtomIndexType, AtomIndexType>> Springs;
            TieVerticesWithoutBonds(Neighbors, Positions, Contacts, Springs);
            for (const auto& [Atom1, Atom2] : Springs)
                Template->Bonds.push_back({ Atom1, Atom2, Length(Positions[Atom1] - Positions[Atom2]), Parameters.CoordinationSpringForceConstantInEnergyUnits * EnergyUnit });

            // the stabilizing energy (number of atoms) x E is divided between contacts and flexible dihedrals in the ratio 2 : 1
            const MDSRealType TotalEnergy = static_cast<MDSRealType>(NumberOfSourceAtoms) * EnergyUnit;
            MDSRealType SumOfGroupWeights = 0;
            for (const FlexibleDihedralGroup& Group : FlexibleGroups)
                SumOfGroupWeights += Group.Weight;
            MDSRealType EnergyOfContacts = 0, EnergyOfDihedrals = 0;
            if (Contacts.empty() == false && SumOfGroupWeights > 0)
            {
                EnergyOfContacts = TotalEnergy * Parameters.ContactToDihedralEnergyRatio / (1.0 + Parameters.ContactToDihedralEnergyRatio);
                EnergyOfDihedrals = TotalEnergy - EnergyOfContacts;
            }
            else if (Contacts.empty() == false)
                EnergyOfContacts = TotalEnergy;
            else
                EnergyOfDihedrals = TotalEnergy;
            // limits protect small molecules (a ligand with two rotatable bonds must not get the whole energy in two dihedrals)
            const MDSRealType EnergyOfOneContact = Contacts.empty() == true ? 0.0 : min(EnergyOfContacts / static_cast<MDSRealType>(Contacts.size()), EnergyUnit);
            const MDSRealType EnergyOfUnitWeightGroup = SumOfGroupWeights > 0 ? min(EnergyOfDihedrals / SumOfGroupWeights, 2.0 * EnergyUnit) : 0.0;

            for (const FlexibleDihedralGroup& Group : FlexibleGroups)
                for (UnsignedInt Index = Group.FirstQuadruple; Index < Group.FirstQuadruple + Group.NumberOfQuadruples; ++Index)
                {
                    const auto& Quadruple = FlexibleQuadruples[Index];
                    AddStructureBasedDihedral(Template->PeriodicDihedrals, Quadruple[0], Quadruple[1], Quadruple[2], Quadruple[3], ComputeDihedralAngle(Positions[Quadruple[0]], Positions[Quadruple[1]], Positions[Quadruple[2]], Positions[Quadruple[3]]), EnergyOfUnitWeightGroup * Group.Weight / static_cast<MDSRealType>(Group.NumberOfQuadruples), 0);
                }
            for (const auto& [Atom1, Atom2] : Contacts)
                Template->NativeContacts.push_back({ Atom1, Atom2, Length(Positions[Atom1] - Positions[Atom2]), EnergyOfOneContact, ContactPotentialKind::LennardJones12_6 });

            AddExcludedPairsFromLists(Template->ExcludedPairs, WithinThreeBonds);
            Template->ExcludedPairs.insert(Template->ExcludedPairs.end(), Contacts.begin(), Contacts.end());
            Template->ExcludedPairs.insert(Template->ExcludedPairs.end(), Springs.begin(), Springs.end());
            Template->IntramolecularRepulsionSigma = Parameters.NonNativeRepulsionDistance;
            Template->IntramolecularRepulsionEpsilon = Parameters.NonNativeRepulsionEnergyInEnergyUnits * EnergyUnit;
            return Template;
        }

        // ---------------------------------------------------------------------------------------------------------------------------
        // one bead per residue: the bead is in the center of mass of the heavy atoms of the residue
        // ---------------------------------------------------------------------------------------------------------------------------
        const StructureBasedCoarseGrainedModelParameters& Parameters = CoarseGrainedModelParameters;
        const MDSRealType EnergyUnit = Parameters.EnergyUnitInUnitsOfThermalEnergy * Environment.GetThermalEnergyInKcalPerMol();
        const UnsignedInt NumberOfBeads = Structure.NumberOfResidues;
        Template->NumberOfAtoms = static_cast<AtomIndexType>(NumberOfBeads);
        Template->Elements.assign(NumberOfBeads, ChemicalElement::CoarseGrainedBead);
        Template->Masses.assign(NumberOfBeads, 0.0);
        Template->Charges.assign(NumberOfBeads, 0.0);
        Template->NonbondedTypes.resize(NumberOfBeads);
        Template->SourceAtomOfAtom.assign(NumberOfBeads, NoAtomIndex);

        vector<Vector3> BeadPositions(NumberOfBeads);
        vector<UnsignedInt> NumbersOfAtomsInBeads(NumberOfBeads, 0);
        for (UnsignedInt Atom = 0; Atom < NumberOfSourceAtoms; ++Atom)
        {
            const uint32_t Bead = Structure.ResidueOfAtom[Atom];
            Template->Masses[Bead] += Structure.Masses[Atom];
            Template->Charges[Bead] += Structure.Charges[Atom];
            BeadPositions[Bead] += Structure.Masses[Atom] * Positions[Atom];
            NumbersOfAtomsInBeads[Bead]++;
        }
        Template->SourceAtomsOfBeads.Start.assign(NumberOfBeads + 1, 0);
        for (UnsignedInt Bead = 0; Bead < NumberOfBeads; ++Bead)
        {
            BeadPositions[Bead] = BeadPositions[Bead] / Template->Masses[Bead];
            Template->SourceAtomsOfBeads.Start[Bead + 1] = Template->SourceAtomsOfBeads.Start[Bead] + NumbersOfAtomsInBeads[Bead];
            // diameter of the sphere that has the volume of all heavy atoms of the residue: glycine 4.6 A, tryptophan 7.0 A, a nucleotide about 8 A
            const MDSRealType Diameter = 2.0 * cbrt(3.0 * Parameters.VolumeOfOneHeavyAtom * static_cast<MDSRealType>(NumbersOfAtomsInBeads[Bead]) / (4.0 * Units::Pi));
            Template->NonbondedTypes[Bead] = GetOrAddGenericNonbondedType(round(Diameter * 4.0) / 4.0, GetChemicalElementProperties(ChemicalElement::CoarseGrainedBead).Epsilon);
        }
        // residues are continuous ranges of atoms, so the atoms of a bead are simply its range
        Template->SourceAtomsOfBeads.Items.resize(NumberOfSourceAtoms);
        iota(Template->SourceAtomsOfBeads.Items.begin(), Template->SourceAtomsOfBeads.Items.end(), 0);

        vector<vector<AtomIndexType>> BeadNeighbors(NumberOfBeads);
        vector<pair<AtomIndexType, AtomIndexType>> BeadBonds;
        for (const auto& [Atom1, Atom2] : Structure.Bonds)
            if (Structure.ResidueOfAtom[Atom1] != Structure.ResidueOfAtom[Atom2])
                BeadBonds.emplace_back(min(Structure.ResidueOfAtom[Atom1], Structure.ResidueOfAtom[Atom2]), max(Structure.ResidueOfAtom[Atom1], Structure.ResidueOfAtom[Atom2]));
        sort(BeadBonds.begin(), BeadBonds.end());
        BeadBonds.erase(unique(BeadBonds.begin(), BeadBonds.end()), BeadBonds.end());
        for (const auto& [Bead1, Bead2] : BeadBonds)
        {
            BeadNeighbors[Bead1].push_back(Bead2);
            BeadNeighbors[Bead2].push_back(Bead1);
            Template->Bonds.push_back({ Bead1, Bead2, Length(BeadPositions[Bead1] - BeadPositions[Bead2]), Parameters.BondForceConstantInEnergyUnits * EnergyUnit });
        }
        for (auto& NeighborsOfBead : BeadNeighbors)
            sort(NeighborsOfBead.begin(), NeighborsOfBead.end());

        for (AtomIndexType Center = 0; Center < NumberOfBeads; ++Center)
            for (UnsignedInt First = 0; First < BeadNeighbors[Center].size(); ++First)
                for (UnsignedInt Second = First + 1; Second < BeadNeighbors[Center].size(); ++Second)
                    Template->Angles.push_back({ BeadNeighbors[Center][First], Center, BeadNeighbors[Center][Second], ComputeAngleBetweenThreeAtoms(BeadPositions[BeadNeighbors[Center][First]], BeadPositions[Center], BeadPositions[BeadNeighbors[Center][Second]]), Parameters.AngleForceConstantInEnergyUnits * EnergyUnit });

        for (const auto& [Bead2, Bead3] : BeadBonds)
        {
            vector<array<AtomIndexType, 4>> Quadruples;
            for (const AtomIndexType Bead1 : BeadNeighbors[Bead2])
                for (const AtomIndexType Bead4 : BeadNeighbors[Bead3])
                    if (Bead1 != Bead3 && Bead4 != Bead2 && Bead1 != Bead4 && IsDihedralWellDefined(BeadPositions[Bead1], BeadPositions[Bead2], BeadPositions[Bead3], BeadPositions[Bead4]) == true)
                        Quadruples.push_back({ Bead1, Bead2, Bead3, Bead4 });
            for (const auto& Quadruple : Quadruples)
                AddStructureBasedDihedral(Template->PeriodicDihedrals, Quadruple[0], Quadruple[1], Quadruple[2], Quadruple[3], ComputeDihedralAngle(BeadPositions[Quadruple[0]], BeadPositions[Quadruple[1]], BeadPositions[Quadruple[2]], BeadPositions[Quadruple[3]]), Parameters.DihedralEnergyInEnergyUnits * EnergyUnit / static_cast<MDSRealType>(Quadruples.size()), 1);
        }

        // two beads are in native contact when any two of their heavy atoms are closer than the cutoff and the beads are separated by more than three bonds
        const vector<vector<AtomIndexType>> WithinThreeBonds = FindVerticesWithinThreeEdges(BeadNeighbors);
        vector<pair<AtomIndexType, AtomIndexType>> Contacts;
        UniformCellGrid Grid;
        Grid.Build(Positions.data(), nullptr, NumberOfSourceAtoms, Parameters.NativeContactCutoffDistanceBetweenHeavyAtoms);
        const MDSRealType ContactCutoffSquared = Parameters.NativeContactCutoffDistanceBetweenHeavyAtoms * Parameters.NativeContactCutoffDistanceBetweenHeavyAtoms;
        for (AtomIndexType Atom = 0; Atom < NumberOfSourceAtoms; ++Atom)
            Grid.ForEachAtomNear(Positions[Atom], [&](const AtomIndexType Other)
            {
                const AtomIndexType Bead1 = Structure.ResidueOfAtom[Atom], Bead2 = Structure.ResidueOfAtom[Other];
                if (Bead2 <= Bead1 || LengthSquared(Positions[Other] - Positions[Atom]) >= ContactCutoffSquared || binary_search(WithinThreeBonds[Bead1].begin(), WithinThreeBonds[Bead1].end(), Bead2) == true)
                    return;
                Contacts.emplace_back(Bead1, Bead2);
            });
        sort(Contacts.begin(), Contacts.end());
        Contacts.erase(unique(Contacts.begin(), Contacts.end()), Contacts.end());
        vector<pair<AtomIndexType, AtomIndexType>> Springs;
        TieVerticesWithoutBonds(BeadNeighbors, BeadPositions, Contacts, Springs);
        for (const auto& [Bead1, Bead2] : Springs)
            Template->Bonds.push_back({ Bead1, Bead2, Length(BeadPositions[Bead1] - BeadPositions[Bead2]), Parameters.CoordinationSpringForceConstantInEnergyUnits * EnergyUnit });
        const MDSRealType ContactEnergyInEnergyUnits = Contacts.empty() == true ? 0.0 : clamp(Parameters.ContactEnergyPerBeadInEnergyUnits * static_cast<MDSRealType>(NumberOfBeads) / static_cast<MDSRealType>(Contacts.size()), Parameters.ContactEnergyInEnergyUnits, max(Parameters.ContactEnergyInEnergyUnits, Parameters.MaximalContactEnergyInEnergyUnits));
        for (const auto& [Bead1, Bead2] : Contacts)
            Template->NativeContacts.push_back({ Bead1, Bead2, Length(BeadPositions[Bead1] - BeadPositions[Bead2]), ContactEnergyInEnergyUnits * EnergyUnit, ContactPotentialKind::LennardJones12_10 });

        AddExcludedPairsFromLists(Template->ExcludedPairs, WithinThreeBonds);
        Template->ExcludedPairs.insert(Template->ExcludedPairs.end(), Contacts.begin(), Contacts.end());
        Template->ExcludedPairs.insert(Template->ExcludedPairs.end(), Springs.begin(), Springs.end());
        Template->IntramolecularRepulsionSigma = Parameters.NonNativeRepulsionDistance;
        Template->IntramolecularRepulsionEpsilon = Parameters.NonNativeRepulsionEnergyInEnergyUnits * EnergyUnit;
        return Template;
    }

    shared_ptr<MolecularDynamicsSystem> MolecularDynamicsSystemBuilder::BuildSystem(const IParticlesProvider& Provider, const MoleculeModelKind RequestedModel)
    {
        if (RequestedModel == MoleculeModelKind::ForceFieldFromFile)
            throw runtime_error("Molecular dynamics: request the model StructureBasedAllHeavyAtoms; particle kinds with a registered force field file use the file automatically");

        const lock_guard<mutex> Lock(Mutex);
        auto System = make_shared<MolecularDynamicsSystem>();
        vector<pair<AtomIndexType, AtomIndexType>> ExcludedPairs;
        System->SourceAtomsOfBeads.Start.push_back(0);

        const UnsignedInt NumberOfParticles = Provider.GetNumberOfParticles();
        for (UnsignedInt FirstParticle = 0; FirstParticle < NumberOfParticles; )
        {
            // one molecule = one particle, or all particles of one assembly that follow each other
            const ParticleInputDescription FirstDescription = Provider.GetParticleDescription(FirstParticle);
            UnsignedInt EndParticle = FirstParticle + 1;
            if (FirstDescription.AssemblyId != 0)
                while (EndParticle < NumberOfParticles && Provider.GetParticleDescription(EndParticle).AssemblyId == FirstDescription.AssemblyId)
                    EndParticle++;

            vector<AtomInputData> Atoms;
            vector<UnsignedInt> ParticlesStarts;
            vector<MDSRealType> ParticlesCharges;
            vector<bool> ParticlesChargesKnown;
            bool Frozen = false;
            for (UnsignedInt ParticleIndex = FirstParticle; ParticleIndex < EndParticle; ++ParticleIndex)
            {
                const ParticleInputDescription Description = Provider.GetParticleDescription(ParticleIndex);
                Frozen = Frozen || Description.Role == ParticleRoleInSimulation::FrozenEnvironment;
                ParticlesStarts.push_back(Atoms.size());
                ParticlesCharges.push_back(Description.TotalCharge);
                ParticlesChargesKnown.push_back(Description.TotalChargeKnown);
                const UnsignedInt NumberOfAtomsInParticle = Provider.GetNumberOfAtomsInParticle(ParticleIndex);
                for (UnsignedInt Atom = 0; Atom < NumberOfAtomsInParticle; ++Atom)
                    Atoms.push_back(Provider.GetAtom(ParticleIndex, Atom));
            }
            ParticlesStarts.push_back(Atoms.size());
            const UnsignedInt FirstParticleOfThisMolecule = FirstParticle;
            FirstParticle = EndParticle;
            if (Atoms.empty() == true)
                continue;

            // the template of interactions: remembered for particle kinds, built every time for assemblies of several particles
            const bool SingleParticle = EndParticle - FirstParticleOfThisMolecule == 1;
            shared_ptr<const MoleculeTemplate> Template;
            const auto ForceField = ForceFieldTopologies.find(FirstDescription.KindId);
            const bool UseForceField = SingleParticle == true && RequestedModel == MoleculeModelKind::StructureBasedAllHeavyAtoms && ForceField != ForceFieldTopologies.end();
            if (SingleParticle == true)
            {
                const TemplateKey Key{ FirstDescription.KindId, Atoms.size(), UseForceField == true ? MoleculeModelKind::ForceFieldFromFile : RequestedModel };
                if (const auto Found = RememberedTemplates.find(Key); Found != RememberedTemplates.end())
                    Template = Found->second;
                else
                {
                    if (UseForceField == true)
                        Template = BuildTemplateFromForceField(*ForceField->second, Atoms.size());
                    else
                    {
                        const auto Reference = ReferenceStructures.find(FirstDescription.KindId);
                        const bool UseReference = Reference != ReferenceStructures.end() && Reference->second.size() == Atoms.size();
                        Template = BuildTemplate(UseReference == true ? Reference->second : Atoms, ParticlesStarts, ParticlesCharges, ParticlesChargesKnown, RequestedModel);
                    }
                    RememberedTemplates[Key] = Template;
                }
            }
            else
                Template = BuildTemplate(Atoms, ParticlesStarts, ParticlesCharges, ParticlesChargesKnown, RequestedModel);

            // copy of the template into the system
            const auto Offset = static_cast<AtomIndexType>(System->Positions.size());
            const auto MoleculeIndex = static_cast<uint32_t>(System->Molecules.size());
            const auto GetSourceReference = [&](const AtomIndexType SourceAtom) -> AtomSourceReference
            {
                const UnsignedInt ParticleInMolecule = static_cast<UnsignedInt>(upper_bound(ParticlesStarts.begin(), ParticlesStarts.end() - 1, SourceAtom) - ParticlesStarts.begin()) - 1;
                return { static_cast<uint32_t>(FirstParticleOfThisMolecule + ParticleInMolecule), static_cast<AtomIndexType>(SourceAtom - ParticlesStarts[ParticleInMolecule]) };
            };

            Quaternion Rotation;
            Vector3 CenterFrom, CenterTo;
            if (Template->Model == MoleculeModelKind::ForceFieldFromFile && Template->NumberOfAtoms != Template->NumberOfSourceAtoms)
            {
                // hydrogens are taken from the coordinates file after it is rotated and shifted onto the current heavy atoms of the particle
                vector<Vector3> From, To;
                for (UnsignedInt Atom = 0; Atom < Template->NumberOfAtoms; ++Atom)
                    if (Template->SourceAtomOfAtom[Atom] != NoAtomIndex)
                    {
                        From.push_back(Template->ReferencePositions[Atom]);
                        To.push_back(Atoms[Template->SourceAtomOfAtom[Atom]].Position);
                    }
                ComputeBestSuperposition(From, To, Rotation, CenterFrom, CenterTo);
            }

            for (UnsignedInt Atom = 0; Atom < Template->NumberOfAtoms; ++Atom)
            {
                Vector3 Position;
                AtomSourceReference Source{ static_cast<uint32_t>(FirstParticleOfThisMolecule), NoAtomIndex };
                if (Template->Model == MoleculeModelKind::StructureBasedOneBeadPerResidue)
                {
                    MDSRealType Mass = 0;
                    for (UnsignedInt Index = Template->SourceAtomsOfBeads.Begin(Atom); Index < Template->SourceAtomsOfBeads.End(Atom); ++Index)
                    {
                        const AtomIndexType SourceAtom = Template->SourceAtomsOfBeads.Items[Index];
                        Position += Template->SourceAtomMasses[SourceAtom] * Atoms[SourceAtom].Position;
                        Mass += Template->SourceAtomMasses[SourceAtom];
                        System->BeadSourceAtoms.push_back(GetSourceReference(SourceAtom));
                    }
                    Position = Position / Mass;
                    Source.ParticleIndexInProvider = System->BeadSourceAtoms.back().ParticleIndexInProvider;
                }
                else if (Template->SourceAtomOfAtom[Atom] != NoAtomIndex)
                {
                    Position = Atoms[Template->SourceAtomOfAtom[Atom]].Position;
                    Source = GetSourceReference(Template->SourceAtomOfAtom[Atom]);
                }
                else
                    Position = CenterTo + Rotation.Rotate(Template->ReferencePositions[Atom] - CenterFrom);

                System->Positions.push_back(Position);
                System->Masses.push_back(Template->Masses[Atom]);
                System->Charges.push_back(Template->Charges[Atom]);
                System->NonbondedTypes.push_back(Template->NonbondedTypes[Atom]);
                System->Frozen.push_back(Frozen == true ? 1 : 0);
                System->Elements.push_back(Template->Elements[Atom]);
                System->MoleculeOfAtom.push_back(MoleculeIndex);
                System->Sources.push_back(Source);
                System->SourceAtomsOfBeads.Start.push_back(System->BeadSourceAtoms.size());
            }

            for (HarmonicBondTerm Term : Template->Bonds) { Term.Atom1 += Offset; Term.Atom2 += Offset; System->Bonds.push_back(Term); }
            for (HarmonicAngleTerm Term : Template->Angles) { Term.Atom1 += Offset; Term.Atom2 += Offset; Term.Atom3 += Offset; System->Angles.push_back(Term); }
            for (PeriodicDihedralTerm Term : Template->PeriodicDihedrals) { Term.Atom1 += Offset; Term.Atom2 += Offset; Term.Atom3 += Offset; Term.Atom4 += Offset; System->PeriodicDihedrals.push_back(Term); }
            for (HarmonicDihedralTerm Term : Template->HarmonicDihedrals) { Term.Atom1 += Offset; Term.Atom2 += Offset; Term.Atom3 += Offset; Term.Atom4 += Offset; System->HarmonicDihedrals.push_back(Term); }
            for (NativeContactTerm Term : Template->NativeContacts) { Term.Atom1 += Offset; Term.Atom2 += Offset; System->NativeContacts.push_back(Term); }
            for (ScaledPairTerm Term : Template->ScaledPairs) { Term.Atom1 += Offset; Term.Atom2 += Offset; System->ScaledPairs.push_back(Term); }
            for (const auto& [Atom1, Atom2] : Template->ExcludedPairs)
                ExcludedPairs.emplace_back(Atom1 + Offset, Atom2 + Offset);

            MoleculeDescription Molecule;
            Molecule.FirstAtom = Offset;
            Molecule.NumberOfAtoms = Template->NumberOfAtoms;
            Molecule.FirstParticleInProvider = static_cast<uint32_t>(System->ParticlesOfMolecules.size());
            Molecule.NumberOfParticlesInProvider = static_cast<uint32_t>(EndParticle - FirstParticleOfThisMolecule);
            Molecule.Model = Template->Model;
            Molecule.Frozen = Frozen == true ? 1 : 0;
            System->Molecules.push_back(Molecule);
            for (UnsignedInt ParticleIndex = FirstParticleOfThisMolecule; ParticleIndex < EndParticle; ++ParticleIndex)
                System->ParticlesOfMolecules.push_back(static_cast<uint32_t>(ParticleIndex));
            System->IntramolecularRepulsionSigma.push_back(Template->IntramolecularRepulsionSigma);
            System->IntramolecularRepulsionEpsilon.push_back(Template->IntramolecularRepulsionEpsilon);
        }

        // lists of excluded atoms of every atom, sorted
        const UnsignedInt NumberOfAtoms = System->Positions.size();
        vector<UnsignedInt> Counts(NumberOfAtoms + 1, 0);
        for (const auto& [Atom1, Atom2] : ExcludedPairs)
        {
            Counts[Atom1 + 1]++;
            Counts[Atom2 + 1]++;
        }
        partial_sum(Counts.begin(), Counts.end(), Counts.begin());
        System->Exclusions.Start = Counts;
        System->Exclusions.Items.resize(Counts[NumberOfAtoms]);
        vector<UnsignedInt> NextFree(Counts.begin(), Counts.end() - 1);
        for (const auto& [Atom1, Atom2] : ExcludedPairs)
        {
            System->Exclusions.Items[NextFree[Atom1]++] = Atom2;
            System->Exclusions.Items[NextFree[Atom2]++] = Atom1;
        }
        for (UnsignedInt Atom = 0; Atom < NumberOfAtoms; ++Atom)
            sort(System->Exclusions.Items.begin() + static_cast<SignedInt>(System->Exclusions.Start[Atom]), System->Exclusions.Items.begin() + static_cast<SignedInt>(System->Exclusions.Start[Atom + 1]));

        System->Velocities.assign(NumberOfAtoms, Vector3{});
        System->PositionsWhenBuilt = System->Positions;
        System->NonbondedTypesDescriptions = NonbondedTypesDescriptions;
        System->ForceFieldSources = ForceFieldSources;
        System->StructureBasedEnergyUnit = (RequestedModel == MoleculeModelKind::StructureBasedOneBeadPerResidue ? CoarseGrainedModelParameters.EnergyUnitInUnitsOfThermalEnergy : AllAtomModelParameters.EnergyUnitInUnitsOfThermalEnergy) * Environment.GetThermalEnergyInKcalPerMol();
        return System;
    }

    void MolecularDynamicsSystemBuilder::WritePositionsBackToParticles(MolecularDynamicsSystem& System, IParticlesProvider& Provider)
    {
        vector<Vector3> From, To;
        for (const MoleculeDescription& Molecule : System.Molecules)
        {
            if (Molecule.Frozen != 0)
                continue;
            if (Molecule.Model == MoleculeModelKind::StructureBasedOneBeadPerResidue)
            {
                // The atoms of every residue follow their bead as one rigid group: they are shifted by the displacement of the bead and rotated by the rotation
                // of the surroundings of the bead (the best rotation that puts the old positions of the beads closer than 12 A onto their new positions).
                // So a residue turns together with its part of the molecule when the molecule tumbles or when one domain moves relative to another.
                const MDSRealType NeighborhoodRadius = 12.0;
                const AtomIndexType First = Molecule.FirstAtom, Count = Molecule.NumberOfAtoms;
                UniformCellGrid Grid;
                Grid.Build(System.PositionsWhenBuilt.data() + First, nullptr, Count, NeighborhoodRadius);
                for (AtomIndexType Bead = First; Bead < First + Count; ++Bead)
                {
                    From.clear();
                    To.clear();
                    const Vector3 OldBeadPosition = System.PositionsWhenBuilt[Bead];
                    Grid.ForEachAtomNear(OldBeadPosition, [&](const AtomIndexType LocalIndex)
                    {
                        if (LengthSquared(System.PositionsWhenBuilt[First + LocalIndex] - OldBeadPosition) < NeighborhoodRadius * NeighborhoodRadius)
                        {
                            From.push_back(System.PositionsWhenBuilt[First + LocalIndex]);
                            To.push_back(System.Positions[First + LocalIndex]);
                        }
                    });
                    Quaternion Rotation;
                    if (From.size() >= 3)
                    {
                        Vector3 CenterFrom, CenterTo;
                        ComputeBestSuperposition(From, To, Rotation, CenterFrom, CenterTo);
                    }
                    for (UnsignedInt Index = System.SourceAtomsOfBeads.Begin(Bead); Index < System.SourceAtomsOfBeads.End(Bead); ++Index)
                    {
                        const AtomSourceReference& Source = System.BeadSourceAtoms[Index];
                        const Vector3 OldAtomPosition = Provider.GetAtom(Source.ParticleIndexInProvider, Source.AtomIndexInParticle).Position;
                        Provider.SetAtomPosition(Source.ParticleIndexInProvider, Source.AtomIndexInParticle, System.Positions[Bead] + Rotation.Rotate(OldAtomPosition - OldBeadPosition));
                    }
                }
                // the next call moves the atoms relative to the positions written now
                for (AtomIndexType Bead = First; Bead < First + Count; ++Bead)
                    System.PositionsWhenBuilt[Bead] = System.Positions[Bead];
            }
            else
                for (AtomIndexType Atom = Molecule.FirstAtom; Atom < Molecule.FirstAtom + Molecule.NumberOfAtoms; ++Atom)
                    if (System.Sources[Atom].AtomIndexInParticle != NoAtomIndex)
                        Provider.SetAtomPosition(System.Sources[Atom].ParticleIndexInProvider, System.Sources[Atom].AtomIndexInParticle, System.Positions[Atom]);
            for (uint32_t Index = Molecule.FirstParticleInProvider; Index < Molecule.FirstParticleInProvider + Molecule.NumberOfParticlesInProvider; ++Index)
                Provider.FinishUpdateOfParticle(System.ParticlesOfMolecules[Index]);
        }
    }
}
