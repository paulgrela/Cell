
#include <algorithm>

#include "CellEngineMolecularDynamicsSimulationNeighborList.h"

namespace CellEngineMDS
{
    void UniformCellGrid::Build(const Vector3* PositionsParam, const AtomIndexType* Subset, const UnsignedInt NumberOfAtoms, const MDSRealType MinimalCellSize)
    {
        CellStart.clear();
        CellAtoms.clear();
        NumberOfCellsX = NumberOfCellsY = NumberOfCellsZ = 1;
        if (NumberOfAtoms == 0)
            return;

        const auto GetAtom = [&](const UnsignedInt Index) -> AtomIndexType { return Subset != nullptr ? Subset[Index] : static_cast<AtomIndexType>(Index); };

        Vector3 Minimum = PositionsParam[GetAtom(0)], Maximum = Minimum;
        for (UnsignedInt Index = 1; Index < NumberOfAtoms; ++Index)
        {
            const Vector3& Position = PositionsParam[GetAtom(Index)];
            Minimum.X = std::min(Minimum.X, Position.X); Minimum.Y = std::min(Minimum.Y, Position.Y); Minimum.Z = std::min(Minimum.Z, Position.Z);
            Maximum.X = std::max(Maximum.X, Position.X); Maximum.Y = std::max(Maximum.Y, Position.Y); Maximum.Z = std::max(Maximum.Z, Position.Z);
        }
        Origin = Minimum;

        // cubes are never smaller than MinimalCellSize (correctness) but can be larger: when atoms are spread over a huge empty volume the number of cubes is limited
        // to a few times the number of atoms so that memory and the time of building stay proportional to the number of atoms
        const Vector3 Size = Maximum - Minimum;
        const MDSRealType LargestSize = std::max({ Size.X, Size.Y, Size.Z, 1.0 });
        MDSRealType CellSize = std::min(MinimalCellSize, LargestSize + 1.0);
        const MDSRealType MaximalNumberOfCells = std::max<MDSRealType>(64.0, 4.0 * static_cast<MDSRealType>(NumberOfAtoms));
        while (true)
        {
            NumberOfCellsX = std::max<SignedInt>(1, static_cast<SignedInt>(Size.X / CellSize) + 1);
            NumberOfCellsY = std::max<SignedInt>(1, static_cast<SignedInt>(Size.Y / CellSize) + 1);
            NumberOfCellsZ = std::max<SignedInt>(1, static_cast<SignedInt>(Size.Z / CellSize) + 1);
            if (static_cast<MDSRealType>(NumberOfCellsX) * static_cast<MDSRealType>(NumberOfCellsY) * static_cast<MDSRealType>(NumberOfCellsZ) <= MaximalNumberOfCells)
                break;
            CellSize *= 1.26;
        }
        InverseCellSize = 1.0 / CellSize;

        // counting sort of atoms by the number of their cube
        const UnsignedInt NumberOfCells = static_cast<UnsignedInt>(NumberOfCellsX * NumberOfCellsY * NumberOfCellsZ);
        std::vector<UnsignedInt> CellOfAtom(NumberOfAtoms);
        CellStart.assign(NumberOfCells + 1, 0);
        for (UnsignedInt Index = 0; Index < NumberOfAtoms; ++Index)
        {
            const Vector3& Position = PositionsParam[GetAtom(Index)];
            const SignedInt CellX = GetCellCoordinate(Position.X, Origin.X, NumberOfCellsX), CellY = GetCellCoordinate(Position.Y, Origin.Y, NumberOfCellsY), CellZ = GetCellCoordinate(Position.Z, Origin.Z, NumberOfCellsZ);
            CellOfAtom[Index] = static_cast<UnsignedInt>((CellZ * NumberOfCellsY + CellY) * NumberOfCellsX + CellX);
            CellStart[CellOfAtom[Index] + 1]++;
        }
        for (UnsignedInt Cell = 0; Cell < NumberOfCells; ++Cell)
            CellStart[Cell + 1] += CellStart[Cell];
        CellAtoms.resize(NumberOfAtoms);
        std::vector<UnsignedInt> NextFree(CellStart.begin(), CellStart.end() - 1);
        for (UnsignedInt Index = 0; Index < NumberOfAtoms; ++Index)
            CellAtoms[NextFree[CellOfAtom[Index]]++] = GetAtom(Index);
    }

    UnsignedInt UniformCellGrid::CountAtomsNear(const Vector3& Point) const
    {
        if (CellAtoms.empty() == true)
            return 0;
        UnsignedInt Count = 0;
        const SignedInt CellX = GetCellCoordinate(Point.X, Origin.X, NumberOfCellsX), CellY = GetCellCoordinate(Point.Y, Origin.Y, NumberOfCellsY), CellZ = GetCellCoordinate(Point.Z, Origin.Z, NumberOfCellsZ);
        for (SignedInt Z = std::max<SignedInt>(CellZ - 1, 0); Z <= std::min<SignedInt>(CellZ + 1, NumberOfCellsZ - 1); ++Z)
            for (SignedInt Y = std::max<SignedInt>(CellY - 1, 0); Y <= std::min<SignedInt>(CellY + 1, NumberOfCellsY - 1); ++Y)
                for (SignedInt X = std::max<SignedInt>(CellX - 1, 0); X <= std::min<SignedInt>(CellX + 1, NumberOfCellsX - 1); ++X)
                {
                    const UnsignedInt Cell = static_cast<UnsignedInt>((Z * NumberOfCellsY + Y) * NumberOfCellsX + X);
                    Count += CellStart[Cell + 1] - CellStart[Cell];
                }
        return Count;
    }

    void BuildNeighborListSegment(const UniformCellGrid& Grid, const NeighborListBuildInput& Input, const AtomIndexType FirstAtom, const AtomIndexType EndAtom, NeighborListSegment& Segment)
    {
        Segment.FirstAtom = FirstAtom;
        Segment.EndAtom = EndAtom;
        const UnsignedInt NumberOfAtomsInSegment = EndAtom - FirstAtom;
        Segment.Start.assign(NumberOfAtomsInSegment + 1, 0);
        Segment.IntramolecularEnd.assign(NumberOfAtomsInSegment, 0);
        Segment.Items.clear();

        const MDSRealType CutoffSquared = Input.CutoffWithSkin * Input.CutoffWithSkin;
        std::vector<AtomIndexType> NeighborsInOtherMolecules;

        for (AtomIndexType Atom = FirstAtom; Atom < EndAtom; ++Atom)
        {
            const UnsignedInt LocalIndex = Atom - FirstAtom;
            Segment.Start[LocalIndex] = Segment.Items.size();

            const bool HasList = (Input.Frozen == nullptr || Input.Frozen[Atom] == 0) && (Input.IsCentralAtom == nullptr || Input.IsCentralAtom[Atom] != 0);
            if (HasList == true)
            {
                const Vector3 Position = Input.Positions[Atom];
                const std::uint32_t Molecule = Input.MoleculeOfAtom[Atom];
                const AtomIndexType* ExclusionsBegin = nullptr;
                const AtomIndexType* ExclusionsEnd = nullptr;
                if (Input.Exclusions != nullptr && Input.Exclusions->Start.empty() == false)
                {
                    ExclusionsBegin = Input.Exclusions->Items.data() + Input.Exclusions->Start[Atom];
                    ExclusionsEnd = Input.Exclusions->Items.data() + Input.Exclusions->Start[Atom + 1];
                }

                NeighborsInOtherMolecules.clear();
                Grid.ForEachAtomNear(Position, [&](const AtomIndexType Other)
                {
                    if (Other == Atom)
                        return;
                    // rigid bodies: most atoms near an atom belong to its own body, so this cheap test comes before the computation of the distance
                    const bool SameMolecule = Input.MoleculeOfAtom[Other] == Molecule;
                    if (SameMolecule == true && Input.SkipAllPairsInsideMolecules == true)
                        return;
                    const Vector3 Delta = Input.Positions[Other] - Position;
                    if (LengthSquared(Delta) >= CutoffSquared)
                        return;
                    if (SameMolecule == true)
                    {
                        if (ExclusionsBegin != ExclusionsEnd && std::binary_search(ExclusionsBegin, ExclusionsEnd, Other) == true)
                            return;
                        Segment.Items.push_back(Other);
                    }
                    else
                        NeighborsInOtherMolecules.push_back(Other);
                });
                Segment.IntramolecularEnd[LocalIndex] = Segment.Items.size();
                Segment.Items.insert(Segment.Items.end(), NeighborsInOtherMolecules.begin(), NeighborsInOtherMolecules.end());
            }
            else
                Segment.IntramolecularEnd[LocalIndex] = Segment.Items.size();
        }
        Segment.Start[NumberOfAtomsInSegment] = Segment.Items.size();
    }
}
