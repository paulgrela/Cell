
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_NEIGHBOR_LIST_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_NEIGHBOR_LIST_H

// FINDING ATOMS THAT ARE CLOSE TO EACH OTHER
//
// Checking all pairs of N atoms costs N * N operations: impossible for a ribosome (150 thousand atoms = 10^10 pairs in every step).
// Two classical tools reduce it to about N * (number of real neighbors):
//   1) UniformCellGrid  - space is cut into cubes not smaller than the cutoff, so neighbors of an atom are only in its cube and in the 26 cubes around it;
//   2) lists of neighbors (Verlet lists) - for every atom the list of atoms closer than cutoff + skin is stored and reused in the next steps
//      until some atom has moved more than skin / 2; only then the lists are built again.
// The lists are "full": if B is on the list of A then A is on the list of B. This is what the rule "the owner computes" needs (see ParallelExecution.h).

#include <vector>
#include <algorithm>

#include "CellEngineMolecularDynamicsSimulationTypes.h"

namespace CellEngineMDS
{
    class UniformCellGrid
    {
    public:
        // Subset = nullptr: all atoms 0 .. NumberOfAtoms - 1 are put into the grid; otherwise only atoms Subset[0 .. NumberOfAtoms - 1]
        void Build(const Vector3* PositionsParam, const AtomIndexType* Subset, UnsignedInt NumberOfAtoms, MDSRealType MinimalCellSize);
    public:
        [[nodiscard]] bool IsEmpty() const { return CellAtoms.empty(); }
        // calls Function(AtomIndex) for every atom of the grid that lies in the cube of the point or in one of the 26 cubes around it
        template <class FunctionType>
        void ForEachAtomNear(const Vector3& Point, FunctionType&& Function) const
        {
            if (CellAtoms.empty() == true)
                return;
            const SignedInt CellX = GetCellCoordinate(Point.X, Origin.X, NumberOfCellsX), CellY = GetCellCoordinate(Point.Y, Origin.Y, NumberOfCellsY), CellZ = GetCellCoordinate(Point.Z, Origin.Z, NumberOfCellsZ);
            for (SignedInt Z = std::max<SignedInt>(CellZ - 1, 0); Z <= std::min<SignedInt>(CellZ + 1, NumberOfCellsZ - 1); ++Z)
                for (SignedInt Y = std::max<SignedInt>(CellY - 1, 0); Y <= std::min<SignedInt>(CellY + 1, NumberOfCellsY - 1); ++Y)
                    for (SignedInt X = std::max<SignedInt>(CellX - 1, 0); X <= std::min<SignedInt>(CellX + 1, NumberOfCellsX - 1); ++X)
                    {
                        const UnsignedInt Cell = static_cast<UnsignedInt>((Z * NumberOfCellsY + Y) * NumberOfCellsX + X);
                        for (UnsignedInt Index = CellStart[Cell]; Index < CellStart[Cell + 1]; ++Index)
                            Function(CellAtoms[Index]);
                    }
        }
        // number of atoms in the 27 cubes around the point: a cheap estimate of the cost of computing the force on an atom at this point
        [[nodiscard]] UnsignedInt CountAtomsNear(const Vector3& Point) const;
    private:
        [[nodiscard]] SignedInt GetCellCoordinate(const MDSRealType Coordinate, const MDSRealType OriginCoordinate, const SignedInt NumberOfCells) const
        {
            const auto Cell = static_cast<SignedInt>(std::floor((Coordinate - OriginCoordinate) * InverseCellSize));
            return Cell < 0 ? 0 : (Cell >= NumberOfCells ? NumberOfCells - 1 : Cell);
        }
    private:
        Vector3 Origin{};
        MDSRealType InverseCellSize{ 1 };
        SignedInt NumberOfCellsX{ 1 }, NumberOfCellsY{ 1 }, NumberOfCellsZ{ 1 };
        std::vector<UnsignedInt> CellStart;
        std::vector<AtomIndexType> CellAtoms;
    };

    // lists of neighbors of the atoms FirstAtom .. EndAtom - 1 (the atoms owned by one thread)
    struct NeighborListSegment
    {
        AtomIndexType FirstAtom{ 0 }, EndAtom{ 0 };
        // neighbors of atom FirstAtom + k: Items[Start[k]] .. Items[Start[k + 1] - 1]; the first ones, up to IntramolecularEnd[k], belong to the same molecule as the atom
        std::vector<UnsignedInt> Start;
        std::vector<UnsignedInt> IntramolecularEnd;
        std::vector<AtomIndexType> Items;
    };

    struct NeighborListBuildInput
    {
        const Vector3* Positions{ nullptr };
        const std::uint32_t* MoleculeOfAtom{ nullptr };
        const std::uint8_t* Frozen{ nullptr };           // lists are not built for frozen atoms (no force is needed for them) but frozen atoms are neighbors of mobile ones
        const std::uint8_t* IsCentralAtom{ nullptr };    // nullptr: every atom has a list; otherwise only atoms with a non-zero flag (for example only charged atoms)
        const IndexLists* Exclusions{ nullptr };
        MDSRealType CutoffWithSkin{ 0 };
        bool SkipAllPairsInsideMolecules{ false };       // rigid bodies: atoms of the same body do not interact
    };

    void BuildNeighborListSegment(const UniformCellGrid& Grid, const NeighborListBuildInput& Input, AtomIndexType FirstAtom, AtomIndexType EndAtom, NeighborListSegment& Segment);
}

#endif
