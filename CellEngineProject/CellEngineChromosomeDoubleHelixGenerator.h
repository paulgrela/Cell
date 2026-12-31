
#ifndef CELL_ENGINE_CHROMOSOME_DOUBLE_HELIX_GENERATOR_H
#define CELL_ENGINE_CHROMOSOME_DOUBLE_HELIX_GENERATOR_H

#include <vector>
#include <cstdint>

#include "CellEngineTypes.h"
#include "CellEngineChromosomeChainGenerator.h"

// [HELIX 2026-12] NEW FILE
//
// WHAT THIS FILE DOES
//
// CellEngineChromosomeChainGenerator produces the AXIS of the chromosome - a closed, self avoiding curve of beads 3.4 nm apart, which is
// the contour length of 10 base pairs of B-DNA. This file turns that axis into the positions of SINGLE NUCLEOTIDES of both strands.
//
// WHY THE NUCLEOTIDES CAN NOT SIT ON THE AXIS
//
// Two base pairs of B-DNA are 0.34 nm apart along the axis. One voxel at 1024^3 is 0.5 nm. So if a nucleotide were placed on the axis,
// one and a half nucleotides would fall into the same voxel, and a voxel holds one particle. Placing them on the axis therefore makes
// nucleotide resolution impossible, whatever the code does.
//
// Real nucleotides do not sit on the axis. The two sugar phosphate backbones wind around it at a radius of about 1.0 nm, making one turn
// every 10.5 base pairs. The arc which one backbone travels per base pair is then
//
//     sqrt( (2 pi * 1.0 nm)^2 + (10.5 * 0.34 nm)^2 ) / 10.5 = 0.69 nm
//
// which is LONGER than a voxel of 0.5 nm. So the physically correct placement is also the one which gives every nucleotide a voxel of its
// own, and no special case is needed to make it fit. At 512^3 (1.0 nm) and 256^3 (2.0 nm) even 0.69 nm is shorter than a voxel, so
// nucleotide resolution is geometrically impossible there and the generator keeps one particle per bead of 10 base pairs instead.
//
// THE FRAME ALONG THE CURVE
//
// To wind a helix around a curve, a local frame is needed at every point: the tangent, and two directions across it. Taking the normal of
// the curve itself (the Frenet frame) is wrong here, because it flips over wherever the curve is momentarily straight, and the helix would
// jump by half a turn. This file uses a ROTATION MINIMIZING FRAME, carried along the curve by the double reflection method of Wang, Jüttler,
// Zheng and Liu (2008): two reflections carry the frame from one point to the next with no twist of its own, which is exactly what is
// wanted, because the twist of DNA comes from the 10.5 base pairs per turn and not from the shape of the curve.
//
// The frame is carried round a CLOSED curve, so after the last point it does not in general come back to where it started. The leftover
// angle is spread evenly over all the points, which closes the helix smoothly instead of leaving one visible seam.

struct NucleotideOfChromosomePosition
{
    double X;
    double Y;
    double Z;
};

struct DoubleHelixParameters
{
    // the measured geometry of B-DNA
    double RadiusOfBackboneInNm{ 1.0 };
    double RisePerBasePairInNm{ 0.34 };
    double NumberOfBasePairsPerTurn{ 10.5 };
    // the angle between the two backbones around the axis, which makes the minor and the major groove
    double AngleBetweenStrandsInDegrees{ 143.0 };
    UnsignedInt NumberOfBasePairsOfGenome{ 543379 };
};

struct DoubleHelixStatistics
{
    UnsignedInt NumberOfBasePairsGenerated{};
    UnsignedInt NumberOfNucleotidesGenerated{};
    double LengthOfAxisInNm{};
    double MeanDistanceBetweenNeighbourNucleotidesInNm{};
    double MinimalDistanceBetweenNucleotidesOfBothStrandsInNm{};
    double AngleOfClosureOfFrameInDegrees{};
    double TimeOfGenerationInSeconds{};
    // filled by the drawing into the voxel space, not by the geometry - see CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGeneratorNucleotides.cpp
    UnsignedInt NumberOfNucleotidesMovedToFreeVoxel{};
    UnsignedInt NumberOfNucleotidesNotPlaced{};
    // [AD 3 2026-12] how many points of the axis had to be pushed out of a particle which already stood in the space
    UnsignedInt NumberOfPointsOfAxisPushedOutOfObstacles{};
};

class CellEngineChromosomeDoubleHelixGenerator
{
private:
    DoubleHelixParameters Parameters;
    DoubleHelixStatistics Statistics;
private:
    // the axis resampled to one point per base pair, and the rotation minimizing frame at each of those points
    std::vector<NucleotideOfChromosomePosition> PointsOfAxis;
    std::vector<NucleotideOfChromosomePosition> TangentsOfAxis;
    std::vector<NucleotideOfChromosomePosition> NormalsOfAxis;
private:
    // the two strands, one position per base pair in each
    std::vector<NucleotideOfChromosomePosition> NucleotidesOfFirstStrand;
    std::vector<NucleotideOfChromosomePosition> NucleotidesOfSecondStrand;
private:
    [[nodiscard]] static double GetLengthOfClosedCurve(const std::vector<ChromosomeBeadPosition>& Beads);
    void ResampleAxisToOnePointPerBasePair(const std::vector<ChromosomeBeadPosition>& Beads, UnsignedInt NumberOfBasePairs);
    UnsignedInt PushPointsOfAxisOutOfObstacles(const std::vector<ChromosomeObstacleSphere>& Obstacles, double MarginInNm, UnsignedInt NumberOfPasses);
    UnsignedInt PushPointsOfAxisOutOfObstaclesInOnePass(const std::vector<ChromosomeObstacleSphere>& Obstacles, double MarginInNm);
    static bool PushOnePointOfAxisOutOfOneObstacle(NucleotideOfChromosomePosition& PointOfAxis, const ChromosomeObstacleSphere& ObstacleObject, double MarginInNm);
    void ComputeTangentsOfAxis();
    void CarryRotationMinimizingFrameAlongAxis();
    void SpreadAngleOfClosureOverAllPointsOfAxis();
    void PlaceNucleotidesOfBothStrandsAroundAxis();
    void MeasureStatisticsOfGeneratedNucleotides();
public:
    // Beads is the axis from CellEngineChromosomeChainGenerator; the result is one position per base pair in each strand
    bool GenerateNucleotidesOfBothStrands(const std::vector<ChromosomeBeadPosition>& Beads, const DoubleHelixParameters& ParametersParam, const std::vector<ChromosomeObstacleSphere>& Obstacles = std::vector<ChromosomeObstacleSphere>(), double MarginOfPushingOutOfObstaclesInNm = 0.0);
public:
    [[nodiscard]] const std::vector<NucleotideOfChromosomePosition>& GetNucleotidesOfFirstStrand() const { return NucleotidesOfFirstStrand; }
    [[nodiscard]] const std::vector<NucleotideOfChromosomePosition>& GetNucleotidesOfSecondStrand() const { return NucleotidesOfSecondStrand; }
    [[nodiscard]] const DoubleHelixStatistics& GetStatistics() const { return Statistics; }
public:
    // the arc which one backbone travels per base pair - this is what has to be longer than a voxel
    [[nodiscard]] static double GetArcPerNucleotideInNm(const DoubleHelixParameters& ParametersParam);
    // true when one particle per nucleotide fits the grid of a space of this size, false when it has to stay at one particle per bead
    [[nodiscard]] static bool CanEveryNucleotideHaveItsOwnVoxel(UnsignedInt SizeOfSimulationSpaceInEachDimension);
};

#endif
