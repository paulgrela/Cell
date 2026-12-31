
#ifndef CELL_ENGINE_CHROMOSOME_CHAIN_GENERATOR_H
#define CELL_ENGINE_CHROMOSOME_CHAIN_GENERATOR_H

#include <vector>
#include <cstdint>

#include "CellEngineTypes.h"
#include "CellEngineParticlesPhysicalSizesInVoxelSpace.h"

// [CHROMOSOME 2026-12] NEW FILE: the shape of a circular bacterial chromosome in NANOMETRES, without voxels and without particles.
//
// The algorithm follows the one used for JCVI-syn3A by Gilbert and coworkers (sc_chain_generation, Front. Cell Dev. Biol. 2023,
// section 2.4.2) and by the 4D whole cell model (Cell 2026). A CLOSED curve exists from the first step and is never grown from a free
// end, so there is no dead end to back out of and no limit of time is needed - walking nucleotide by nucleotide, as the former
// algorithm did, cannot finish at all, because a self-avoiding walk in a confined volume dies out exponentially with its length.
//
// Three stages:
//   1. GROWTH - every segment is replaced by two segments OF THE SAME LENGTH, with the new vertex at the apex of an equilateral
//      triangle turned at random around the segment. The contour doubles and the length of a segment does not change, which is the only
//      way to put 185 micrometres of chain inside a sphere of 190 nanometres. Self-avoidance and avoidance of the ribosomes are checked
//      BETWEEN SEGMENTS, not only between their ends, so a long segment cannot pass through a ribosome or through another segment.
//   2. RESOLUTION - plain midpoints raise the number of beads to the number asked for without changing the contour or the shape.
//      The straight runs this leaves between the vertices of stage 1 are what gives the chain its persistence length.
//   3. RELAXATION - local Monte Carlo moves with bond, bending and penalty energy clean up what is left.
//
// The result is a list of beads in nanometres. One bead holds BasePairsPerBead base pairs of DOUBLE stranded DNA (10 by default, which
// is 3.4 nm of contour and the diameter of the sphere of one bead), so the chromosome of Syn3A is 54338 beads. The caller turns the
// beads into particles and voxels - this class knows nothing about either.

struct ChromosomeBeadPosition
{
    double X{};
    double Y{};
    double Z{};
};

// a sphere which the chain must avoid - a ribosome, or any other large particle already placed in the cell
struct ChromosomeObstacleSphere
{
    double X{};
    double Y{};
    double Z{};
    double RadiusInNm{};
};

struct ChromosomeChainParameters
{
    UnsignedInt NumberOfBeads = 54338;                  // 543379 bp of Syn3A at 10 bp per bead - the MOST beads the chain may have
    UnsignedInt GenomeLengthInBasePairs = 543379;       // the whole genome, which the beads share between them
    bool TakeNumberOfBeadsFromAchievedContourLength = true;  // true = fewer beads of more base pairs each when the cell cannot hold the whole contour
    double BeadRadiusInNm = 1.7;                        // radius of the sphere of one bead = half of the contour length of 10 bp
    double ExtraClearanceFromTheChainInNm = 0.0;        // [AD 3] kept BEYOND the two bead radii, so the helices of two pieces of chain cannot share voxels
    double MarginOfAvoidanceOfObstaclesInNm = 0.0;      // [AD 3] how far the axis keeps from the surface of a ribosome; 0 = the radius of a bead, as before
    double BeadSpacingInNm = 3.4;                       // contour length of 10 bp of dsDNA (10 x 0.34 nm)
    double ConfiningRadiusInNm = 190.0;                 // smaller than the 200 nm of the cell, so the chain never touches the membrane
    double PersistenceLengthInNm = 45.0;                // linear persistence length of naked dsDNA
    UnsignedInt NumberOfBeadsOfStartPolygon = 12;       // vertices of the closed curve before the first split
    UnsignedInt NumberOfBeadsPerSegmentOfGrowth = 16;   // length of a segment during the growth, in beads (16 x 3.4 nm = 54.4 nm)
    UnsignedInt NumberOfCornerCuttings = 2;             // roundings of the sharp corners left by the growth, before the resolution is raised
    UnsignedInt NumberOfRelaxationSweeps = 30;          // sweeps of local moves after the refinement, 0 = none
    UnsignedInt NumberOfTriesForOnePosition = 16;       // tries of a new vertex before a segment is left unsplit
    std::uint64_t Seed = 777;                           // 0 = take a seed from the clock
};

struct ChromosomeChainStatistics
{
    UnsignedInt NumberOfSplitsOfGrowth = 0;
    UnsignedInt NumberOfSegmentsWhichCouldNotBeSplit = 0;
    UnsignedInt NumberOfRefinementsOfResolution = 0;
    UnsignedInt NumberOfBeadsGenerated = 0;
    UnsignedInt NumberOfBasePairsPerBead = 0;
    UnsignedInt NumberOfOverlappingBeads = 0;
    UnsignedInt NumberOfBeadsOutsideConfiningSphere = 0;
    UnsignedInt NumberOfBeadsOverlappingObstacles = 0;
    UnsignedInt NumberOfAcceptedRelaxationMoves = 0;
    UnsignedInt NumberOfOverlappingBeadsBeforeRelaxation = 0;
    double ContourLengthInNm = 0.0;
    double AchievedBeadSpacingInNm = 0.0;
    double RadiusOfGyrationInNm = 0.0;
    double MeasuredPersistenceLengthInNm = 0.0;
    double TimeOfGenerationInSeconds = 0.0;
};

class CellEngineChromosomeChainGenerator
{
private:
    std::vector<ChromosomeBeadPosition> Beads;
    std::vector<ChromosomeObstacleSphere> Obstacles;
    ChromosomeChainParameters Parameters;
    ChromosomeChainStatistics Statistics;
private:
    std::uint64_t RandomState{};
private:
    // One grid of cells over the confining sphere, used both for the beads themselves and for points sampled along the segments.
    // Every position carries the tag of what it belongs to - a bead index, or the index of the segment it was sampled from - and a query
    // can ignore up to three tags. Kept as one head per cell and one next per position, so there is no vector per cell.
    std::vector<ChromosomeBeadPosition> PositionsInHashGrid;
    std::vector<SignedInt> TagsOfPositionsInHashGrid;
    std::vector<SignedInt> HeadOfCellOfHashGrid;
    std::vector<SignedInt> NextPositionInCellOfHashGrid;
    double CellSizeOfHashGrid{};
    SignedInt NumberOfCellsOfHashGridInOneDimension{};
private:
    double GetNextRandomDouble();
    ChromosomeBeadPosition GetRandomUnitVector();
private:
    void BuildHashGridOverBeads(double CellSize);
    void BuildHashGridOverPointsSampledAlongChain(double CellSize, double StepOfSampling);
    void AddPositionToHashGrid(const ChromosomeBeadPosition& Position, SignedInt Tag);
    [[nodiscard]] UnsignedInt GetNumberOfPositionsTooCloseToPosition(const ChromosomeBeadPosition& Position, double MinimalDistance, SignedInt TagToIgnore1, SignedInt TagToIgnore2, SignedInt TagToIgnore3) const;
private:
    [[nodiscard]] bool IsPositionInsideConfiningSphere(const ChromosomeBeadPosition& Position, double Margin) const;
    [[nodiscard]] bool IsPositionInsideAnyObstacle(const ChromosomeBeadPosition& Position, double Margin) const;
    [[nodiscard]] bool IsSegmentCrossingAnyObstacle(const ChromosomeBeadPosition& PositionOfStart, const ChromosomeBeadPosition& PositionOfEnd, double Margin) const;
    [[nodiscard]] bool IsSegmentTooCloseToTheChain(const ChromosomeBeadPosition& PositionOfStart, const ChromosomeBeadPosition& PositionOfEnd, double StepOfSampling, SignedInt TagToIgnore1, SignedInt TagToIgnore2, SignedInt TagToIgnore3) const;
private:
    void CreateStartPolygonOfClosedCurve(double LengthOfSegment);
    UnsignedInt SplitSegmentsKeepingTheirLength(double LengthOfSegment, UnsignedInt NumberOfSegmentsToSplit);
    void RefineResolutionOnceWithPlainMidpoints();
    void SmoothCornersOnceWithCornerCutting();
    void ResampleClosedCurveToUniformSpacing(UnsignedInt NumberOfBeadsOfResult);
    void RelaxClosedCurveWithLocalMoves(UnsignedInt NumberOfSweeps);
private:
    [[nodiscard]] double GetContourLengthOfClosedCurve() const;
    // [ONE STEP = ONE VOXEL 2026-12] NEW: makes the chain the length it was asked for, keeping its shape untouched
    void StretchChainToTheContourLengthWhichWasAskedFor(double TargetContourLengthInNm);
    [[nodiscard]] double GetPenaltyEnergyOfPositionOfBead(const ChromosomeBeadPosition& Position, UnsignedInt IndexOfBead) const;
    [[nodiscard]] UnsignedInt CountOverlappingBeads();
    void MeasureStatisticsOfGeneratedChain();
public:
    bool GenerateCircularChromosome(const ChromosomeChainParameters& ParametersParam, const std::vector<ChromosomeObstacleSphere>& ObstaclesParam);
public:
    [[nodiscard]] const std::vector<ChromosomeBeadPosition>& GetBeads() const { return Beads; }
    [[nodiscard]] const ChromosomeChainStatistics& GetStatistics() const { return Statistics; }
public:
    // the parameters which fit a voxel space of the given size - one bead must never be smaller than one voxel
    [[nodiscard]] static ChromosomeChainParameters GetParametersForVoxelSpaceOfSize(UnsignedInt SizeOfSimulationSpaceInEachDimension, UnsignedInt GenomeLengthInBasePairs);
    // nanometres of one voxel - the cell radius is 0.390625 of the edge of the box in every configuration, and Syn3A has a radius of 200 nm
    [[nodiscard]] static double GetNanometresPerVoxel(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
    {
        // delegates, so the override which lets a box stand for a part of a bigger box reaches the chromosome as well
        return CellEngineParticlesPhysicalSizesInVoxelSpace::GetNanometresPerVoxel(SizeOfSimulationSpaceInEachDimension);
    }
};

#endif
