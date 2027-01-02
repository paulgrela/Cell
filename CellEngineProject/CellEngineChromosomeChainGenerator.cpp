
#include <cmath>
#include <chrono>
#include <algorithm>

#include "CellEngineChromosomeChainGenerator.h"

// [CHROMOSOME 2026-12] NEW FILE - see the header for the three stages and where the algorithm comes from.

namespace
{
    inline double GetSquaredDistanceBetweenPositions(const ChromosomeBeadPosition& Position1, const ChromosomeBeadPosition& Position2)
    {
        const double DifferenceX = Position1.X - Position2.X;
        const double DifferenceY = Position1.Y - Position2.Y;
        const double DifferenceZ = Position1.Z - Position2.Z;

        return DifferenceX * DifferenceX + DifferenceY * DifferenceY + DifferenceZ * DifferenceZ;
    }

    inline double GetLengthOfVector(const ChromosomeBeadPosition& Vector)
    {
        return std::sqrt(Vector.X * Vector.X + Vector.Y * Vector.Y + Vector.Z * Vector.Z);
    }

    inline ChromosomeBeadPosition GetDifferenceOfPositions(const ChromosomeBeadPosition& Position1, const ChromosomeBeadPosition& Position2)
    {
        return { Position1.X - Position2.X, Position1.Y - Position2.Y, Position1.Z - Position2.Z };
    }

    inline double GetDotProductOfVectors(const ChromosomeBeadPosition& Vector1, const ChromosomeBeadPosition& Vector2)
    {
        return Vector1.X * Vector2.X + Vector1.Y * Vector2.Y + Vector1.Z * Vector2.Z;
    }

    inline double GetCosineOfAngleAtMiddlePosition(const ChromosomeBeadPosition& PositionBefore, const ChromosomeBeadPosition& PositionMiddle, const ChromosomeBeadPosition& PositionAfter)
    {
        const ChromosomeBeadPosition Vector1 = GetDifferenceOfPositions(PositionMiddle, PositionBefore);
        const ChromosomeBeadPosition Vector2 = GetDifferenceOfPositions(PositionAfter, PositionMiddle);

        const double LengthOfVector1 = GetLengthOfVector(Vector1);
        const double LengthOfVector2 = GetLengthOfVector(Vector2);

        if (LengthOfVector1 < 1e-12 || LengthOfVector2 < 1e-12)
            return 1.0;

        return std::clamp(GetDotProductOfVectors(Vector1, Vector2) / (LengthOfVector1 * LengthOfVector2), -1.0, 1.0);
    }

    // the squared distance from a point to a segment, used to test a segment of the chain against a sphere of a ribosome
    inline double GetSquaredDistanceFromPositionToSegment(const ChromosomeBeadPosition& Position, const ChromosomeBeadPosition& PositionOfStart, const ChromosomeBeadPosition& PositionOfEnd)
    {
        const ChromosomeBeadPosition VectorOfSegment = GetDifferenceOfPositions(PositionOfEnd, PositionOfStart);
        const double SquaredLengthOfSegment = GetDotProductOfVectors(VectorOfSegment, VectorOfSegment);

        if (SquaredLengthOfSegment < 1e-18)
            return GetSquaredDistanceBetweenPositions(Position, PositionOfStart);

        const double FractionAlongSegment = std::clamp(GetDotProductOfVectors(GetDifferenceOfPositions(Position, PositionOfStart), VectorOfSegment) / SquaredLengthOfSegment, 0.0, 1.0);

        const ChromosomeBeadPosition PositionOnSegment = { PositionOfStart.X + FractionAlongSegment * VectorOfSegment.X, PositionOfStart.Y + FractionAlongSegment * VectorOfSegment.Y, PositionOfStart.Z + FractionAlongSegment * VectorOfSegment.Z };

        return GetSquaredDistanceBetweenPositions(Position, PositionOnSegment);
    }
}

double CellEngineChromosomeChainGenerator::GetNextRandomDouble()
{
    // SplitMix64 - the same generator as the one used for the diffusion of the parallel algorithm, so a whole chromosome is reproducible from one seed
    RandomState += 0x9E3779B97F4A7C15ULL;

    std::uint64_t Value = RandomState;
    Value = (Value ^ (Value >> 30)) * 0xBF58476D1CE4E5B9ULL;
    Value = (Value ^ (Value >> 27)) * 0x94D049BB133111EBULL;
    Value = Value ^ (Value >> 31);

    return static_cast<double>(Value >> 11) * (1.0 / 9007199254740992.0);
}

ChromosomeBeadPosition CellEngineChromosomeChainGenerator::GetRandomUnitVector()
{
    // Marsaglia's method - a point taken uniformly from the surface of a sphere
    while (true)
    {
        const double Value1 = 2.0 * GetNextRandomDouble() - 1.0;
        const double Value2 = 2.0 * GetNextRandomDouble() - 1.0;

        const double SumOfSquares = Value1 * Value1 + Value2 * Value2;
        if (SumOfSquares >= 1.0 || SumOfSquares < 1e-12)
            continue;

        const double Factor = 2.0 * std::sqrt(1.0 - SumOfSquares);

        return { Value1 * Factor, Value2 * Factor, 1.0 - 2.0 * SumOfSquares };
    }
}

void CellEngineChromosomeChainGenerator::AddPositionToHashGrid(const ChromosomeBeadPosition& Position, const SignedInt Tag)
{
    const auto CellX = static_cast<SignedInt>(std::floor((Position.X + Parameters.ConfiningRadiusInNm) / CellSizeOfHashGrid)) + 1;
    const auto CellY = static_cast<SignedInt>(std::floor((Position.Y + Parameters.ConfiningRadiusInNm) / CellSizeOfHashGrid)) + 1;
    const auto CellZ = static_cast<SignedInt>(std::floor((Position.Z + Parameters.ConfiningRadiusInNm) / CellSizeOfHashGrid)) + 1;

    if (CellX < 0 || CellY < 0 || CellZ < 0 || CellX >= NumberOfCellsOfHashGridInOneDimension || CellY >= NumberOfCellsOfHashGridInOneDimension || CellZ >= NumberOfCellsOfHashGridInOneDimension)
        return;

    const auto IndexOfCell = static_cast<std::size_t>((CellZ * NumberOfCellsOfHashGridInOneDimension + CellY) * NumberOfCellsOfHashGridInOneDimension + CellX);

    PositionsInHashGrid.push_back(Position);
    TagsOfPositionsInHashGrid.push_back(Tag);
    NextPositionInCellOfHashGrid.push_back(HeadOfCellOfHashGrid[IndexOfCell]);

    HeadOfCellOfHashGrid[IndexOfCell] = static_cast<SignedInt>(PositionsInHashGrid.size()) - 1;
}

void CellEngineChromosomeChainGenerator::BuildHashGridOverBeads(const double CellSize)
{
    CellSizeOfHashGrid = std::max(CellSize, 1e-6);
    NumberOfCellsOfHashGridInOneDimension = static_cast<SignedInt>(std::floor(2.0 * Parameters.ConfiningRadiusInNm / CellSizeOfHashGrid)) + 3;

    const auto NumberOfCells = static_cast<std::size_t>(NumberOfCellsOfHashGridInOneDimension) * static_cast<std::size_t>(NumberOfCellsOfHashGridInOneDimension) * static_cast<std::size_t>(NumberOfCellsOfHashGridInOneDimension);

    HeadOfCellOfHashGrid.assign(NumberOfCells, -1);
    PositionsInHashGrid.clear();
    TagsOfPositionsInHashGrid.clear();
    NextPositionInCellOfHashGrid.clear();
    PositionsInHashGrid.reserve(Beads.size());
    TagsOfPositionsInHashGrid.reserve(Beads.size());
    NextPositionInCellOfHashGrid.reserve(Beads.size());

    for (UnsignedInt IndexOfBead = 0; IndexOfBead < Beads.size(); IndexOfBead++)
        AddPositionToHashGrid(Beads[IndexOfBead], static_cast<SignedInt>(IndexOfBead));
}

// points taken along every segment of the chain, so that a test can ask how close a NEW SEGMENT comes to the chain as a whole and not
// only to the ends of its segments - a segment of 54 nm would otherwise be free to pass straight through another one
void CellEngineChromosomeChainGenerator::BuildHashGridOverPointsSampledAlongChain(const double CellSize, const double StepOfSampling)
{
    CellSizeOfHashGrid = std::max(CellSize, 1e-6);
    NumberOfCellsOfHashGridInOneDimension = static_cast<SignedInt>(std::floor(2.0 * Parameters.ConfiningRadiusInNm / CellSizeOfHashGrid)) + 3;

    const auto NumberOfCells = static_cast<std::size_t>(NumberOfCellsOfHashGridInOneDimension) * static_cast<std::size_t>(NumberOfCellsOfHashGridInOneDimension) * static_cast<std::size_t>(NumberOfCellsOfHashGridInOneDimension);

    HeadOfCellOfHashGrid.assign(NumberOfCells, -1);
    PositionsInHashGrid.clear();
    TagsOfPositionsInHashGrid.clear();
    NextPositionInCellOfHashGrid.clear();

    const double StepOfSamplingUsed = std::max(StepOfSampling, 1e-3);

    for (UnsignedInt IndexOfSegment = 0; IndexOfSegment < Beads.size(); IndexOfSegment++)
    {
        const ChromosomeBeadPosition& PositionOfStart = Beads[IndexOfSegment];
        const ChromosomeBeadPosition& PositionOfEnd = Beads[(IndexOfSegment + 1) % Beads.size()];

        const double LengthOfSegment = std::sqrt(GetSquaredDistanceBetweenPositions(PositionOfStart, PositionOfEnd));
        const auto NumberOfSamples = static_cast<UnsignedInt>(LengthOfSegment / StepOfSamplingUsed) + 1;

        for (UnsignedInt IndexOfSample = 0; IndexOfSample < NumberOfSamples; IndexOfSample++)
        {
            const double FractionAlongSegment = static_cast<double>(IndexOfSample) / static_cast<double>(NumberOfSamples);

            AddPositionToHashGrid({ PositionOfStart.X + FractionAlongSegment * (PositionOfEnd.X - PositionOfStart.X), PositionOfStart.Y + FractionAlongSegment * (PositionOfEnd.Y - PositionOfStart.Y), PositionOfStart.Z + FractionAlongSegment * (PositionOfEnd.Z - PositionOfStart.Z) }, static_cast<SignedInt>(IndexOfSegment));
        }
    }
}

UnsignedInt CellEngineChromosomeChainGenerator::GetNumberOfPositionsTooCloseToPosition(const ChromosomeBeadPosition& Position, const double MinimalDistance, const SignedInt TagToIgnore1, const SignedInt TagToIgnore2, const SignedInt TagToIgnore3) const
{
    UnsignedInt NumberOfPositionsTooClose = 0;

    const double MinimalSquaredDistance = MinimalDistance * MinimalDistance;

    const auto CellX = static_cast<SignedInt>(std::floor((Position.X + Parameters.ConfiningRadiusInNm) / CellSizeOfHashGrid)) + 1;
    const auto CellY = static_cast<SignedInt>(std::floor((Position.Y + Parameters.ConfiningRadiusInNm) / CellSizeOfHashGrid)) + 1;
    const auto CellZ = static_cast<SignedInt>(std::floor((Position.Z + Parameters.ConfiningRadiusInNm) / CellSizeOfHashGrid)) + 1;

    // the minimal distance is never larger than one cell, so the 27 cells around the position hold every position which could be too close
    for (SignedInt OffsetZ = -1; OffsetZ <= 1; OffsetZ++)
        for (SignedInt OffsetY = -1; OffsetY <= 1; OffsetY++)
            for (SignedInt OffsetX = -1; OffsetX <= 1; OffsetX++)
            {
                const SignedInt NeighbourX = CellX + OffsetX;
                const SignedInt NeighbourY = CellY + OffsetY;
                const SignedInt NeighbourZ = CellZ + OffsetZ;

                if (NeighbourX < 0 || NeighbourY < 0 || NeighbourZ < 0 || NeighbourX >= NumberOfCellsOfHashGridInOneDimension || NeighbourY >= NumberOfCellsOfHashGridInOneDimension || NeighbourZ >= NumberOfCellsOfHashGridInOneDimension)
                    continue;

                const auto IndexOfCell = static_cast<std::size_t>((NeighbourZ * NumberOfCellsOfHashGridInOneDimension + NeighbourY) * NumberOfCellsOfHashGridInOneDimension + NeighbourX);

                for (SignedInt IndexOfPosition = HeadOfCellOfHashGrid[IndexOfCell]; IndexOfPosition >= 0; IndexOfPosition = NextPositionInCellOfHashGrid[static_cast<std::size_t>(IndexOfPosition)])
                {
                    const SignedInt TagOfPosition = TagsOfPositionsInHashGrid[static_cast<std::size_t>(IndexOfPosition)];

                    if (TagOfPosition == TagToIgnore1 || TagOfPosition == TagToIgnore2 || TagOfPosition == TagToIgnore3)
                        continue;

                    if (GetSquaredDistanceBetweenPositions(Position, PositionsInHashGrid[static_cast<std::size_t>(IndexOfPosition)]) < MinimalSquaredDistance)
                        NumberOfPositionsTooClose++;
                }
            }

    return NumberOfPositionsTooClose;
}

bool CellEngineChromosomeChainGenerator::IsPositionInsideConfiningSphere(const ChromosomeBeadPosition& Position, const double Margin) const
{
    const double AllowedRadius = Parameters.ConfiningRadiusInNm - Margin;

    return Position.X * Position.X + Position.Y * Position.Y + Position.Z * Position.Z <= AllowedRadius * AllowedRadius;
}

bool CellEngineChromosomeChainGenerator::IsPositionInsideAnyObstacle(const ChromosomeBeadPosition& Position, const double Margin) const
{
    for (const auto& ObstacleObject : Obstacles)
    {
        const double MinimalDistance = ObstacleObject.RadiusInNm + Margin;

        const double DifferenceX = Position.X - ObstacleObject.X;
        const double DifferenceY = Position.Y - ObstacleObject.Y;
        const double DifferenceZ = Position.Z - ObstacleObject.Z;

        if (DifferenceX * DifferenceX + DifferenceY * DifferenceY + DifferenceZ * DifferenceZ < MinimalDistance * MinimalDistance)
            return true;
    }

    return false;
}

// exact test of a segment against every sphere - the distance from the centre of the sphere to the segment
bool CellEngineChromosomeChainGenerator::IsSegmentCrossingAnyObstacle(const ChromosomeBeadPosition& PositionOfStart, const ChromosomeBeadPosition& PositionOfEnd, const double Margin) const
{
    for (const auto& ObstacleObject : Obstacles)
    {
        const double MinimalDistance = ObstacleObject.RadiusInNm + Margin;

        if (GetSquaredDistanceFromPositionToSegment({ ObstacleObject.X, ObstacleObject.Y, ObstacleObject.Z }, PositionOfStart, PositionOfEnd) < MinimalDistance * MinimalDistance)
            return true;
    }

    return false;
}

bool CellEngineChromosomeChainGenerator::IsSegmentTooCloseToTheChain(const ChromosomeBeadPosition& PositionOfStart, const ChromosomeBeadPosition& PositionOfEnd, const double StepOfSampling, const SignedInt TagToIgnore1, const SignedInt TagToIgnore2, const SignedInt TagToIgnore3) const
{
    const double LengthOfSegment = std::sqrt(GetSquaredDistanceBetweenPositions(PositionOfStart, PositionOfEnd));
    const auto NumberOfSamples = static_cast<UnsignedInt>(LengthOfSegment / std::max(StepOfSampling, 1e-3)) + 1;

    for (UnsignedInt IndexOfSample = 0; IndexOfSample <= NumberOfSamples; IndexOfSample++)
    {
        const double FractionAlongSegment = static_cast<double>(IndexOfSample) / static_cast<double>(NumberOfSamples);

        const ChromosomeBeadPosition PositionOfSample = { PositionOfStart.X + FractionAlongSegment * (PositionOfEnd.X - PositionOfStart.X), PositionOfStart.Y + FractionAlongSegment * (PositionOfEnd.Y - PositionOfStart.Y), PositionOfStart.Z + FractionAlongSegment * (PositionOfEnd.Z - PositionOfStart.Z) };

        if (GetNumberOfPositionsTooCloseToPosition(PositionOfSample, 2.0 * Parameters.BeadRadiusInNm + Parameters.ExtraClearanceFromTheChainInNm, TagToIgnore1, TagToIgnore2, TagToIgnore3) > 0)
            return true;
    }

    return false;
}

void CellEngineChromosomeChainGenerator::CreateStartPolygonOfClosedCurve(const double LengthOfSegment)
{
    // a closed convex polygon in a random plane through the centre of the cell - self-avoiding by construction, so the growth starts from a valid curve.
    // Its side is the length of a segment of the growth, so every segment of the chain has one length from the first step to the last.
    Beads.clear();
    Beads.reserve(Parameters.NumberOfBeadsOfStartPolygon);

    const ChromosomeBeadPosition NormalOfPlane = GetRandomUnitVector();

    ChromosomeBeadPosition FirstAxis = GetRandomUnitVector();
    const double ProjectionOnNormal = GetDotProductOfVectors(FirstAxis, NormalOfPlane);
    FirstAxis = { FirstAxis.X - ProjectionOnNormal * NormalOfPlane.X, FirstAxis.Y - ProjectionOnNormal * NormalOfPlane.Y, FirstAxis.Z - ProjectionOnNormal * NormalOfPlane.Z };

    const double LengthOfFirstAxis = GetLengthOfVector(FirstAxis);
    FirstAxis = (LengthOfFirstAxis < 1e-9 ? ChromosomeBeadPosition{ 1.0, 0.0, 0.0 } : ChromosomeBeadPosition{ FirstAxis.X / LengthOfFirstAxis, FirstAxis.Y / LengthOfFirstAxis, FirstAxis.Z / LengthOfFirstAxis });

    const ChromosomeBeadPosition SecondAxis = { NormalOfPlane.Y * FirstAxis.Z - NormalOfPlane.Z * FirstAxis.Y, NormalOfPlane.Z * FirstAxis.X - NormalOfPlane.X * FirstAxis.Z, NormalOfPlane.X * FirstAxis.Y - NormalOfPlane.Y * FirstAxis.X };

    const double RadiusOfRegularPolygon = LengthOfSegment / (2.0 * std::sin(M_PI / static_cast<double>(Parameters.NumberOfBeadsOfStartPolygon)));
    const double RadiusOfStartPolygon = std::min(RadiusOfRegularPolygon, 0.6 * Parameters.ConfiningRadiusInNm);

    for (UnsignedInt IndexOfBead = 0; IndexOfBead < Parameters.NumberOfBeadsOfStartPolygon; IndexOfBead++)
    {
        const double Angle = 2.0 * M_PI * static_cast<double>(IndexOfBead) / static_cast<double>(Parameters.NumberOfBeadsOfStartPolygon);

        Beads.push_back({ RadiusOfStartPolygon * (std::cos(Angle) * FirstAxis.X + std::sin(Angle) * SecondAxis.X), RadiusOfStartPolygon * (std::cos(Angle) * FirstAxis.Y + std::sin(Angle) * SecondAxis.Y), RadiusOfStartPolygon * (std::cos(Angle) * FirstAxis.Z + std::sin(Angle) * SecondAxis.Z) });
    }
}

// STAGE 1 - the step which makes the chain LONGER. A segment of length L becomes two segments of the SAME length L, with the new vertex at
// the apex of an equilateral triangle over the segment, turned by a random angle around it. The contour therefore doubles while the length
// of a segment does not change, which is how 185 micrometres of chain are put inside a sphere of 190 nanometres - the reference calls this
// adding spherocylinder segments of a given length. Subdividing with a midpoint instead would halve the segments and the beads would end up
// closer to each other than their own diameter. Returns how many segments were really split.
UnsignedInt CellEngineChromosomeChainGenerator::SplitSegmentsKeepingTheirLength(const double LengthOfSegment, const UnsignedInt NumberOfSegmentsToSplit)
{
    const UnsignedInt NumberOfBeadsBeforeSplit = Beads.size();
    const UnsignedInt NumberOfSegmentsWhichWillBeTried = (NumberOfSegmentsToSplit == 0 ? NumberOfBeadsBeforeSplit : std::min(NumberOfSegmentsToSplit, NumberOfBeadsBeforeSplit));

    // [AD 3 2026-12] the axis of the chain keeps this far from the surface of a ribosome. It must be at least the radius of the helix wound
    // around the axis, or a nucleotide of that helix lands inside the ribosome and cannot be placed at all.
    const double MarginOfAvoidance = Parameters.MarginOfAvoidanceOfObstaclesInNm > 0.0 ? Parameters.MarginOfAvoidanceOfObstaclesInNm : Parameters.BeadRadiusInNm;
    const double StepOfSampling = Parameters.BeadRadiusInNm;

    BuildHashGridOverPointsSampledAlongChain(2.0 * Parameters.BeadRadiusInNm, StepOfSampling);

    std::vector<ChromosomeBeadPosition> BeadsAfterSplit;
    BeadsAfterSplit.reserve(NumberOfBeadsBeforeSplit + NumberOfSegmentsWhichWillBeTried);

    UnsignedInt NumberOfSegmentsSplit = 0;

    for (UnsignedInt IndexOfBead = 0; IndexOfBead < NumberOfBeadsBeforeSplit; IndexOfBead++)
    {
        const UnsignedInt IndexOfNextBead = (IndexOfBead + 1) % NumberOfBeadsBeforeSplit;
        const UnsignedInt IndexOfPreviousBead = (IndexOfBead + NumberOfBeadsBeforeSplit - 1) % NumberOfBeadsBeforeSplit;

        BeadsAfterSplit.push_back(Beads[IndexOfBead]);

        // the segments which are split are spread evenly over the whole chain, so the chain grows evenly everywhere
        if (NumberOfSegmentsWhichWillBeTried < NumberOfBeadsBeforeSplit && (IndexOfBead * NumberOfSegmentsWhichWillBeTried) / NumberOfBeadsBeforeSplit == ((IndexOfBead + 1) * NumberOfSegmentsWhichWillBeTried) / NumberOfBeadsBeforeSplit)
            continue;

        const ChromosomeBeadPosition& PositionOfBead = Beads[IndexOfBead];
        const ChromosomeBeadPosition& PositionOfNextBead = Beads[IndexOfNextBead];

        const ChromosomeBeadPosition VectorOfSegment = GetDifferenceOfPositions(PositionOfNextBead, PositionOfBead);
        const double LengthOfThisSegment = GetLengthOfVector(VectorOfSegment);
        if (LengthOfThisSegment < 1e-9)
            continue;

        const ChromosomeBeadPosition PositionOfMidpoint = { 0.5 * (PositionOfBead.X + PositionOfNextBead.X), 0.5 * (PositionOfBead.Y + PositionOfNextBead.Y), 0.5 * (PositionOfBead.Z + PositionOfNextBead.Z) };
        const double HeightOfEquilateralTriangle = 0.5 * std::sqrt(3.0) * std::max(LengthOfThisSegment, LengthOfSegment);

        bool SegmentWasSplit = false;

        for (UnsignedInt IndexOfTry = 0; IndexOfTry < Parameters.NumberOfTriesForOnePosition; IndexOfTry++)
        {
            // The apex of a full equilateral triangle needs a lot of empty room, and the cell runs out of it as the chain fills up. The
            // later tries therefore take a lower apex: the two new segments are then shorter than one segment and the contour grows by less
            // than double, but it still grows, and without this the growth stops at about three quarters of the length it has to reach.
            const double HeightOfTriangle = HeightOfEquilateralTriangle * (1.0 - 0.8 * static_cast<double>(IndexOfTry) / static_cast<double>(Parameters.NumberOfTriesForOnePosition));

            ChromosomeBeadPosition DirectionOfApex = GetRandomUnitVector();

            const double ProjectionOnSegment = GetDotProductOfVectors(DirectionOfApex, VectorOfSegment) / (LengthOfThisSegment * LengthOfThisSegment);
            DirectionOfApex = { DirectionOfApex.X - ProjectionOnSegment * VectorOfSegment.X, DirectionOfApex.Y - ProjectionOnSegment * VectorOfSegment.Y, DirectionOfApex.Z - ProjectionOnSegment * VectorOfSegment.Z };

            const double LengthOfDirection = GetLengthOfVector(DirectionOfApex);
            if (LengthOfDirection < 1e-9)
                continue;

            DirectionOfApex = { DirectionOfApex.X / LengthOfDirection, DirectionOfApex.Y / LengthOfDirection, DirectionOfApex.Z / LengthOfDirection };

            const ChromosomeBeadPosition PositionOfApex = { PositionOfMidpoint.X + HeightOfTriangle * DirectionOfApex.X, PositionOfMidpoint.Y + HeightOfTriangle * DirectionOfApex.Y, PositionOfMidpoint.Z + HeightOfTriangle * DirectionOfApex.Z };

            if (IsPositionInsideConfiningSphere(PositionOfApex, MarginOfAvoidance) == false)
                continue;

            // BOTH new segments are tested as segments, against the ribosomes and against the whole chain - the three segments which the
            // split touches (this one, the one before and the one after) are the ones a new segment is allowed to be close to
            if (IsSegmentCrossingAnyObstacle(PositionOfBead, PositionOfApex, MarginOfAvoidance) == true || IsSegmentCrossingAnyObstacle(PositionOfApex, PositionOfNextBead, MarginOfAvoidance) == true)
                continue;
            if (IsSegmentTooCloseToTheChain(PositionOfBead, PositionOfApex, StepOfSampling, static_cast<SignedInt>(IndexOfBead), static_cast<SignedInt>(IndexOfNextBead), static_cast<SignedInt>(IndexOfPreviousBead)) == true)
                continue;
            if (IsSegmentTooCloseToTheChain(PositionOfApex, PositionOfNextBead, StepOfSampling, static_cast<SignedInt>(IndexOfBead), static_cast<SignedInt>(IndexOfNextBead), static_cast<SignedInt>(IndexOfPreviousBead)) == true)
                continue;

            BeadsAfterSplit.push_back(PositionOfApex);
            SegmentWasSplit = true;
            NumberOfSegmentsSplit++;

            break;
        }

        if (SegmentWasSplit == false)
            Statistics.NumberOfSegmentsWhichCouldNotBeSplit++;
    }

    Beads = std::move(BeadsAfterSplit);
    Statistics.NumberOfSplitsOfGrowth++;

    return NumberOfSegmentsSplit;
}

// STAGE 2 - resolution only. A plain midpoint lies on the segment it divides, so it changes neither the contour nor the shape and needs
// no test at all. The straight runs this leaves between the vertices of stage 1 are what gives the chain its persistence length.
void CellEngineChromosomeChainGenerator::RefineResolutionOnceWithPlainMidpoints()
{
    const UnsignedInt NumberOfBeadsBefore = Beads.size();

    std::vector<ChromosomeBeadPosition> BeadsAfterRefinement;
    BeadsAfterRefinement.reserve(2 * NumberOfBeadsBefore);

    for (UnsignedInt IndexOfBead = 0; IndexOfBead < NumberOfBeadsBefore; IndexOfBead++)
    {
        const ChromosomeBeadPosition& PositionOfBead = Beads[IndexOfBead];
        const ChromosomeBeadPosition& PositionOfNextBead = Beads[(IndexOfBead + 1) % NumberOfBeadsBefore];

        BeadsAfterRefinement.push_back(PositionOfBead);
        BeadsAfterRefinement.push_back({ 0.5 * (PositionOfBead.X + PositionOfNextBead.X), 0.5 * (PositionOfBead.Y + PositionOfNextBead.Y), 0.5 * (PositionOfBead.Z + PositionOfNextBead.Z) });
    }

    Beads = std::move(BeadsAfterRefinement);
    Statistics.NumberOfRefinementsOfResolution++;
}

// STAGE 2a - the growth of stage 1 turns through 60 degrees at every vertex it inserts, because the triangle it puts on a segment is
// equilateral. A turn that sharp brings the bead before a vertex and the bead after it closer to each other than their own diameter, and
// dsDNA does not bend that way over 54 nm either. Corner cutting (Chaikin) replaces every vertex by two points at a quarter and three
// quarters of its two edges, which rounds every corner into an arc of the size of a segment: the overlaps at the corners go away and the
// radius of that arc is what sets the persistence length of the finished chain.
void CellEngineChromosomeChainGenerator::SmoothCornersOnceWithCornerCutting()
{
    const UnsignedInt NumberOfBeadsBefore = Beads.size();
    if (NumberOfBeadsBefore < 4)
        return;

    std::vector<ChromosomeBeadPosition> BeadsAfterCutting;
    BeadsAfterCutting.reserve(2 * NumberOfBeadsBefore);

    for (UnsignedInt IndexOfBead = 0; IndexOfBead < NumberOfBeadsBefore; IndexOfBead++)
    {
        const ChromosomeBeadPosition& PositionOfBead = Beads[IndexOfBead];
        const ChromosomeBeadPosition& PositionOfNextBead = Beads[(IndexOfBead + 1) % NumberOfBeadsBefore];

        BeadsAfterCutting.push_back({ 0.75 * PositionOfBead.X + 0.25 * PositionOfNextBead.X, 0.75 * PositionOfBead.Y + 0.25 * PositionOfNextBead.Y, 0.75 * PositionOfBead.Z + 0.25 * PositionOfNextBead.Z });
        BeadsAfterCutting.push_back({ 0.25 * PositionOfBead.X + 0.75 * PositionOfNextBead.X, 0.25 * PositionOfBead.Y + 0.75 * PositionOfNextBead.Y, 0.25 * PositionOfBead.Z + 0.75 * PositionOfNextBead.Z });
    }

    Beads = std::move(BeadsAfterCutting);
}

double CellEngineChromosomeChainGenerator::GetContourLengthOfClosedCurve() const
{
    double ContourLength = 0.0;

    for (UnsignedInt IndexOfBead = 0; IndexOfBead < Beads.size(); IndexOfBead++)
        ContourLength += std::sqrt(GetSquaredDistanceBetweenPositions(Beads[IndexOfBead], Beads[(IndexOfBead + 1) % Beads.size()]));

    return ContourLength;
}

void CellEngineChromosomeChainGenerator::ResampleClosedCurveToUniformSpacing(const UnsignedInt NumberOfBeadsOfResult)
{
    if (Beads.size() < 2 || NumberOfBeadsOfResult < 2)
        return;

    const double ContourLength = GetContourLengthOfClosedCurve();
    const double SpacingOfResult = ContourLength / static_cast<double>(NumberOfBeadsOfResult);

    std::vector<ChromosomeBeadPosition> BeadsOfResult;
    BeadsOfResult.reserve(NumberOfBeadsOfResult);

    UnsignedInt IndexOfSegment = 0;
    double DistanceAlreadyWalkedInSegment = 0.0;
    double LengthOfCurrentSegment = std::max(std::sqrt(GetSquaredDistanceBetweenPositions(Beads[0], Beads[1 % Beads.size()])), 1e-12);

    for (UnsignedInt IndexOfBeadOfResult = 0; IndexOfBeadOfResult < NumberOfBeadsOfResult; IndexOfBeadOfResult++)
    {
        double DistanceToWalk = SpacingOfResult;

        while (DistanceToWalk > 0.0 && IndexOfSegment < Beads.size())
        {
            const double DistanceLeftInSegment = LengthOfCurrentSegment - DistanceAlreadyWalkedInSegment;

            if (DistanceToWalk < DistanceLeftInSegment || IndexOfSegment + 1 >= Beads.size())
            {
                DistanceAlreadyWalkedInSegment += DistanceToWalk;
                DistanceToWalk = 0.0;
            }
            else
            {
                DistanceToWalk -= DistanceLeftInSegment;
                IndexOfSegment++;
                DistanceAlreadyWalkedInSegment = 0.0;
                LengthOfCurrentSegment = std::max(std::sqrt(GetSquaredDistanceBetweenPositions(Beads[IndexOfSegment % Beads.size()], Beads[(IndexOfSegment + 1) % Beads.size()])), 1e-12);
            }
        }

        const ChromosomeBeadPosition& PositionOfStartOfSegment = Beads[IndexOfSegment % Beads.size()];
        const ChromosomeBeadPosition& PositionOfEndOfSegment = Beads[(IndexOfSegment + 1) % Beads.size()];

        const double FractionOfSegment = std::clamp(DistanceAlreadyWalkedInSegment / LengthOfCurrentSegment, 0.0, 1.0);

        BeadsOfResult.push_back({ PositionOfStartOfSegment.X + FractionOfSegment * (PositionOfEndOfSegment.X - PositionOfStartOfSegment.X), PositionOfStartOfSegment.Y + FractionOfSegment * (PositionOfEndOfSegment.Y - PositionOfStartOfSegment.Y), PositionOfStartOfSegment.Z + FractionOfSegment * (PositionOfEndOfSegment.Z - PositionOfStartOfSegment.Z) });
    }

    Beads = std::move(BeadsOfResult);
}

double CellEngineChromosomeChainGenerator::GetPenaltyEnergyOfPositionOfBead(const ChromosomeBeadPosition& Position, const UnsignedInt IndexOfBead) const
{
    // every rule a position breaks costs this much, in units of kT. A PENALTY and not a veto: a bead which already sits inside another one
    // could never move out if every move it can make were refused for the overlap it is already in.
    constexpr double PenaltyForOneBrokenRule = 12.0;

    const SignedInt TagOfBeadBefore = static_cast<SignedInt>((IndexOfBead + Beads.size() - 1) % Beads.size());
    const SignedInt TagOfBeadAfter = static_cast<SignedInt>((IndexOfBead + 1) % Beads.size());

    double PenaltyEnergy = PenaltyForOneBrokenRule * static_cast<double>(GetNumberOfPositionsTooCloseToPosition(Position, 2.0 * Parameters.BeadRadiusInNm, static_cast<SignedInt>(IndexOfBead), TagOfBeadBefore, TagOfBeadAfter));

    if (IsPositionInsideConfiningSphere(Position, Parameters.BeadRadiusInNm) == false)
        PenaltyEnergy += PenaltyForOneBrokenRule;
    if (IsPositionInsideAnyObstacle(Position, Parameters.BeadRadiusInNm) == true)
        PenaltyEnergy += PenaltyForOneBrokenRule;

    return PenaltyEnergy;
}

// STAGE 3 - local Monte Carlo moves. One bead is displaced by a small random vector and the move is accepted on the sum of the bond, the
// bending and the penalty energy. A crankshaft rotation about the axis through the two neighbours is of no use here, because after stage 2
// the beads of a straight run lie ON that axis and the rotation moves them nowhere.
void CellEngineChromosomeChainGenerator::RelaxClosedCurveWithLocalMoves(const UnsignedInt NumberOfSweeps)
{
    if (NumberOfSweeps == 0 || Beads.size() < 5)
        return;

    const double SpacingOfBeads = std::max(GetContourLengthOfClosedCurve() / static_cast<double>(Beads.size()), 1e-9);

    // bending stiffness of a chain of beads with the persistence length asked for, and a bond stiff enough that a deviation of 10% of the
    // spacing costs about one kT
    const double BendingStiffness = Parameters.PersistenceLengthInNm / SpacingOfBeads;
    const double BondStiffness = 100.0 / (SpacingOfBeads * SpacingOfBeads);
    const double MaximalDisplacementOfOneMove = 0.35 * SpacingOfBeads;

    const auto GetBondEnergyOfBead = [&](const ChromosomeBeadPosition& Position, const UnsignedInt IndexOfBead)
    {
        const double LengthOfBondBefore = std::sqrt(GetSquaredDistanceBetweenPositions(Position, Beads[(IndexOfBead + Beads.size() - 1) % Beads.size()]));
        const double LengthOfBondAfter = std::sqrt(GetSquaredDistanceBetweenPositions(Position, Beads[(IndexOfBead + 1) % Beads.size()]));

        return BondStiffness * ((LengthOfBondBefore - SpacingOfBeads) * (LengthOfBondBefore - SpacingOfBeads) + (LengthOfBondAfter - SpacingOfBeads) * (LengthOfBondAfter - SpacingOfBeads));
    };

    const auto GetBendingEnergyOfBead = [&](const ChromosomeBeadPosition& Position, const UnsignedInt IndexOfBead)
    {
        const UnsignedInt IndexOfBeadTwoBefore = (IndexOfBead + Beads.size() - 2) % Beads.size();
        const UnsignedInt IndexOfBeadBefore = (IndexOfBead + Beads.size() - 1) % Beads.size();
        const UnsignedInt IndexOfBeadAfter = (IndexOfBead + 1) % Beads.size();
        const UnsignedInt IndexOfBeadTwoAfter = (IndexOfBead + 2) % Beads.size();

        return BendingStiffness * (3.0 - GetCosineOfAngleAtMiddlePosition(Beads[IndexOfBeadTwoBefore], Beads[IndexOfBeadBefore], Position) - GetCosineOfAngleAtMiddlePosition(Beads[IndexOfBeadBefore], Position, Beads[IndexOfBeadAfter]) - GetCosineOfAngleAtMiddlePosition(Position, Beads[IndexOfBeadAfter], Beads[IndexOfBeadTwoAfter]));
    };

    for (UnsignedInt IndexOfSweep = 0; IndexOfSweep < NumberOfSweeps; IndexOfSweep++)
    {
        BuildHashGridOverBeads(2.0 * Parameters.BeadRadiusInNm);

        for (UnsignedInt IndexOfAttempt = 0; IndexOfAttempt < Beads.size(); IndexOfAttempt++)
        {
            const auto IndexOfBead = static_cast<UnsignedInt>(GetNextRandomDouble() * static_cast<double>(Beads.size())) % Beads.size();

            const ChromosomeBeadPosition DirectionOfMove = GetRandomUnitVector();
            const double LengthOfMove = MaximalDisplacementOfOneMove * GetNextRandomDouble();

            const ChromosomeBeadPosition PositionAfterMove = { Beads[IndexOfBead].X + LengthOfMove * DirectionOfMove.X, Beads[IndexOfBead].Y + LengthOfMove * DirectionOfMove.Y, Beads[IndexOfBead].Z + LengthOfMove * DirectionOfMove.Z };

            const double EnergyBeforeMove = GetBondEnergyOfBead(Beads[IndexOfBead], IndexOfBead) + GetBendingEnergyOfBead(Beads[IndexOfBead], IndexOfBead) + GetPenaltyEnergyOfPositionOfBead(Beads[IndexOfBead], IndexOfBead);
            const double EnergyAfterMove = GetBondEnergyOfBead(PositionAfterMove, IndexOfBead) + GetBendingEnergyOfBead(PositionAfterMove, IndexOfBead) + GetPenaltyEnergyOfPositionOfBead(PositionAfterMove, IndexOfBead);

            const double DifferenceOfEnergy = EnergyAfterMove - EnergyBeforeMove;

            if (DifferenceOfEnergy <= 0.0 || GetNextRandomDouble() < std::exp(-DifferenceOfEnergy))
            {
                // the grid keeps the cell this bead was put in at the start of the sweep, which can now be the wrong one. A query reads the
                // position out of the grid itself, so a stale cell can only make a neighbour be MISSED, never invent one, and the grid is
                // built again at the start of the next sweep.
                Beads[IndexOfBead] = PositionAfterMove;
                Statistics.NumberOfAcceptedRelaxationMoves++;
            }
        }
    }
}

UnsignedInt CellEngineChromosomeChainGenerator::CountOverlappingBeads()
{
    BuildHashGridOverBeads(2.0 * Parameters.BeadRadiusInNm);

    UnsignedInt NumberOfOverlappingBeads = 0;

    for (UnsignedInt IndexOfBead = 0; IndexOfBead < Beads.size(); IndexOfBead++)
        if (GetNumberOfPositionsTooCloseToPosition(Beads[IndexOfBead], 2.0 * Parameters.BeadRadiusInNm, static_cast<SignedInt>(IndexOfBead), static_cast<SignedInt>((IndexOfBead + 1) % Beads.size()), static_cast<SignedInt>((IndexOfBead + Beads.size() - 1) % Beads.size())) > 0)
            NumberOfOverlappingBeads++;

    return NumberOfOverlappingBeads;
}

void CellEngineChromosomeChainGenerator::MeasureStatisticsOfGeneratedChain()
{
    Statistics.NumberOfBeadsGenerated = Beads.size();
    Statistics.NumberOfBasePairsPerBead = Beads.empty() ? 0 : (Parameters.GenomeLengthInBasePairs + Beads.size() - 1) / Beads.size();
    Statistics.ContourLengthInNm = GetContourLengthOfClosedCurve();
    Statistics.AchievedBeadSpacingInNm = Beads.empty() ? 0.0 : Statistics.ContourLengthInNm / static_cast<double>(Beads.size());

    ChromosomeBeadPosition CentreOfMass{};
    for (const auto& BeadObject : Beads)
    {
        CentreOfMass.X += BeadObject.X;
        CentreOfMass.Y += BeadObject.Y;
        CentreOfMass.Z += BeadObject.Z;
    }
    if (Beads.empty() == false)
    {
        CentreOfMass.X /= static_cast<double>(Beads.size());
        CentreOfMass.Y /= static_cast<double>(Beads.size());
        CentreOfMass.Z /= static_cast<double>(Beads.size());
    }

    double SumOfSquaredDistances = 0.0;
    for (const auto& BeadObject : Beads)
        SumOfSquaredDistances += GetSquaredDistanceBetweenPositions(BeadObject, CentreOfMass);

    Statistics.RadiusOfGyrationInNm = Beads.empty() ? 0.0 : std::sqrt(SumOfSquaredDistances / static_cast<double>(Beads.size()));

    double SumOfCosinesOfAngles = 0.0;
    for (UnsignedInt IndexOfBead = 0; IndexOfBead < Beads.size(); IndexOfBead++)
        SumOfCosinesOfAngles += GetCosineOfAngleAtMiddlePosition(Beads[(IndexOfBead + Beads.size() - 1) % Beads.size()], Beads[IndexOfBead], Beads[(IndexOfBead + 1) % Beads.size()]);

    const double MeanCosineOfAngle = Beads.empty() ? 1.0 : SumOfCosinesOfAngles / static_cast<double>(Beads.size());
    Statistics.MeasuredPersistenceLengthInNm = (MeanCosineOfAngle <= 0.0 || MeanCosineOfAngle >= 1.0) ? 0.0 : -Statistics.AchievedBeadSpacingInNm / std::log(MeanCosineOfAngle);

    Statistics.NumberOfOverlappingBeads = CountOverlappingBeads();

    Statistics.NumberOfBeadsOutsideConfiningSphere = 0;
    Statistics.NumberOfBeadsOverlappingObstacles = 0;

    for (const auto& BeadObject : Beads)
    {
        if (IsPositionInsideConfiningSphere(BeadObject, Parameters.BeadRadiusInNm) == false)
            Statistics.NumberOfBeadsOutsideConfiningSphere++;
        if (IsPositionInsideAnyObstacle(BeadObject, Parameters.BeadRadiusInNm) == true)
            Statistics.NumberOfBeadsOverlappingObstacles++;
    }
}

bool CellEngineChromosomeChainGenerator::GenerateCircularChromosome(const ChromosomeChainParameters& ParametersParam, const std::vector<ChromosomeObstacleSphere>& ObstaclesParam)
{
    const auto TimeOfStart = std::chrono::steady_clock::now();

    Parameters = ParametersParam;
    Obstacles = ObstaclesParam;
    Statistics = ChromosomeChainStatistics{};

    if (Parameters.NumberOfBeads < 8 || Parameters.BeadRadiusInNm <= 0.0 || Parameters.ConfiningRadiusInNm <= 4.0 * Parameters.BeadRadiusInNm)
        return false;

    RandomState = (Parameters.Seed == 0 ? static_cast<std::uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count()) : Parameters.Seed);

    const double TargetContourLengthInNm = static_cast<double>(Parameters.NumberOfBeads) * Parameters.BeadSpacingInNm;
    const double LengthOfSegmentOfGrowth = Parameters.BeadSpacingInNm * static_cast<double>(std::max<UnsignedInt>(1, Parameters.NumberOfBeadsPerSegmentOfGrowth));

    CreateStartPolygonOfClosedCurve(LengthOfSegmentOfGrowth);

    // STAGE 1 - growth. Every split doubles the contour at a constant length of segment. The last split takes only as many segments as are
    // still needed, so the contour lands on the target instead of overshooting it. The number of splits is bounded, because a split which
    // cannot place a single new vertex any more means the cell is full at this length of segment.
    constexpr UnsignedInt MaximalNumberOfSplits = 60;

    // corner cutting shortens the curve a little at every corner it rounds, so the growth aims a bit past the target
    const double TargetContourLengthOfGrowthInNm = TargetContourLengthInNm * (Parameters.NumberOfCornerCuttings > 0 ? 1.10 : 1.0);

    for (UnsignedInt IndexOfSplit = 0; IndexOfSplit < MaximalNumberOfSplits; IndexOfSplit++)
    {
        const double ContourLengthNow = GetContourLengthOfClosedCurve();

        // the last few per cent of the contour would take as many rounds again as all the rest, because every round then splits only a
        // handful of segments and builds the grid of the whole chain to do it
        if (ContourLengthNow >= 0.98 * TargetContourLengthOfGrowthInNm)
            break;

        const auto NumberOfSegmentsStillNeeded = static_cast<UnsignedInt>((TargetContourLengthOfGrowthInNm - ContourLengthNow) / LengthOfSegmentOfGrowth);
        const UnsignedInt NumberOfSegmentsToSplit = (NumberOfSegmentsStillNeeded >= Beads.size() ? 0 : std::max<UnsignedInt>(1, NumberOfSegmentsStillNeeded));

        if (SplitSegmentsKeepingTheirLength(LengthOfSegmentOfGrowth, NumberOfSegmentsToSplit) == 0)
            break;
    }

    // STAGE 2 - the corners of the growth are rounded first, then the resolution is raised to the number of beads asked for
    for (UnsignedInt IndexOfCutting = 0; IndexOfCutting < Parameters.NumberOfCornerCuttings && Beads.size() * 2 <= Parameters.NumberOfBeads; IndexOfCutting++)
        SmoothCornersOnceWithCornerCutting();

    while (Beads.size() * 2 <= Parameters.NumberOfBeads)
        RefineResolutionOnceWithPlainMidpoints();

    // How many beads the chain really carries. A sphere of 190 nm with 500 ribosomes in it holds about 150 micrometres of self-avoiding
    // chain, not the whole 185 micrometres of B-DNA, so asking for 54338 beads of 10 bp would press them closer together than their own
    // diameter and every one of them would overlap its neighbours. Taking the number of beads from the contour which was really reached
    // keeps the beads exactly one diameter apart and puts a few more base pairs in each - about 12 bp per bead, which is the figure the
    // 2022 whole cell model used (11.8 bp per monomer). The genome is complete either way; only the resolution along it changes.
    UnsignedInt NumberOfBeadsOfResult = Parameters.NumberOfBeads;

    if (Parameters.TakeNumberOfBeadsFromAchievedContourLength == true)
        NumberOfBeadsOfResult = std::clamp(static_cast<UnsignedInt>(GetContourLengthOfClosedCurve() / (2.0 * Parameters.BeadRadiusInNm)), static_cast<UnsignedInt>(8), Parameters.NumberOfBeads);

    ResampleClosedCurveToUniformSpacing(NumberOfBeadsOfResult);

    Statistics.NumberOfOverlappingBeadsBeforeRelaxation = CountOverlappingBeads();

    // STAGE 3 - relaxation
    RelaxClosedCurveWithLocalMoves(Parameters.NumberOfRelaxationSweeps);

    // [ONE STEP = ONE VOXEL 2026-12] The growth, the rounding of the corners and the relaxation together never land exactly on the length
    // which was asked for, and they always land short. What is left is only a few per cent, so instead of trying to tune the growth any
    // further the whole chain is simply made a little larger about its own middle, in the same proportion in all three directions. The SHAPE
    // does not change at all, only the size, and the spacing then equals one voxel per base pair EXACTLY, by construction, which is what
    // stops two nucleotides which follow one another from ever wanting the same voxel.
    if (CellEngineConfigDataObject.GenerateDNAWithPairedNucleotidesInNeighbourVoxels == true)
        StretchChainToTheContourLengthWhichWasAskedFor(TargetContourLengthInNm);

    MeasureStatisticsOfGeneratedChain();

    Statistics.TimeOfGenerationInSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - TimeOfStart).count();

    return Beads.size() >= 8 && Statistics.NumberOfOverlappingBeads * 20 < Beads.size();
}

// [ONE STEP = ONE VOXEL 2026-12] NEW: makes the whole chain larger or smaller about its own middle so that its length becomes the length
// which was asked for. Every bead is moved along the line which joins it to the middle, by the same proportion, so the shape is untouched.
void CellEngineChromosomeChainGenerator::StretchChainToTheContourLengthWhichWasAskedFor(const double TargetContourLengthInNm)
{
    const double ContourLengthNow = GetContourLengthOfClosedCurve();

    if (Beads.empty() == true || ContourLengthNow <= 1e-9 || TargetContourLengthInNm <= ContourLengthNow)
        return;

    const double ProportionOfStretching = TargetContourLengthInNm / ContourLengthNow;

    ChromosomeBeadPosition MiddleOfChain{ 0.0, 0.0, 0.0 };

    for (const auto& BeadObject : Beads)
    {
        MiddleOfChain.X += BeadObject.X;
        MiddleOfChain.Y += BeadObject.Y;
        MiddleOfChain.Z += BeadObject.Z;
    }

    MiddleOfChain.X /= static_cast<double>(Beads.size());
    MiddleOfChain.Y /= static_cast<double>(Beads.size());
    MiddleOfChain.Z /= static_cast<double>(Beads.size());

    for (auto& BeadObject : Beads)
    {
        BeadObject.X = MiddleOfChain.X + (BeadObject.X - MiddleOfChain.X) * ProportionOfStretching;
        BeadObject.Y = MiddleOfChain.Y + (BeadObject.Y - MiddleOfChain.Y) * ProportionOfStretching;
        BeadObject.Z = MiddleOfChain.Z + (BeadObject.Z - MiddleOfChain.Z) * ProportionOfStretching;
    }

    // Making the chain larger pushes its outer parts past the wall of the cell, and a nucleotide outside the space cannot be placed at all.
    // Every bead which has been pushed out is therefore brought back to just inside the wall, along the line which joins it to the middle.
    UnsignedInt NumberOfBeadsBroughtBackInside = 0;

    for (auto& BeadObject : Beads)
    {
        const double DistanceFromMiddle = std::sqrt((BeadObject.X - MiddleOfChain.X) * (BeadObject.X - MiddleOfChain.X) + (BeadObject.Y - MiddleOfChain.Y) * (BeadObject.Y - MiddleOfChain.Y) + (BeadObject.Z - MiddleOfChain.Z) * (BeadObject.Z - MiddleOfChain.Z));

        if (DistanceFromMiddle <= Parameters.ConfiningRadiusInNm || DistanceFromMiddle <= 1e-9)
            continue;

        const double ProportionOfBringingBack = Parameters.ConfiningRadiusInNm / DistanceFromMiddle;

        BeadObject.X = MiddleOfChain.X + (BeadObject.X - MiddleOfChain.X) * ProportionOfBringingBack;
        BeadObject.Y = MiddleOfChain.Y + (BeadObject.Y - MiddleOfChain.Y) * ProportionOfBringingBack;
        BeadObject.Z = MiddleOfChain.Z + (BeadObject.Z - MiddleOfChain.Z) * ProportionOfBringingBack;

        NumberOfBeadsBroughtBackInside++;
    }

    LoggersManagerObject.Log(STREAM("CHAIN OF THE CHROMOSOME STRETCHED TO THE LENGTH ASKED FOR: from " << ContourLengthNow << " nm to " << GetContourLengthOfClosedCurve() << " nm, which is a proportion of " << ProportionOfStretching << ", and beads brought back inside the wall of the cell = " << NumberOfBeadsBroughtBackInside));
}

ChromosomeChainParameters CellEngineChromosomeChainGenerator::GetParametersForVoxelSpaceOfSize(const UnsignedInt SizeOfSimulationSpaceInEachDimension, const UnsignedInt GenomeLengthInBasePairs)
{
    ChromosomeChainParameters ParametersOfChain;

    // The SHAPE of the chromosome is the same at every size of the voxel space, because it is physics and not lattice: 10 bp per bead,
    // a bead of radius 1.7 nm and beads 3.4 nm apart. A bead smaller than one voxel is not a problem - it is simply drawn as one voxel -
    // so there is no reason to put more base pairs in a bead at 256^3. Taking the radius up with the number of base pairs would be wrong
    // anyway: a sphere of radius 3.4 nm has eight times the volume of the 20 bp of dsDNA it would stand for, and the chain would then fill
    // the cell with excluded volume it does not have. Only the drawing into voxels differs between the sizes.
    ParametersOfChain.GenomeLengthInBasePairs = GenomeLengthInBasePairs;
    ParametersOfChain.NumberOfBeads = (GenomeLengthInBasePairs + 9) / 10;
    // [ONE STEP = ONE VOXEL 2026-12] One bead stands for ten base pairs, so the spacing of the beads divided by ten is how far the axis
    // advances for ONE base pair, and that advance must be one whole voxel. The radius of the bead becomes half a voxel as well: the growth
    // of the chain stops when a new bead cannot be placed without touching another one, so a thick bead is exactly what stopped the axis from
    // reaching the length it was asked for. A thin thread may be folded far more tightly, which is what a long axis inside a small cell needs.
    if (CellEngineConfigDataObject.GenerateDNAWithPairedNucleotidesInNeighbourVoxels == true)
    {
        const double NanometresPerVoxel = CellEngineParticlesPhysicalSizesInVoxelSpace::GetNanometresPerVoxel(SizeOfSimulationSpaceInEachDimension);

        // One voxel of advance per base pair is NOT enough, which the measurement showed plainly: with a step of 1.04 voxels the positions
        // 10.4, 10.9 and 11.4 fall into the voxels 10, 10 and 11, so two nucleotides which follow one another still share a voxel and one of
        // them is pushed aside - 12 per cent of them were. The step is therefore ONE AND A HALF VOXELS, which leaves enough room that rounding
        // to whole voxels cannot bring two neighbours together.
        // [V35 2027-01] it comes from the configuration now, and its default is ONE voxel, so that the chain really touches
        const double NumberOfVoxelsOfAdvancePerBasePair = CellEngineConfigDataObject.NumberOfVoxelsOfAdvanceOfChromosomePerBasePair;

        ParametersOfChain.BeadSpacingInNm = 10.0 * NumberOfVoxelsOfAdvancePerBasePair * NanometresPerVoxel;
        // The thread must not be allowed to pass too close to itself. The two strands wind around the axis at half a voxel, so the thread is
        // about one voxel wide in all, and where it folds back on itself two passes need at least two voxels between their axes or their
        // nucleotides land in the same voxels. The radius of the bead is what keeps one pass away from another, so it is ONE WHOLE VOXEL. A
        // thicker bead makes the growth stop sooner, but that no longer matters, because the chain is stretched to the length asked for
        // afterwards in any case.
        ParametersOfChain.BeadRadiusInNm = 2.0 * NanometresPerVoxel;
    }
    else
    {
        ParametersOfChain.BeadSpacingInNm = 3.4;
        ParametersOfChain.BeadRadiusInNm = 1.7;
    }
    // [PART OF A BIGGER BOX 2026-12] the confining radius comes from the box itself instead of the former constant of 190 nm, which held
    // only while the box always stood for a whole cell. The cell radius is 0.390625 of the edge, so the value is 190 nm for 256^3, 512^3,
    // 1024^3 and 2048^3 exactly as before and NOTHING changes in any normal run, but a box which stands for a PART of a cell now confines
    // the chain to its own part instead of laying it out across a sphere which reaches far outside the voxels that exist.
    ParametersOfChain.ConfiningRadiusInNm = 0.95 * static_cast<double>(CellEngineParticlesPhysicalSizesInVoxelSpace::GetRadiusOfCellInVoxels(SizeOfSimulationSpaceInEachDimension)) * CellEngineParticlesPhysicalSizesInVoxelSpace::GetNanometresPerVoxel(SizeOfSimulationSpaceInEachDimension);
    ParametersOfChain.PersistenceLengthInNm = 45.0;
    ParametersOfChain.NumberOfBeadsPerSegmentOfGrowth = 16;

    // [ONE STEP = ONE VOXEL 2026-12] The growth builds the chain out of straight segments of this many beads. With the spacing raised so that
    // one base pair advances one whole voxel, sixteen beads make a segment of eighty nanometres, and a straight piece eighty nanometres long
    // simply cannot be fitted again and again inside a sphere whose radius is ninety five, so the growth gave up long before it reached the
    // length it was asked for. The segment is therefore kept at about a tenth of the radius of the sphere, which leaves it short enough to be
    // folded many times over.
    if (CellEngineConfigDataObject.GenerateDNAWithPairedNucleotidesInNeighbourVoxels == true)
        ParametersOfChain.NumberOfBeadsPerSegmentOfGrowth = std::max<UnsignedInt>(2, static_cast<UnsignedInt>(0.1 * ParametersOfChain.ConfiningRadiusInNm / ParametersOfChain.BeadSpacingInNm));

    // more sweeps where one voxel is coarse, because the drawing cannot repair what the relaxation leaves behind
    ParametersOfChain.NumberOfRelaxationSweeps = (GetNanometresPerVoxel(SizeOfSimulationSpaceInEachDimension) >= 1.0 ? 60 : 40);

    return ParametersOfChain;
}
