
#include <cmath>
#include <chrono>
#include <numbers>
#include <algorithm>

#include "CellEngineChromosomeDoubleHelixGenerator.h"
#include "CellEngineParticlesPhysicalSizesInVoxelSpace.h"

using namespace std;

// [HELIX 2026-12] NEW FILE - see the header for the geometry and for why the nucleotides can not sit on the axis.

namespace
{
    inline NucleotideOfChromosomePosition SubtractPositions(const NucleotideOfChromosomePosition& Position1, const NucleotideOfChromosomePosition& Position2)
    {
        return { Position1.X - Position2.X, Position1.Y - Position2.Y, Position1.Z - Position2.Z };
    }

    inline double GetDotProduct(const NucleotideOfChromosomePosition& Vector1, const NucleotideOfChromosomePosition& Vector2)
    {
        return Vector1.X * Vector2.X + Vector1.Y * Vector2.Y + Vector1.Z * Vector2.Z;
    }

    inline NucleotideOfChromosomePosition GetCrossProduct(const NucleotideOfChromosomePosition& Vector1, const NucleotideOfChromosomePosition& Vector2)
    {
        return { Vector1.Y * Vector2.Z - Vector1.Z * Vector2.Y, Vector1.Z * Vector2.X - Vector1.X * Vector2.Z, Vector1.X * Vector2.Y - Vector1.Y * Vector2.X };
    }

    inline double GetLengthOfVector(const NucleotideOfChromosomePosition& VectorParam)
    {
        return sqrt(GetDotProduct(VectorParam, VectorParam));
    }

    inline NucleotideOfChromosomePosition GetNormalizedVector(const NucleotideOfChromosomePosition& VectorParam)
    {
        const double LengthOfVector = GetLengthOfVector(VectorParam);

        return LengthOfVector < 1e-12 ? NucleotideOfChromosomePosition{ 1.0, 0.0, 0.0 } : NucleotideOfChromosomePosition{ VectorParam.X / LengthOfVector, VectorParam.Y / LengthOfVector, VectorParam.Z / LengthOfVector };
    }

    inline NucleotideOfChromosomePosition GetVectorMultipliedByScalar(const NucleotideOfChromosomePosition& VectorParam, const double Scalar)
    {
        return { VectorParam.X * Scalar, VectorParam.Y * Scalar, VectorParam.Z * Scalar };
    }

    // one reflection of a vector in the plane whose normal is the given vector - the step of the double reflection method
    inline NucleotideOfChromosomePosition GetVectorReflectedInPlaneOfNormal(const NucleotideOfChromosomePosition& VectorParam, const NucleotideOfChromosomePosition& NormalOfPlane)
    {
        const double SquareOfLengthOfNormal = GetDotProduct(NormalOfPlane, NormalOfPlane);

        if (SquareOfLengthOfNormal < 1e-24)
            return VectorParam;

        const double Factor = 2.0 * GetDotProduct(VectorParam, NormalOfPlane) / SquareOfLengthOfNormal;

        return { VectorParam.X - Factor * NormalOfPlane.X, VectorParam.Y - Factor * NormalOfPlane.Y, VectorParam.Z - Factor * NormalOfPlane.Z };
    }

    // any unit vector across the given one, chosen so that it never comes out near zero
    inline NucleotideOfChromosomePosition GetAnyVectorAcrossGivenVector(const NucleotideOfChromosomePosition& VectorParam)
    {
        const NucleotideOfChromosomePosition VectorOfAxisOfSmallestComponent = (fabs(VectorParam.X) <= fabs(VectorParam.Y) && fabs(VectorParam.X) <= fabs(VectorParam.Z)) ? NucleotideOfChromosomePosition{ 1.0, 0.0, 0.0 } : (fabs(VectorParam.Y) <= fabs(VectorParam.Z) ? NucleotideOfChromosomePosition{ 0.0, 1.0, 0.0 } : NucleotideOfChromosomePosition{ 0.0, 0.0, 1.0 });

        return GetNormalizedVector(GetCrossProduct(VectorParam, VectorOfAxisOfSmallestComponent));
    }
}

double CellEngineChromosomeDoubleHelixGenerator::GetArcPerNucleotideInNm(const DoubleHelixParameters& ParametersParam)
{
    const double CircumferenceOfOneTurn = 2.0 * numbers::pi * ParametersParam.RadiusOfBackboneInNm;
    const double RiseOfOneTurn = ParametersParam.NumberOfBasePairsPerTurn * ParametersParam.RisePerBasePairInNm;

    return sqrt(CircumferenceOfOneTurn * CircumferenceOfOneTurn + RiseOfOneTurn * RiseOfOneTurn) / ParametersParam.NumberOfBasePairsPerTurn;
}

bool CellEngineChromosomeDoubleHelixGenerator::CanEveryNucleotideHaveItsOwnVoxel(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
{
    // [ONE VOXEL PER NUCLEOTIDE BELOW THE GEOMETRIC LIMIT 2026-12] the switch lets the generator work below the limit as well, on the
    // decision of the author, because the voxel space is a logical model and not a measurement
    if (CellEngineConfigDataObject.AllowOneVoxelPerNucleotideBelowGeometricLimit == true)
        return true;

    // [ONE STEP = ONE VOXEL 2026-12] With the new geometry the arc per nucleotide is no longer the measured 0.688 nanometres: the chain is
    // stretched so that the advance per base pair is one and a half voxels, which is larger than a voxel at EVERY resolution by construction.
    // The old test compares against the measured arc and therefore answers no at 512^3 although the real geometry now fits perfectly well.
    // Only the switch forces it. The new geometry must NOT force it by itself: at a real 512^3 with the WHOLE genome, one voxel per
    // nucleotide needs an axis of 815 micrometres folded inside a sphere of 190 nanometres, the generator cannot build that, and the
    // measurement showed the result plainly - ZERO nucleotides placed. At 512^3 the chain of beads is therefore still the safe default.
    if (CellEngineConfigDataObject.AllowOneVoxelPerNucleotideBelowGeometricLimit == true)
        return true;

    return GetArcPerNucleotideInNm(DoubleHelixParameters{}) >= CellEngineParticlesPhysicalSizesInVoxelSpace::GetNanometresPerVoxel(SizeOfSimulationSpaceInEachDimension);
}

double CellEngineChromosomeDoubleHelixGenerator::GetLengthOfClosedCurve(const vector<ChromosomeBeadPosition>& Beads)
{
    double LengthOfCurve = 0.0;

    for (UnsignedInt IndexOfBead = 0; IndexOfBead < Beads.size(); IndexOfBead++)
    {
        const auto& BeadOfStart = Beads[IndexOfBead];
        const auto& BeadOfEnd = Beads[(IndexOfBead + 1) % Beads.size()];

        LengthOfCurve += GetLengthOfVector(NucleotideOfChromosomePosition{ BeadOfEnd.X - BeadOfStart.X, BeadOfEnd.Y - BeadOfStart.Y, BeadOfEnd.Z - BeadOfStart.Z });
    }

    return LengthOfCurve;
}

// the axis arrives as one bead per ten base pairs, and the helix needs one point per base pair, so the curve is walked once at a constant
// step and a point is written at every base pair. One pass, no searching: the index of the segment only ever moves forward.
void CellEngineChromosomeDoubleHelixGenerator::ResampleAxisToOnePointPerBasePair(const vector<ChromosomeBeadPosition>& Beads, const UnsignedInt NumberOfBasePairs)
{
    PointsOfAxis.clear();
    PointsOfAxis.reserve(NumberOfBasePairs);

    const double LengthOfCurve = GetLengthOfClosedCurve(Beads);
    const double StepAlongCurve = LengthOfCurve / static_cast<double>(NumberOfBasePairs);

    Statistics.LengthOfAxisInNm = LengthOfCurve;

    UnsignedInt IndexOfSegment = 0;
    double DistanceAlongCurrentSegment = 0.0;
    double LengthOfCurrentSegment = 0.0;

    const auto SetLengthOfCurrentSegment = [&]()
    {
        const auto& BeadOfStart = Beads[IndexOfSegment % Beads.size()];
        const auto& BeadOfEnd = Beads[(IndexOfSegment + 1) % Beads.size()];

        LengthOfCurrentSegment = GetLengthOfVector(NucleotideOfChromosomePosition{ BeadOfEnd.X - BeadOfStart.X, BeadOfEnd.Y - BeadOfStart.Y, BeadOfEnd.Z - BeadOfStart.Z });
    };

    SetLengthOfCurrentSegment();

    for (UnsignedInt IndexOfBasePair = 0; IndexOfBasePair < NumberOfBasePairs; IndexOfBasePair++)
    {
        while (DistanceAlongCurrentSegment > LengthOfCurrentSegment && IndexOfSegment + 1 < Beads.size() * 2)
        {
            DistanceAlongCurrentSegment -= LengthOfCurrentSegment;
            IndexOfSegment++;

            SetLengthOfCurrentSegment();
        }

        const auto& BeadOfStart = Beads[IndexOfSegment % Beads.size()];
        const auto& BeadOfEnd = Beads[(IndexOfSegment + 1) % Beads.size()];

        const double FractionAlongSegment = LengthOfCurrentSegment < 1e-12 ? 0.0 : DistanceAlongCurrentSegment / LengthOfCurrentSegment;

        PointsOfAxis.push_back(NucleotideOfChromosomePosition{ BeadOfStart.X + (BeadOfEnd.X - BeadOfStart.X) * FractionAlongSegment, BeadOfStart.Y + (BeadOfEnd.Y - BeadOfStart.Y) * FractionAlongSegment, BeadOfStart.Z + (BeadOfEnd.Z - BeadOfStart.Z) * FractionAlongSegment });

        DistanceAlongCurrentSegment += StepAlongCurve;
    }
}

void CellEngineChromosomeDoubleHelixGenerator::ComputeTangentsOfAxis()
{
    TangentsOfAxis.clear();
    TangentsOfAxis.reserve(PointsOfAxis.size());

    // the tangent at a point of a closed curve is taken from its two neighbours, which is less noisy than one forward difference
    for (UnsignedInt IndexOfPoint = 0; IndexOfPoint < PointsOfAxis.size(); IndexOfPoint++)
    {
        const auto& PointOfPrevious = PointsOfAxis[(IndexOfPoint + PointsOfAxis.size() - 1) % PointsOfAxis.size()];
        const auto& PointOfNext = PointsOfAxis[(IndexOfPoint + 1) % PointsOfAxis.size()];

        TangentsOfAxis.push_back(GetNormalizedVector(SubtractPositions(PointOfNext, PointOfPrevious)));
    }
}

// the double reflection method of Wang, Juttler, Zheng and Liu - the frame is carried from one point to the next by two reflections, which
// adds no twist of its own. See the header for why the Frenet frame can not be used here.
void CellEngineChromosomeDoubleHelixGenerator::CarryRotationMinimizingFrameAlongAxis()
{
    NormalsOfAxis.clear();
    NormalsOfAxis.reserve(PointsOfAxis.size());

    NormalsOfAxis.push_back(GetAnyVectorAcrossGivenVector(TangentsOfAxis[0]));

    for (UnsignedInt IndexOfPoint = 1; IndexOfPoint < PointsOfAxis.size(); IndexOfPoint++)
    {
        const NucleotideOfChromosomePosition VectorBetweenPoints = SubtractPositions(PointsOfAxis[IndexOfPoint], PointsOfAxis[IndexOfPoint - 1]);

        const NucleotideOfChromosomePosition NormalAfterFirstReflection = GetVectorReflectedInPlaneOfNormal(NormalsOfAxis[IndexOfPoint - 1], VectorBetweenPoints);
        const NucleotideOfChromosomePosition TangentAfterFirstReflection = GetVectorReflectedInPlaneOfNormal(TangentsOfAxis[IndexOfPoint - 1], VectorBetweenPoints);

        const NucleotideOfChromosomePosition VectorBetweenTangents = SubtractPositions(TangentsOfAxis[IndexOfPoint], TangentAfterFirstReflection);

        NormalsOfAxis.push_back(GetNormalizedVector(GetVectorReflectedInPlaneOfNormal(NormalAfterFirstReflection, VectorBetweenTangents)));
    }
}

// the curve is closed, so the frame carried all the way round does not come back to where it started. The leftover angle is spread evenly
// over every point, which closes the helix smoothly instead of leaving one seam where the two ends meet.
void CellEngineChromosomeDoubleHelixGenerator::SpreadAngleOfClosureOverAllPointsOfAxis()
{
    const NucleotideOfChromosomePosition NormalOfStart = NormalsOfAxis[0];
    const NucleotideOfChromosomePosition NormalOfEnd = NormalsOfAxis.back();
    const NucleotideOfChromosomePosition TangentOfEnd = TangentsOfAxis.back();

    const NucleotideOfChromosomePosition BinormalOfEnd = GetCrossProduct(TangentOfEnd, NormalOfEnd);

    const double AngleOfClosure = atan2(GetDotProduct(NormalOfStart, BinormalOfEnd), GetDotProduct(NormalOfStart, NormalOfEnd));

    Statistics.AngleOfClosureOfFrameInDegrees = AngleOfClosure * 180.0 / numbers::pi;

    const double AngleOfCorrectionPerPoint = AngleOfClosure / static_cast<double>(NormalsOfAxis.size());

    for (UnsignedInt IndexOfPoint = 0; IndexOfPoint < NormalsOfAxis.size(); IndexOfPoint++)
    {
        const double AngleOfCorrection = AngleOfCorrectionPerPoint * static_cast<double>(IndexOfPoint);

        const NucleotideOfChromosomePosition BinormalOfPoint = GetCrossProduct(TangentsOfAxis[IndexOfPoint], NormalsOfAxis[IndexOfPoint]);

        const double CosinusOfCorrection = cos(AngleOfCorrection);
        const double SinusOfCorrection = sin(AngleOfCorrection);

        NormalsOfAxis[IndexOfPoint] = GetNormalizedVector(NucleotideOfChromosomePosition{ NormalsOfAxis[IndexOfPoint].X * CosinusOfCorrection + BinormalOfPoint.X * SinusOfCorrection, NormalsOfAxis[IndexOfPoint].Y * CosinusOfCorrection + BinormalOfPoint.Y * SinusOfCorrection, NormalsOfAxis[IndexOfPoint].Z * CosinusOfCorrection + BinormalOfPoint.Z * SinusOfCorrection });
    }
}

void CellEngineChromosomeDoubleHelixGenerator::PlaceNucleotidesOfBothStrandsAroundAxis()
{
    NucleotidesOfFirstStrand.clear();
    NucleotidesOfSecondStrand.clear();
    NucleotidesOfFirstStrand.reserve(PointsOfAxis.size());
    NucleotidesOfSecondStrand.reserve(PointsOfAxis.size());

    // [ONE STEP = ONE VOXEL 2026-12] the two backbones stand apart by the chord of the circle, which is 2 * radius * sin(half the angle
    // between the strands), and with 143 degrees that chord is 1.897 radii. To make the chord exactly ONE VOXEL, so that the two nucleotides
    // of one pair fall into two touching voxels with nothing in between, the radius is one voxel divided by 1.897.
    DoubleHelixParameters ParametersUsedForPlacing = Parameters;

    if (CellEngineConfigDataObject.GenerateDNAWithPairedNucleotidesInNeighbourVoxels == true)
    {
        const double NanometresPerVoxel = CellEngineParticlesPhysicalSizesInVoxelSpace::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

        ParametersUsedForPlacing.RadiusOfBackboneInNm = NanometresPerVoxel / (2.0 * sin(Parameters.AngleBetweenStrandsInDegrees * numbers::pi / 180.0 / 2.0));
        ParametersUsedForPlacing.RisePerBasePairInNm = NanometresPerVoxel;
    }

    const double AngleOfTurnPerBasePair = 2.0 * numbers::pi / ParametersUsedForPlacing.NumberOfBasePairsPerTurn;
    const double AngleBetweenStrands = ParametersUsedForPlacing.AngleBetweenStrandsInDegrees * numbers::pi / 180.0;

    for (UnsignedInt IndexOfBasePair = 0; IndexOfBasePair < PointsOfAxis.size(); IndexOfBasePair++)
    {
        const NucleotideOfChromosomePosition& PointOfAxis = PointsOfAxis[IndexOfBasePair];
        const NucleotideOfChromosomePosition& NormalOfPoint = NormalsOfAxis[IndexOfBasePair];
        const NucleotideOfChromosomePosition BinormalOfPoint = GetCrossProduct(TangentsOfAxis[IndexOfBasePair], NormalOfPoint);

        const double AngleOfFirstStrand = AngleOfTurnPerBasePair * static_cast<double>(IndexOfBasePair);
        const double AngleOfSecondStrand = AngleOfFirstStrand + AngleBetweenStrands;

        const auto GetPositionOfNucleotideAtAngle = [&](const double AngleOfStrand)
        {
            const NucleotideOfChromosomePosition OffsetAlongNormal = GetVectorMultipliedByScalar(NormalOfPoint, ParametersUsedForPlacing.RadiusOfBackboneInNm * cos(AngleOfStrand));
            const NucleotideOfChromosomePosition OffsetAlongBinormal = GetVectorMultipliedByScalar(BinormalOfPoint, ParametersUsedForPlacing.RadiusOfBackboneInNm * sin(AngleOfStrand));

            return NucleotideOfChromosomePosition{ PointOfAxis.X + OffsetAlongNormal.X + OffsetAlongBinormal.X, PointOfAxis.Y + OffsetAlongNormal.Y + OffsetAlongBinormal.Y, PointOfAxis.Z + OffsetAlongNormal.Z + OffsetAlongBinormal.Z };
        };

        NucleotidesOfFirstStrand.push_back(GetPositionOfNucleotideAtAngle(AngleOfFirstStrand));
        NucleotidesOfSecondStrand.push_back(GetPositionOfNucleotideAtAngle(AngleOfSecondStrand));
    }
}

void CellEngineChromosomeDoubleHelixGenerator::MeasureStatisticsOfGeneratedNucleotides()
{
    Statistics.NumberOfBasePairsGenerated = NucleotidesOfFirstStrand.size();
    Statistics.NumberOfNucleotidesGenerated = NucleotidesOfFirstStrand.size() + NucleotidesOfSecondStrand.size();

    double SumOfDistancesBetweenNeighbours = 0.0;
    double MinimalDistanceBetweenStrands = 1e30;

    for (UnsignedInt IndexOfNucleotide = 0; IndexOfNucleotide < NucleotidesOfFirstStrand.size(); IndexOfNucleotide++)
    {
        const UnsignedInt IndexOfNext = (IndexOfNucleotide + 1) % NucleotidesOfFirstStrand.size();

        SumOfDistancesBetweenNeighbours += GetLengthOfVector(SubtractPositions(NucleotidesOfFirstStrand[IndexOfNext], NucleotidesOfFirstStrand[IndexOfNucleotide]));

        MinimalDistanceBetweenStrands = min(MinimalDistanceBetweenStrands, GetLengthOfVector(SubtractPositions(NucleotidesOfSecondStrand[IndexOfNucleotide], NucleotidesOfFirstStrand[IndexOfNucleotide])));
    }

    Statistics.MeanDistanceBetweenNeighbourNucleotidesInNm = NucleotidesOfFirstStrand.empty() == true ? 0.0 : SumOfDistancesBetweenNeighbours / static_cast<double>(NucleotidesOfFirstStrand.size());
    Statistics.MinimalDistanceBetweenNucleotidesOfBothStrandsInNm = MinimalDistanceBetweenStrands;
}

// [AD 3 2026-12] ONE POINT OF THE AXIS IS PUSHED OUT OF ONE PARTICLE WHICH ALREADY STANDS IN THE SPACE.
// The point is moved straight away from the middle of that particle until it is just outside it, so the double helix wound around the axis
// no longer runs through the particle and none of its nucleotides is lost. A point which lies exactly in the middle has no direction to be
// pushed along, so it is pushed along X, which is as good as any other direction there.
bool CellEngineChromosomeDoubleHelixGenerator::PushOnePointOfAxisOutOfOneObstacle(NucleotideOfChromosomePosition& PointOfAxis, const ChromosomeObstacleSphere& ObstacleObject, const double MarginInNm)
{
    const double DistanceToKeep = ObstacleObject.RadiusInNm + MarginInNm;

    const double DifferenceX = PointOfAxis.X - ObstacleObject.X;
    const double DifferenceY = PointOfAxis.Y - ObstacleObject.Y;
    const double DifferenceZ = PointOfAxis.Z - ObstacleObject.Z;

    const double SquaredDistance = DifferenceX * DifferenceX + DifferenceY * DifferenceY + DifferenceZ * DifferenceZ;

    if (SquaredDistance >= DistanceToKeep * DistanceToKeep)
        return false;

    const double Distance = std::sqrt(SquaredDistance);

    if (Distance < 1e-9)
    {
        PointOfAxis.X = ObstacleObject.X + DistanceToKeep;

        return true;
    }

    const double HowMuchFurtherTheMultiplierMustTakeIt = DistanceToKeep / Distance;

    PointOfAxis.X = ObstacleObject.X + DifferenceX * HowMuchFurtherTheMultiplierMustTakeIt;
    PointOfAxis.Y = ObstacleObject.Y + DifferenceY * HowMuchFurtherTheMultiplierMustTakeIt;
    PointOfAxis.Z = ObstacleObject.Z + DifferenceZ * HowMuchFurtherTheMultiplierMustTakeIt;

    return true;
}

UnsignedInt CellEngineChromosomeDoubleHelixGenerator::PushPointsOfAxisOutOfObstaclesInOnePass(const vector<ChromosomeObstacleSphere>& Obstacles, const double MarginInNm)
{
    UnsignedInt NumberOfPointsPushedOut = 0;

    for (auto& PointOfAxis : PointsOfAxis)
        for (const auto& ObstacleObject : Obstacles)
            if (PushOnePointOfAxisOutOfOneObstacle(PointOfAxis, ObstacleObject, MarginInNm) == true)
                NumberOfPointsPushedOut++;

    return NumberOfPointsPushedOut;
}

// Why this is needed at all: the folded chain is born as a ring of twelve vertices which is drawn without looking at anything, and the growth
// which follows only refuses to ADD a vertex inside a particle - it can never undo a crossing the ring already had. Pushing a point out of one
// particle can put it inside a neighbouring one, so the pass is repeated a few times, and it stops as soon as a pass has nothing left to move.
UnsignedInt CellEngineChromosomeDoubleHelixGenerator::PushPointsOfAxisOutOfObstacles(const vector<ChromosomeObstacleSphere>& Obstacles, const double MarginInNm, const UnsignedInt NumberOfPasses)
{
    UnsignedInt NumberOfPointsPushedOut = 0;

    for (UnsignedInt IndexOfPass = 0; IndexOfPass < NumberOfPasses; IndexOfPass++)
    {
        const UnsignedInt NumberOfPointsPushedOutInThisPass = PushPointsOfAxisOutOfObstaclesInOnePass(Obstacles, MarginInNm);

        NumberOfPointsPushedOut += NumberOfPointsPushedOutInThisPass;

        if (NumberOfPointsPushedOutInThisPass == 0)
            break;
    }

    return NumberOfPointsPushedOut;
}

bool CellEngineChromosomeDoubleHelixGenerator::GenerateNucleotidesOfBothStrands(const vector<ChromosomeBeadPosition>& Beads, const DoubleHelixParameters& ParametersParam, const vector<ChromosomeObstacleSphere>& Obstacles, const double MarginOfPushingOutOfObstaclesInNm)
{
    const auto TimeOfStart = chrono::high_resolution_clock::now();

    Parameters = ParametersParam;
    Statistics = DoubleHelixStatistics{};

    if (Beads.size() < 8 || Parameters.NumberOfBasePairsOfGenome < 8)
        return false;

    ResampleAxisToOnePointPerBasePair(Beads, Parameters.NumberOfBasePairsOfGenome);

    // the axis is cleared of everything which already stands in the space BEFORE the frame and the strands are built on it, so that the
    // nucleotides are wound around an axis which is already outside those particles
    if (Obstacles.empty() == false && MarginOfPushingOutOfObstaclesInNm > 0.0)
        Statistics.NumberOfPointsOfAxisPushedOutOfObstacles = PushPointsOfAxisOutOfObstacles(Obstacles, MarginOfPushingOutOfObstaclesInNm, 8);

    ComputeTangentsOfAxis();
    CarryRotationMinimizingFrameAlongAxis();
    SpreadAngleOfClosureOverAllPointsOfAxis();
    PlaceNucleotidesOfBothStrandsAroundAxis();
    MeasureStatisticsOfGeneratedNucleotides();

    Statistics.TimeOfGenerationInSeconds = chrono::duration<double>(chrono::high_resolution_clock::now() - TimeOfStart).count();

    return NucleotidesOfFirstStrand.size() == Parameters.NumberOfBasePairsOfGenome;
}
