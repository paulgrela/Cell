
#include "CellEngineParticlesKindsManager.h"

#include "CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator.h"

#ifdef USING_MODULES
import CellEngineColors;
#else
#include "CellEngineColors.h"
#endif

using namespace std;

// [NUCLEOTIDES 2026-12] NEW FILE: it draws ONE PARTICLE PER NUCLEOTIDE of both strands into the voxel space, from the positions which
// CellEngineChromosomeDoubleHelixGenerator computed around the axis of the chromosome. See that header for the geometry and for why the
// nucleotides wind around the axis instead of lying on it.
//
// This is the resolution which CellEngine keeps and which the reference model does not: there a monomer of the spatial chromosome is ten
// base pairs, here a particle is one nucleotide, so a polymerase can walk the genome base by base. It costs 1,086,758 particles for the
// whole genome of JCVI-syn3A, against 54,338 for the chain of beads.
//
// The loop below is the hot part of the generation of the whole cell, so it does no allocation of its own, keeps the pointers of the
// previous nucleotide of each strand in registers, and tests a voxel directly instead of going through the generator of shapes.

// the voxel which holds a position given in nanometres from the centre of the cell
void CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetVoxelPositionOfNucleotide(const NucleotideOfChromosomePosition& PositionOfNucleotide, const double NanometresPerVoxel, const double CentreOfSpaceInVoxels, UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ)
{
    PosX = static_cast<UnsignedInt>(llround(PositionOfNucleotide.X / NanometresPerVoxel + CentreOfSpaceInVoxels));
    PosY = static_cast<UnsignedInt>(llround(PositionOfNucleotide.Y / NanometresPerVoxel + CentreOfSpaceInVoxels));
    PosZ = static_cast<UnsignedInt>(llround(PositionOfNucleotide.Z / NanometresPerVoxel + CentreOfSpaceInVoxels));
}

bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::IsVoxelInsideSpaceAndFree(const UnsignedInt PosX, const UnsignedInt PosY, const UnsignedInt PosZ) const
{
    const UnsignedInt SizeOfSpace = CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension;

    if (PosX >= SizeOfSpace || PosY >= SizeOfSpace || PosZ >= SizeOfSpace)
        return false;

    return GetSpaceVoxel(PosX, PosY, PosZ) == GetZeroSimulationSpaceVoxel();
}

// A tight turn of the axis squeezes the inner strand, and there about one nucleotide in four hundred wants a voxel which its neighbour has
// already taken. The nucleotide is then moved to the nearest free voxel of the 26 around it, which is a move of at most one voxel and so
// below the resolution of the space anyway. Giving up on the nucleotide instead would leave a hole in the genome, which is far worse.
// [NO NUCLEOTIDE LEFT OUT 2026-12] NEW - looks for a free voxel in the shell of voxels which are exactly this many steps away from the wanted
// one. Separated into its own function so that the search can be made ring by ring, nearest ring first, which keeps every nucleotide as close
// to where the helix wanted it as it can be.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::FindFreeVoxelInShellAroundPositionOfNucleotide(UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ, const SignedInt DistanceOfShell) const
{
    const UnsignedInt PosXWanted = PosX, PosYWanted = PosY, PosZWanted = PosZ;

    for (SignedInt OffsetZ = -DistanceOfShell; OffsetZ <= DistanceOfShell; OffsetZ++)
        for (SignedInt OffsetY = -DistanceOfShell; OffsetY <= DistanceOfShell; OffsetY++)
            for (SignedInt OffsetX = -DistanceOfShell; OffsetX <= DistanceOfShell; OffsetX++)
            {
                // only the outer skin of the cube is looked at - everything inside it was already looked at by the smaller shells before
                if (std::abs(OffsetX) != DistanceOfShell && std::abs(OffsetY) != DistanceOfShell && std::abs(OffsetZ) != DistanceOfShell)
                    continue;

                const UnsignedInt TestedPosX = PosXWanted + static_cast<UnsignedInt>(OffsetX);
                const UnsignedInt TestedPosY = PosYWanted + static_cast<UnsignedInt>(OffsetY);
                const UnsignedInt TestedPosZ = PosZWanted + static_cast<UnsignedInt>(OffsetZ);

                if (IsVoxelInsideSpaceAndFree(TestedPosX, TestedPosY, TestedPosZ) == true)
                {
                    PosX = TestedPosX, PosY = TestedPosY, PosZ = TestedPosZ;

                    return true;
                }
            }

    return false;
}

// [NO NUCLEOTIDE LEFT OUT 2026-12] CHANGED - the search now goes outwards shell by shell instead of looking only at the twenty six voxels which
// touch the wanted one.
//
// WHY. When no free voxel was found the nucleotide was NOT CREATED AT ALL, so its letter went missing from the chain of nucleotides. A
// polymerase reads the sequence by walking that chain, so a missing letter makes the SEQUENCE ITSELF WRONG and not merely the drawing of the
// helix. Measured in the octant: about one letter in every seventeen was missing, which damages roughly three promoter boxes in every ten and
// every gene that contains a gap.
//
// The cost is almost nothing, because the voxel the helix wanted is free for the great majority of nucleotides and then the very first test
// below answers the question. Only the few per cent which collide pay for the wider search, and they pay only until a free voxel is found.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::FindFreeVoxelNearPositionOfNucleotide(UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ) const
{
    if (IsVoxelInsideSpaceAndFree(PosX, PosY, PosZ) == true)
        return true;

    const SignedInt MaximalDistanceToSearch = static_cast<SignedInt>(std::max(UnsignedInt{ 1 }, CellEngineConfigDataObject.MaximalDistanceInVoxelsForPlacingNucleotideOfChromosome));

    for (SignedInt DistanceOfShell = 1; DistanceOfShell <= MaximalDistanceToSearch; DistanceOfShell++)
        if (FindFreeVoxelInShellAroundPositionOfNucleotide(PosX, PosY, PosZ, DistanceOfShell) == true)
            return true;

    return false;
}

// [V38 2027-01] THE SECOND VOXEL OF A NUCLEOTIDE - the free voxel touching this nucleotide which lies NEAREST TO ITS NEIGHBOUR.
//
// When the neighbour is two voxels away, the nearest of the twenty six is exactly the one in between, so the two nucleotides are joined into one
// unbroken piece of chain. When the neighbour is already touching, the nearest one is simply the voxel on that side, which is what
// AlwaysTwoVoxelsForEachNucleotide wants. Nothing is moved: the nucleotide keeps the place the curve asked for and only grows by one voxel.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::FindTheSecondVoxelOfNucleotideTowardsItsNeighbour(const Particle* const ParticleBefore, const UnsignedInt PosX, const UnsignedInt PosY, const UnsignedInt PosZ, UnsignedInt& SecondPosX, UnsignedInt& SecondPosY, UnsignedInt& SecondPosZ) const
{
    if (ParticleBefore == nullptr || ParticleBefore->ListOfVoxels.empty() == true)
        return false;

    const auto& VoxelOfTheNucleotideBefore = ParticleBefore->ListOfVoxels[0];

    bool AFreeVoxelWasFound = false;
    double DistanceOfTheBestVoxel = 0.0;

    for (SignedInt OffsetX = -1; OffsetX <= 1; OffsetX++)
        for (SignedInt OffsetY = -1; OffsetY <= 1; OffsetY++)
            for (SignedInt OffsetZ = -1; OffsetZ <= 1; OffsetZ++)
            {
                if (OffsetX == 0 && OffsetY == 0 && OffsetZ == 0)
                    continue;

                // [V39 2027-01] how many of the three directions are stepped decides HOW the two voxels meet: one direction is a whole WALL
                // shared between them, two directions is only an EDGE, three directions is only a CORNER.
                const UnsignedInt NumberOfDirectionsStepped = (OffsetX != 0 ? 1 : 0) + (OffsetY != 0 ? 1 : 0) + (OffsetZ != 0 ? 1 : 0);

                if (CellEngineConfigDataObject.TypeOfJoiningTheTwoVoxelsOfOneNucleotide == CellEngineConfigData::TypesOfJoiningTheTwoVoxelsOfOneNucleotide::AtLeastByAnEdge && NumberOfDirectionsStepped > 2)
                    continue;

                if (CellEngineConfigDataObject.TypeOfJoiningTheTwoVoxelsOfOneNucleotide == CellEngineConfigData::TypesOfJoiningTheTwoVoxelsOfOneNucleotide::AtLeastByAWall && NumberOfDirectionsStepped > 1)
                    continue;

                const SignedInt CandidateX = static_cast<SignedInt>(PosX) + OffsetX, CandidateY = static_cast<SignedInt>(PosY) + OffsetY, CandidateZ = static_cast<SignedInt>(PosZ) + OffsetZ;

                if (CandidateX < 0 || CandidateY < 0 || CandidateZ < 0)
                    continue;

                UnsignedInt TryX = static_cast<UnsignedInt>(CandidateX), TryY = static_cast<UnsignedInt>(CandidateY), TryZ = static_cast<UnsignedInt>(CandidateZ);

                if (IsVoxelInsideSpaceAndFree(TryX, TryY, TryZ) == false)
                    continue;

                const double DistanceToTheNeighbour = std::sqrt((static_cast<double>(TryX) - VoxelOfTheNucleotideBefore.X) * (static_cast<double>(TryX) - VoxelOfTheNucleotideBefore.X) + (static_cast<double>(TryY) - VoxelOfTheNucleotideBefore.Y) * (static_cast<double>(TryY) - VoxelOfTheNucleotideBefore.Y) + (static_cast<double>(TryZ) - VoxelOfTheNucleotideBefore.Z) * (static_cast<double>(TryZ) - VoxelOfTheNucleotideBefore.Z));

                if (AFreeVoxelWasFound == false || DistanceToTheNeighbour < DistanceOfTheBestVoxel)
                {
                    DistanceOfTheBestVoxel = DistanceToTheNeighbour;
                    SecondPosX = TryX, SecondPosY = TryY, SecondPosZ = TryZ;
                    AFreeVoxelWasFound = true;
                }
            }

    return AFreeVoxelWasFound;
}

// [V35 2027-01] WHEN THE VOXEL A NUCLEOTIDE WANTS IS TAKEN, THE CHAIN MUST NOT BE LEFT WITH A HOLE.
//
// The search which ran until now looked for any free voxel in widening shells around the place the nucleotide wanted, and took the first one it
// met. That keeps the nucleotide near where it belongs but says nothing about the nucleotide BEFORE it, so the chain was quite often left with an
// empty voxel in the middle of it - and a thread one voxel thick with holes in it is a broken thread on the screen.
//
// This looks first among the twenty six voxels which TOUCH the nucleotide before, and of those takes the free one nearest to the place the
// nucleotide wanted. The chain therefore stays joined voxel by voxel, and the nucleotide still goes as near as it can to where it belongs. Only
// if every one of the twenty six is taken does the old search in widening shells run.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::FindFreeVoxelTouchingTheNucleotideBefore(const Particle* const ParticleBefore, UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ) const
{
    if (ParticleBefore == nullptr || ParticleBefore->ListOfVoxels.empty() == true)
        return false;

    const auto& VoxelOfTheNucleotideBefore = ParticleBefore->ListOfVoxels[0];

    const double PosXWanted = static_cast<double>(PosX), PosYWanted = static_cast<double>(PosY), PosZWanted = static_cast<double>(PosZ);

    bool AFreeVoxelWasFound = false;
    double DistanceOfTheBestVoxel = 0.0;
    UnsignedInt BestX = 0, BestY = 0, BestZ = 0;

    for (SignedInt OffsetX = -1; OffsetX <= 1; OffsetX++)
        for (SignedInt OffsetY = -1; OffsetY <= 1; OffsetY++)
            for (SignedInt OffsetZ = -1; OffsetZ <= 1; OffsetZ++)
            {
                if (OffsetX == 0 && OffsetY == 0 && OffsetZ == 0)
                    continue;

                const SignedInt CandidateX = static_cast<SignedInt>(VoxelOfTheNucleotideBefore.X) + OffsetX;
                const SignedInt CandidateY = static_cast<SignedInt>(VoxelOfTheNucleotideBefore.Y) + OffsetY;
                const SignedInt CandidateZ = static_cast<SignedInt>(VoxelOfTheNucleotideBefore.Z) + OffsetZ;

                if (CandidateX < 0 || CandidateY < 0 || CandidateZ < 0)
                    continue;

                UnsignedInt TryX = static_cast<UnsignedInt>(CandidateX), TryY = static_cast<UnsignedInt>(CandidateY), TryZ = static_cast<UnsignedInt>(CandidateZ);

                if (IsVoxelInsideSpaceAndFree(TryX, TryY, TryZ) == false)
                    continue;

                const double DistanceToTheWantedPlace = std::sqrt((TryX - PosXWanted) * (TryX - PosXWanted) + (TryY - PosYWanted) * (TryY - PosYWanted) + (TryZ - PosZWanted) * (TryZ - PosZWanted));

                if (AFreeVoxelWasFound == false || DistanceToTheWantedPlace < DistanceOfTheBestVoxel)
                {
                    DistanceOfTheBestVoxel = DistanceToTheWantedPlace;
                    BestX = TryX, BestY = TryY, BestZ = TryZ;
                    AFreeVoxelWasFound = true;
                }
            }

    if (AFreeVoxelWasFound == false)
        return false;

    PosX = BestX, PosY = BestY, PosZ = BestZ;

    return true;
}

// [V35 2027-01] The last resort, so that EVERY nucleotide is placed. The ordinary search stops at the distance named in the configuration and a
// nucleotide for which nothing was free within it was simply left out of the genome - and a genome with letters missing is a genome transcription
// cannot read properly. This goes on widening the shells beyond that distance until a free voxel is found. How far it ever had to go is counted
// and written in the log, so that a chromosome which needed a long search can be recognised.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::FindFreeVoxelHoweverFarItHasToLook(UnsignedInt& PosX, UnsignedInt& PosY, UnsignedInt& PosZ) const
{
    const SignedInt DistanceAlreadySearched = static_cast<SignedInt>(std::max(UnsignedInt{ 1 }, CellEngineConfigDataObject.MaximalDistanceInVoxelsForPlacingNucleotideOfChromosome));
    const SignedInt GreatestDistanceToSearch = static_cast<SignedInt>(CellEngineConfigDataObject.GreatestDistanceInVoxelsEverSearchedForPlacingNucleotide);

    for (SignedInt DistanceOfShell = DistanceAlreadySearched + 1; DistanceOfShell <= GreatestDistanceToSearch; DistanceOfShell++)
        if (FindFreeVoxelInShellAroundPositionOfNucleotide(PosX, PosY, PosZ, DistanceOfShell) == true)
        {
            GreatestDistanceEverNeededToPlaceANucleotide = std::max(GreatestDistanceEverNeededToPlaceANucleotide, static_cast<UnsignedInt>(DistanceOfShell));
            NumberOfNucleotidesWhichNeededTheLongSearch++;

            return true;
        }

    return false;
}

// one nucleotide of one strand: the particle, its link to the nucleotide before it, and its single voxel
// [V44 2027-01] How two voxels meet: 1 by a WALL - they differ by one in a single direction and share a whole face; 2 by an EDGE - they differ
// in two directions and share only a line; 3 by a CORNER - they differ in all three and share only a point. 0 means they are more than one voxel
// apart in some direction, or are one and the same voxel.
UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::HowTwoVoxelsMeet(const UnsignedInt X1, const UnsignedInt Y1, const UnsignedInt Z1, const UnsignedInt X2, const UnsignedInt Y2, const UnsignedInt Z2)
{
    const SignedInt DifferenceX = std::abs(static_cast<SignedInt>(X1) - static_cast<SignedInt>(X2));
    const SignedInt DifferenceY = std::abs(static_cast<SignedInt>(Y1) - static_cast<SignedInt>(Y2));
    const SignedInt DifferenceZ = std::abs(static_cast<SignedInt>(Z1) - static_cast<SignedInt>(Z2));

    if (DifferenceX > 1 || DifferenceY > 1 || DifferenceZ > 1)
        return 0;

    return static_cast<UnsignedInt>((DifferenceX == 1) + (DifferenceY == 1) + (DifferenceZ == 1));
}

// [V44 2027-01] The closest joint between the two voxels of one half of a square and any voxel of the nucleotide before it on the same strand.
// Closest means the smallest number: a wall beats an edge, an edge beats a corner. 0 means the half does not touch that nucleotide at all.
UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::HowAHalfOfASquareMeetsTheNucleotideBefore(const Particle* const ParticleBefore, const OneVoxelOfASquareOfABasePair VoxelsOfThisHalf[2])
{
    if (ParticleBefore == nullptr || ParticleBefore->ListOfVoxels.empty() == true)
        return 0;

    UnsignedInt ClosestJoint = 0;

    for (const auto& VoxelOfTheNucleotideBefore : ParticleBefore->ListOfVoxels)
        for (UnsignedInt IndexOfVoxelOfThisHalf = 0; IndexOfVoxelOfThisHalf < 2; IndexOfVoxelOfThisHalf++)
        {
            const UnsignedInt WayTheyMeet = HowTwoVoxelsMeet(VoxelsOfThisHalf[IndexOfVoxelOfThisHalf].X, VoxelsOfThisHalf[IndexOfVoxelOfThisHalf].Y, VoxelsOfThisHalf[IndexOfVoxelOfThisHalf].Z, VoxelOfTheNucleotideBefore.X, VoxelOfTheNucleotideBefore.Y, VoxelOfTheNucleotideBefore.Z);

            if (WayTheyMeet != 0 && (ClosestJoint == 0 || WayTheyMeet < ClosestJoint))
                ClosestJoint = WayTheyMeet;
        }

    return ClosestJoint;
}

// [V44 2027-01] A SQUARE OF FOUR FREE VOXELS FOR ONE WHOLE BASE PAIR.
//
// The square lies flat in one of the three planes of the space, and is two voxels by two. It is cut in half, and one half is given to each of the
// two nucleotides of the base pair. Whichever way it is cut, the two voxels of a half are joined by a wall, and the two halves are joined by a
// wall as well, which is what this fourth way asks for.
//
// The search starts at the place the curve asks for, in the middle between the two strands, and widens a voxel at a time. Among the squares whose
// four voxels are all free, the one chosen is the one whose halves meet the nucleotides of the base pair before them in the best way - by a wall
// or by an edge on both strands - and, where several are equally good, the one lying nearest to what the curve asked for. The search stops as soon
// as such a square is found; when the greatest distance is reached without one, the best that was seen is taken anyway, because no letter of the
// genome may be left out of the cell.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::FindASquareOfFourFreeVoxelsForOneBasePair(const Particle* const ParticleOfTheFirstStrandBefore, const Particle* const ParticleOfTheSecondStrandBefore, const UnsignedInt WantedPosXOfTheFirstStrand, const UnsignedInt WantedPosYOfTheFirstStrand, const UnsignedInt WantedPosZOfTheFirstStrand, const UnsignedInt WantedPosXOfTheSecondStrand, const UnsignedInt WantedPosYOfTheSecondStrand, const UnsignedInt WantedPosZOfTheSecondStrand, SquareOfFourVoxelsOfOneBasePair& SquareFound) const
{
    const SignedInt MiddlePosX = static_cast<SignedInt>((WantedPosXOfTheFirstStrand + WantedPosXOfTheSecondStrand) / 2);
    const SignedInt MiddlePosY = static_cast<SignedInt>((WantedPosYOfTheFirstStrand + WantedPosYOfTheSecondStrand) / 2);
    const SignedInt MiddlePosZ = static_cast<SignedInt>((WantedPosZOfTheFirstStrand + WantedPosZOfTheSecondStrand) / 2);

    bool ASquareWasFound = false;
    UnsignedInt BestQualityOfTheJoint = 0;
    double BestDistanceFromWhatTheCurveAsked = 0.0;
    UnsignedInt DistanceAtWhichTheSquareWasFound = 0;

    const SignedInt GreatestDistanceToLookThrough = static_cast<SignedInt>(CellEngineConfigDataObject.GreatestDistanceInVoxelsSearchedForTheSquareOfABasePair);

    // every square which begins at this corner is measured, and the best one seen so far is kept
    auto ExamineTheSquaresBeginningAtThisCorner = [&](const SignedInt OffsetX, const SignedInt OffsetY, const SignedInt OffsetZ, const SignedInt DistanceOfShell)
    {
        const SignedInt CornerPosX = MiddlePosX + OffsetX, CornerPosY = MiddlePosY + OffsetY, CornerPosZ = MiddlePosZ + OffsetZ;

        if (CornerPosX < 0 || CornerPosY < 0 || CornerPosZ < 0)
            return;

        // one look instead of four: if the corner itself is taken, no square which begins here can be free
        if (IsVoxelInsideSpaceAndFree(static_cast<UnsignedInt>(CornerPosX), static_cast<UnsignedInt>(CornerPosY), static_cast<UnsignedInt>(CornerPosZ)) == false)
            return;

        for (UnsignedInt PlaneTheSquareLiesIn = 0; PlaneTheSquareLiesIn < 3; PlaneTheSquareLiesIn++)
        {
            SignedInt FirstDirectionX = 0, FirstDirectionY = 0, FirstDirectionZ = 0;
            SignedInt SecondDirectionX = 0, SecondDirectionY = 0, SecondDirectionZ = 0;

            if (PlaneTheSquareLiesIn == 0)
                FirstDirectionX = 1, SecondDirectionY = 1;
            else
            if (PlaneTheSquareLiesIn == 1)
                FirstDirectionX = 1, SecondDirectionZ = 1;
            else
                FirstDirectionY = 1, SecondDirectionZ = 1;

            OneVoxelOfASquareOfABasePair FourVoxelsOfTheSquare[4];

            FourVoxelsOfTheSquare[0] = { static_cast<UnsignedInt>(CornerPosX), static_cast<UnsignedInt>(CornerPosY), static_cast<UnsignedInt>(CornerPosZ) };
            FourVoxelsOfTheSquare[1] = { static_cast<UnsignedInt>(CornerPosX + FirstDirectionX), static_cast<UnsignedInt>(CornerPosY + FirstDirectionY), static_cast<UnsignedInt>(CornerPosZ + FirstDirectionZ) };
            FourVoxelsOfTheSquare[2] = { static_cast<UnsignedInt>(CornerPosX + SecondDirectionX), static_cast<UnsignedInt>(CornerPosY + SecondDirectionY), static_cast<UnsignedInt>(CornerPosZ + SecondDirectionZ) };
            FourVoxelsOfTheSquare[3] = { static_cast<UnsignedInt>(CornerPosX + FirstDirectionX + SecondDirectionX), static_cast<UnsignedInt>(CornerPosY + FirstDirectionY + SecondDirectionY), static_cast<UnsignedInt>(CornerPosZ + FirstDirectionZ + SecondDirectionZ) };

            bool EveryVoxelOfTheSquareIsFree = true;

            for (UnsignedInt IndexOfVoxelOfTheSquare = 1; IndexOfVoxelOfTheSquare < 4; IndexOfVoxelOfTheSquare++)
                if (IsVoxelInsideSpaceAndFree(FourVoxelsOfTheSquare[IndexOfVoxelOfTheSquare].X, FourVoxelsOfTheSquare[IndexOfVoxelOfTheSquare].Y, FourVoxelsOfTheSquare[IndexOfVoxelOfTheSquare].Z) == false)
                {
                    EveryVoxelOfTheSquareIsFree = false;
                    break;
                }

            if (EveryVoxelOfTheSquareIsFree == false)
                continue;

            // the square can be cut in two ways, and either half can be given to either strand
            for (UnsignedInt WayOfCuttingTheSquare = 0; WayOfCuttingTheSquare < 2; WayOfCuttingTheSquare++)
            {
                OneVoxelOfASquareOfABasePair OneHalf[2], TheOtherHalf[2];

                if (WayOfCuttingTheSquare == 0)
                    OneHalf[0] = FourVoxelsOfTheSquare[0], OneHalf[1] = FourVoxelsOfTheSquare[2], TheOtherHalf[0] = FourVoxelsOfTheSquare[1], TheOtherHalf[1] = FourVoxelsOfTheSquare[3];
                else
                    OneHalf[0] = FourVoxelsOfTheSquare[0], OneHalf[1] = FourVoxelsOfTheSquare[1], TheOtherHalf[0] = FourVoxelsOfTheSquare[2], TheOtherHalf[1] = FourVoxelsOfTheSquare[3];

                for (UnsignedInt WhichHalfGoesToTheFirstStrand = 0; WhichHalfGoesToTheFirstStrand < 2; WhichHalfGoesToTheFirstStrand++)
                {
                    const OneVoxelOfASquareOfABasePair* const HalfOfTheFirstStrand = (WhichHalfGoesToTheFirstStrand == 0 ? OneHalf : TheOtherHalf);
                    const OneVoxelOfASquareOfABasePair* const HalfOfTheSecondStrand = (WhichHalfGoesToTheFirstStrand == 0 ? TheOtherHalf : OneHalf);

                    const UnsignedInt JointOfTheFirstStrand = HowAHalfOfASquareMeetsTheNucleotideBefore(ParticleOfTheFirstStrandBefore, HalfOfTheFirstStrand);
                    const UnsignedInt JointOfTheSecondStrand = HowAHalfOfASquareMeetsTheNucleotideBefore(ParticleOfTheSecondStrandBefore, HalfOfTheSecondStrand);

                    const bool TheFirstStrandMeetsByAWallOrAnEdge = (ParticleOfTheFirstStrandBefore == nullptr || JointOfTheFirstStrand == 1 || JointOfTheFirstStrand == 2);
                    const bool TheSecondStrandMeetsByAWallOrAnEdge = (ParticleOfTheSecondStrandBefore == nullptr || JointOfTheSecondStrand == 1 || JointOfTheSecondStrand == 2);
                    const bool TheFirstStrandMeetsAtLeastByACorner = (ParticleOfTheFirstStrandBefore == nullptr || JointOfTheFirstStrand != 0);
                    const bool TheSecondStrandMeetsAtLeastByACorner = (ParticleOfTheSecondStrandBefore == nullptr || JointOfTheSecondStrand != 0);

                    UnsignedInt QualityOfTheJoint = 0;

                    if (TheFirstStrandMeetsByAWallOrAnEdge == true && TheSecondStrandMeetsByAWallOrAnEdge == true)
                        QualityOfTheJoint = 3;
                    else
                    if (TheFirstStrandMeetsByAWallOrAnEdge == true || TheSecondStrandMeetsByAWallOrAnEdge == true)
                        QualityOfTheJoint = 2;
                    else
                    if (TheFirstStrandMeetsAtLeastByACorner == true && TheSecondStrandMeetsAtLeastByACorner == true)
                        QualityOfTheJoint = 1;

                    const double MiddleOfTheFirstHalfX = 0.5 * (static_cast<double>(HalfOfTheFirstStrand[0].X) + static_cast<double>(HalfOfTheFirstStrand[1].X));
                    const double MiddleOfTheFirstHalfY = 0.5 * (static_cast<double>(HalfOfTheFirstStrand[0].Y) + static_cast<double>(HalfOfTheFirstStrand[1].Y));
                    const double MiddleOfTheFirstHalfZ = 0.5 * (static_cast<double>(HalfOfTheFirstStrand[0].Z) + static_cast<double>(HalfOfTheFirstStrand[1].Z));
                    const double MiddleOfTheSecondHalfX = 0.5 * (static_cast<double>(HalfOfTheSecondStrand[0].X) + static_cast<double>(HalfOfTheSecondStrand[1].X));
                    const double MiddleOfTheSecondHalfY = 0.5 * (static_cast<double>(HalfOfTheSecondStrand[0].Y) + static_cast<double>(HalfOfTheSecondStrand[1].Y));
                    const double MiddleOfTheSecondHalfZ = 0.5 * (static_cast<double>(HalfOfTheSecondStrand[0].Z) + static_cast<double>(HalfOfTheSecondStrand[1].Z));

                    const double DistanceFromWhatTheCurveAsked = (MiddleOfTheFirstHalfX - static_cast<double>(WantedPosXOfTheFirstStrand)) * (MiddleOfTheFirstHalfX - static_cast<double>(WantedPosXOfTheFirstStrand)) + (MiddleOfTheFirstHalfY - static_cast<double>(WantedPosYOfTheFirstStrand)) * (MiddleOfTheFirstHalfY - static_cast<double>(WantedPosYOfTheFirstStrand)) + (MiddleOfTheFirstHalfZ - static_cast<double>(WantedPosZOfTheFirstStrand)) * (MiddleOfTheFirstHalfZ - static_cast<double>(WantedPosZOfTheFirstStrand)) + (MiddleOfTheSecondHalfX - static_cast<double>(WantedPosXOfTheSecondStrand)) * (MiddleOfTheSecondHalfX - static_cast<double>(WantedPosXOfTheSecondStrand)) + (MiddleOfTheSecondHalfY - static_cast<double>(WantedPosYOfTheSecondStrand)) * (MiddleOfTheSecondHalfY - static_cast<double>(WantedPosYOfTheSecondStrand)) + (MiddleOfTheSecondHalfZ - static_cast<double>(WantedPosZOfTheSecondStrand)) * (MiddleOfTheSecondHalfZ - static_cast<double>(WantedPosZOfTheSecondStrand));

                    if (ASquareWasFound == false || QualityOfTheJoint > BestQualityOfTheJoint || (QualityOfTheJoint == BestQualityOfTheJoint && DistanceFromWhatTheCurveAsked < BestDistanceFromWhatTheCurveAsked))
                    {
                        ASquareWasFound = true;
                        BestQualityOfTheJoint = QualityOfTheJoint;
                        BestDistanceFromWhatTheCurveAsked = DistanceFromWhatTheCurveAsked;
                        DistanceAtWhichTheSquareWasFound = static_cast<UnsignedInt>(DistanceOfShell);

                        SquareFound.VoxelsOfTheFirstStrand[0] = HalfOfTheFirstStrand[0];
                        SquareFound.VoxelsOfTheFirstStrand[1] = HalfOfTheFirstStrand[1];
                        SquareFound.VoxelsOfTheSecondStrand[0] = HalfOfTheSecondStrand[0];
                        SquareFound.VoxelsOfTheSecondStrand[1] = HalfOfTheSecondStrand[1];
                    }
                }
            }
        }
    };

    // ONLY THE SKIN OF EACH SHELL IS WALKED, AND NOT THE WHOLE CUBE INSIDE IT.
    //
    // The cell holds more than a million voxels of other particles, so a square is often not free where the curve asks for it and the search has
    // to widen. Walking the whole cube of a shell eight voxels wide means 4913 places, and all but its skin were looked at by the smaller shells
    // already. The skin alone is 386 of them. Measured on a real cell, the walk of the whole cube took longer than all the rest of the generation
    // of the cell put together, and the skin gives exactly the same answer.
    for (SignedInt DistanceOfShell = 0; DistanceOfShell <= GreatestDistanceToLookThrough; DistanceOfShell++)
    {
        for (SignedInt OffsetX = -DistanceOfShell; OffsetX <= DistanceOfShell; OffsetX++)
            for (SignedInt OffsetY = -DistanceOfShell; OffsetY <= DistanceOfShell; OffsetY++)
                if (std::abs(OffsetX) == DistanceOfShell || std::abs(OffsetY) == DistanceOfShell)
                    for (SignedInt OffsetZ = -DistanceOfShell; OffsetZ <= DistanceOfShell; OffsetZ++)
                        ExamineTheSquaresBeginningAtThisCorner(OffsetX, OffsetY, OffsetZ, DistanceOfShell);
                else
                {
                    ExamineTheSquaresBeginningAtThisCorner(OffsetX, OffsetY, -DistanceOfShell, DistanceOfShell);

                    if (DistanceOfShell > 0)
                        ExamineTheSquaresBeginningAtThisCorner(OffsetX, OffsetY, DistanceOfShell, DistanceOfShell);
                }

        if (ASquareWasFound == true && (BestQualityOfTheJoint == 3 || (BestQualityOfTheJoint >= 1 && CellEngineConfigDataObject.AllowTheSquaresOfTwoBasePairsToMeetOnlyByACorner == true)))
            break;
    }

    if (ASquareWasFound == true)
    {
        GreatestDistanceEverNeededToFindASquare = std::max(GreatestDistanceEverNeededToFindASquare, DistanceAtWhichTheSquareWasFound);

        if (BestQualityOfTheJoint == 3)
            NumberOfSquaresMeetingTheOneBeforeByAWallOrAnEdgeOnBothStrands++;
        else
        if (BestQualityOfTheJoint == 2)
            NumberOfSquaresMeetingTheOneBeforeByAWallOrAnEdgeOnOneStrandOnly++;
        else
        if (BestQualityOfTheJoint == 1)
            NumberOfSquaresMeetingTheOneBeforeOnlyByACorner++;
        else
            NumberOfSquaresNotMeetingTheOneBeforeAtAll++;
    }

    return ASquareWasFound;
}

// [V44 2027-01] Both nucleotides of one base pair are placed together, as the two halves of one square of four voxels.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::DrawOneBasePairAsASquareOfFourVoxels(Particle*& ParticlePreviousOfTheFirstStrand, Particle*& ParticlePreviousOfTheSecondStrand, const NucleotideOfChromosomePosition& PositionOfTheFirstStrand, const NucleotideOfChromosomePosition& PositionOfTheSecondStrand, const char LetterOfTheFirstStrand, const char LetterOfTheSecondStrand, const UnsignedInt IndexOfBasePair, const double NanometresPerVoxel, const double CentreOfSpaceInVoxels, UnsignedInt& NumberOfNucleotidesMovedToFreeVoxel, UnsignedInt& NumberOfNucleotidesNotPlaced)
{
    UnsignedInt WantedPosXOfTheFirstStrand, WantedPosYOfTheFirstStrand, WantedPosZOfTheFirstStrand;
    UnsignedInt WantedPosXOfTheSecondStrand, WantedPosYOfTheSecondStrand, WantedPosZOfTheSecondStrand;

    GetVoxelPositionOfNucleotide(PositionOfTheFirstStrand, NanometresPerVoxel, CentreOfSpaceInVoxels, WantedPosXOfTheFirstStrand, WantedPosYOfTheFirstStrand, WantedPosZOfTheFirstStrand);
    GetVoxelPositionOfNucleotide(PositionOfTheSecondStrand, NanometresPerVoxel, CentreOfSpaceInVoxels, WantedPosXOfTheSecondStrand, WantedPosYOfTheSecondStrand, WantedPosZOfTheSecondStrand);

    SquareOfFourVoxelsOfOneBasePair SquareForThisBasePair;

    if (FindASquareOfFourFreeVoxelsForOneBasePair(ParticlePreviousOfTheFirstStrand, ParticlePreviousOfTheSecondStrand, WantedPosXOfTheFirstStrand, WantedPosYOfTheFirstStrand, WantedPosZOfTheFirstStrand, WantedPosXOfTheSecondStrand, WantedPosYOfTheSecondStrand, WantedPosZOfTheSecondStrand, SquareForThisBasePair) == false)
    {
        NumberOfBasePairsForWhichNoSquareCouldBeFound++;

        // [V44 2027-01] No square of four free voxels anywhere near: the two nucleotides are placed the ordinary way instead, each on its own,
        // so that no letter of the genome is left out of the cell. Such a base pair is not a square, and it is counted above so that the log says
        // how many there were.
        Particle* const ParticleOfTheFirstStrandPlacedTheOrdinaryWay = DrawOneNucleotideOfStrandIntoVoxelSpace(ParticlePreviousOfTheFirstStrand, PositionOfTheFirstStrand, LetterOfTheFirstStrand, 0, IndexOfBasePair, NanometresPerVoxel, CentreOfSpaceInVoxels, NumberOfNucleotidesMovedToFreeVoxel, NumberOfNucleotidesNotPlaced);
        Particle* const ParticleOfTheSecondStrandPlacedTheOrdinaryWay = DrawOneNucleotideOfStrandIntoVoxelSpace(ParticlePreviousOfTheSecondStrand, PositionOfTheSecondStrand, LetterOfTheSecondStrand, 1, IndexOfBasePair, NanometresPerVoxel, CentreOfSpaceInVoxels, NumberOfNucleotidesMovedToFreeVoxel, NumberOfNucleotidesNotPlaced);

        if (ParticleOfTheFirstStrandPlacedTheOrdinaryWay == ParticlePreviousOfTheFirstStrand || ParticleOfTheSecondStrandPlacedTheOrdinaryWay == ParticlePreviousOfTheSecondStrand)
            return false;

        PairedNucleotide<Particle>::LinkPairedNucleotides(ParticleOfTheFirstStrandPlacedTheOrdinaryWay, ParticleOfTheSecondStrandPlacedTheOrdinaryWay);

        ParticlePreviousOfTheFirstStrand = ParticleOfTheFirstStrandPlacedTheOrdinaryWay;
        ParticlePreviousOfTheSecondStrand = ParticleOfTheSecondStrandPlacedTheOrdinaryWay;

        return true;
    }

    if (SquareForThisBasePair.VoxelsOfTheFirstStrand[0].X != WantedPosXOfTheFirstStrand || SquareForThisBasePair.VoxelsOfTheFirstStrand[0].Y != WantedPosYOfTheFirstStrand || SquareForThisBasePair.VoxelsOfTheFirstStrand[0].Z != WantedPosZOfTheFirstStrand)
        NumberOfNucleotidesMovedToFreeVoxel++;

    if (SquareForThisBasePair.VoxelsOfTheSecondStrand[0].X != WantedPosXOfTheSecondStrand || SquareForThisBasePair.VoxelsOfTheSecondStrand[0].Y != WantedPosYOfTheSecondStrand || SquareForThisBasePair.VoxelsOfTheSecondStrand[0].Z != WantedPosZOfTheSecondStrand)
        NumberOfNucleotidesMovedToFreeVoxel++;

    Particle* const ParticleOfTheFirstStrand = GenerateNucleotideParticle(ParticlePreviousOfTheFirstStrand, CellEngineConfigDataObject.DNAIdentifier, CellEngineUseful::GetChainIdFromLetterForDNAorRNA(LetterOfTheFirstStrand), 0, IndexOfBasePair, SquareForThisBasePair.VoxelsOfTheFirstStrand[0].X, SquareForThisBasePair.VoxelsOfTheFirstStrand[0].Y, SquareForThisBasePair.VoxelsOfTheFirstStrand[0].Z, 1, 1, 1, true, Genomes[0], CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor()), ParticlePreviousOfTheFirstStrand != nullptr);
    Particle* const ParticleOfTheSecondStrand = GenerateNucleotideParticle(ParticlePreviousOfTheSecondStrand, CellEngineConfigDataObject.DNAIdentifier, CellEngineUseful::GetChainIdFromLetterForDNAorRNA(LetterOfTheSecondStrand), 1, IndexOfBasePair, SquareForThisBasePair.VoxelsOfTheSecondStrand[0].X, SquareForThisBasePair.VoxelsOfTheSecondStrand[0].Y, SquareForThisBasePair.VoxelsOfTheSecondStrand[0].Z, 1, 1, 1, true, Genomes[1], CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor()), ParticlePreviousOfTheSecondStrand != nullptr);

    if (ParticleOfTheFirstStrand == nullptr || ParticleOfTheSecondStrand == nullptr)
    {
        NumberOfBasePairsForWhichNoSquareCouldBeFound++;
        NumberOfNucleotidesNotPlaced += 2;

        return false;
    }

    // the second voxel of each nucleotide is ADDED to it, exactly as the third way of joining does it
    SetValueToSpaceVoxelWithFillingListOfVoxelsOfParticle(&ParticleOfTheFirstStrand->ListOfVoxels, ParticleOfTheFirstStrand->ParticleUniqueId, SquareForThisBasePair.VoxelsOfTheFirstStrand[1].X, SquareForThisBasePair.VoxelsOfTheFirstStrand[1].Y, SquareForThisBasePair.VoxelsOfTheFirstStrand[1].Z);
    SetValueToSpaceVoxelWithFillingListOfVoxelsOfParticle(&ParticleOfTheSecondStrand->ListOfVoxels, ParticleOfTheSecondStrand->ParticleUniqueId, SquareForThisBasePair.VoxelsOfTheSecondStrand[1].X, SquareForThisBasePair.VoxelsOfTheSecondStrand[1].Y, SquareForThisBasePair.VoxelsOfTheSecondStrand[1].Z);

    CellEngineBasicParticlesOperations::GetMinMaxCoordinatesForParticle<UnsignedInt, vector3_16>(*ParticleOfTheFirstStrand, &Particle::ListOfVoxels, &ParticleKind::ListOfVoxels, true);
    CellEngineBasicParticlesOperations::GetMinMaxCoordinatesForParticle<UnsignedInt, vector3_16>(*ParticleOfTheSecondStrand, &Particle::ListOfVoxels, &ParticleKind::ListOfVoxels, true);

    NumberOfNucleotidesWhichTookASecondVoxel += 2;
    NumberOfBasePairsPlacedAsASquare++;

    PairedNucleotide<Particle>::LinkPairedNucleotides(ParticleOfTheFirstStrand, ParticleOfTheSecondStrand);

    ParticlePreviousOfTheFirstStrand = ParticleOfTheFirstStrand;
    ParticlePreviousOfTheSecondStrand = ParticleOfTheSecondStrand;

    return true;
}

Particle* CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::DrawOneNucleotideOfStrandIntoVoxelSpace(Particle* ParticlePrevious, const NucleotideOfChromosomePosition& PositionOfNucleotide, const char LetterOfNucleotide, const UnsignedInt GenomeThread, const UnsignedInt GenomeIndex, const double NanometresPerVoxel, const double CentreOfSpaceInVoxels, UnsignedInt& NumberOfNucleotidesMovedToFreeVoxel, UnsignedInt& NumberOfNucleotidesNotPlaced)
{
    UnsignedInt PosX, PosY, PosZ;

    GetVoxelPositionOfNucleotide(PositionOfNucleotide, NanometresPerVoxel, CentreOfSpaceInVoxels, PosX, PosY, PosZ);

    const UnsignedInt PosXWanted = PosX, PosYWanted = PosY, PosZWanted = PosZ;

    // [V37 2027-01] Does the place the curve asks for already touch the nucleotide before this one? If it does not, the chain would be left
    // with a hole even though that place is free, so a voxel touching the neighbour is taken instead - the one nearest to what the curve asked.
    bool AVoxelForThisNucleotideWasFound = false;

    // [V38 2027-01] the dragging belongs to the FIRST way only - the other two keep the place the curve asks for and bridge instead
    if (CellEngineConfigDataObject.EveryNucleotideMustTouchTheOneBeforeIt == true && CellEngineConfigDataObject.TypeOfPlacingNucleotidesInVoxelSpace == CellEngineConfigData::TypesOfPlacingNucleotidesInVoxelSpace::OneVoxelForEachNucleotide && ParticlePrevious != nullptr && ParticlePrevious->ListOfVoxels.empty() == false)
    {
        const auto& VoxelOfTheNucleotideBefore = ParticlePrevious->ListOfVoxels[0];

        const bool ThePlaceTheCurveAsksForAlreadyTouchesTheNeighbour = std::max({ std::abs(static_cast<SignedInt>(PosX) - static_cast<SignedInt>(VoxelOfTheNucleotideBefore.X)), std::abs(static_cast<SignedInt>(PosY) - static_cast<SignedInt>(VoxelOfTheNucleotideBefore.Y)), std::abs(static_cast<SignedInt>(PosZ) - static_cast<SignedInt>(VoxelOfTheNucleotideBefore.Z)) }) <= 1;

        if (ThePlaceTheCurveAsksForAlreadyTouchesTheNeighbour == false)
        {
            NumberOfTimesThePlaceOfTheCurveDidNotTouchTheNeighbour++;

            AVoxelForThisNucleotideWasFound = FindFreeVoxelTouchingTheNucleotideBefore(ParticlePrevious, PosX, PosY, PosZ);

            if (AVoxelForThisNucleotideWasFound == true)
                NumberOfTimesAVoxelTouchingTheNeighbourWasFound++;
            else
                NumberOfTimesEveryVoxelTouchingTheNeighbourWasTaken++;
        }
    }

    // [V35 2027-01] the wanted voxel first, then a voxel TOUCHING the nucleotide before so that the chain keeps no holes, then the old search
    if (AVoxelForThisNucleotideWasFound == false)
        AVoxelForThisNucleotideWasFound = IsVoxelInsideSpaceAndFree(PosX, PosY, PosZ);

    if (AVoxelForThisNucleotideWasFound == false && CellEngineConfigDataObject.KeepTheChainOfNucleotidesTouchingWhenTheWantedVoxelIsTaken == true)
        AVoxelForThisNucleotideWasFound = FindFreeVoxelTouchingTheNucleotideBefore(ParticlePrevious, PosX, PosY, PosZ);

    if (AVoxelForThisNucleotideWasFound == false)
        AVoxelForThisNucleotideWasFound = FindFreeVoxelNearPositionOfNucleotide(PosX, PosY, PosZ);

    // [V35 2027-01] nothing free within the ordinary distance: go on widening until a voxel is found, so that no letter of the genome is lost
    if (AVoxelForThisNucleotideWasFound == false && CellEngineConfigDataObject.EveryNucleotideOfTheChromosomeMustBePlaced == true)
        AVoxelForThisNucleotideWasFound = FindFreeVoxelHoweverFarItHasToLook(PosX, PosY, PosZ);

    if (AVoxelForThisNucleotideWasFound == false)
    {
        NumberOfNucleotidesNotPlaced++;

        // [AD 3 2026-12 DIAGNOSTIC - TO BE REMOVED] which particle is sitting in the voxel this nucleotide wanted
        if (PosX < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension && PosY < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension && PosZ < CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension)
        {
            const auto UniqueIdOfParticleInTheWantedVoxel = GetSpaceVoxel(PosX, PosY, PosZ);

            if (UniqueIdOfParticleInTheWantedVoxel == GetZeroSimulationSpaceVoxel())
                NumberOfTimesTheWantedVoxelWasFreeButTheSearchStillFailed++;
            else
                try
                {
                    const Particle& ParticleWhichBlocked = GetParticleFromUniqueId(UniqueIdOfParticleInTheWantedVoxel);

                    WhichKindsOfParticlesBlockedTheNucleotides[ParticleWhichBlocked.ParticleKindId]++;

                    if (ParticleWhichBlocked.ListOfVoxels.empty() == false)
                    {
                        UnsignedInt MinX = ParticleWhichBlocked.ListOfVoxels[0].X, MaxX = MinX, MinY = ParticleWhichBlocked.ListOfVoxels[0].Y, MaxY = MinY, MinZ = ParticleWhichBlocked.ListOfVoxels[0].Z, MaxZ = MinZ;

                        for (const auto& VoxelOfParticle : ParticleWhichBlocked.ListOfVoxels)
                        {
                            MinX = std::min<UnsignedInt>(MinX, VoxelOfParticle.X), MaxX = std::max<UnsignedInt>(MaxX, VoxelOfParticle.X);
                            MinY = std::min<UnsignedInt>(MinY, VoxelOfParticle.Y), MaxY = std::max<UnsignedInt>(MaxY, VoxelOfParticle.Y);
                            MinZ = std::min<UnsignedInt>(MinZ, VoxelOfParticle.Z), MaxZ = std::max<UnsignedInt>(MaxZ, VoxelOfParticle.Z);
                        }

                        const double DifferenceX = static_cast<double>(PosX) - 0.5 * static_cast<double>(MinX + MaxX);
                        const double DifferenceY = static_cast<double>(PosY) - 0.5 * static_cast<double>(MinY + MaxY);
                        const double DifferenceZ = static_cast<double>(PosZ) - 0.5 * static_cast<double>(MinZ + MaxZ);

                        HowDeepInsideTheBlockingParticleTheNucleotideWas[static_cast<UnsignedInt>(std::sqrt(DifferenceX * DifferenceX + DifferenceY * DifferenceY + DifferenceZ * DifferenceZ))]++;
                        GreatestHalfOfTheBoxOfABlockingParticle = std::max(GreatestHalfOfTheBoxOfABlockingParticle, 0.5 * static_cast<double>(std::max({ MaxX - MinX, MaxY - MinY, MaxZ - MinZ }) + 1));
                    }
                }
                catch (...)
                {
                    WhichKindsOfParticlesBlockedTheNucleotides[0]++;
                }
        }
        else
            NumberOfNucleotidesWantingAVoxelOutsideTheSpace++;

        return ParticlePrevious;
    }

    if (PosX != PosXWanted || PosY != PosYWanted || PosZ != PosZWanted)
        NumberOfNucleotidesMovedToFreeVoxel++;

    Particle* const ParticleOfThisNucleotide = GenerateNucleotideParticle(ParticlePrevious, CellEngineConfigDataObject.DNAIdentifier, CellEngineUseful::GetChainIdFromLetterForDNAorRNA(LetterOfNucleotide), GenomeThread, GenomeIndex, PosX, PosY, PosZ, 1, 1, 1, true, Genomes[GenomeThread], CellEngineUseful::GetVector3FormVMathVec3ForColor(CellEngineColorsObject.GetRandomColor()), ParticlePrevious != nullptr);

    // [V38 2027-01] THE SECOND VOXEL - always for the third way, and only where the chain would otherwise break for the second way
    if (CellEngineConfigDataObject.TypeOfPlacingNucleotidesInVoxelSpace != CellEngineConfigData::TypesOfPlacingNucleotidesInVoxelSpace::OneVoxelForEachNucleotide && ParticleOfThisNucleotide != nullptr && ParticlePrevious != nullptr && ParticlePrevious->ListOfVoxels.empty() == false)
    {
        const auto& VoxelOfTheNucleotideBefore = ParticlePrevious->ListOfVoxels[0];

        const bool ThisNucleotideAlreadyTouchesItsNeighbour = std::max({ std::abs(static_cast<SignedInt>(PosX) - static_cast<SignedInt>(VoxelOfTheNucleotideBefore.X)), std::abs(static_cast<SignedInt>(PosY) - static_cast<SignedInt>(VoxelOfTheNucleotideBefore.Y)), std::abs(static_cast<SignedInt>(PosZ) - static_cast<SignedInt>(VoxelOfTheNucleotideBefore.Z)) }) <= 1;

        const bool ASecondVoxelIsWanted = CellEngineConfigDataObject.TypeOfPlacingNucleotidesInVoxelSpace == CellEngineConfigData::TypesOfPlacingNucleotidesInVoxelSpace::AlwaysTwoVoxelsForEachNucleotide || ThisNucleotideAlreadyTouchesItsNeighbour == false;

        if (ASecondVoxelIsWanted == true)
        {
            UnsignedInt SecondPosX = 0, SecondPosY = 0, SecondPosZ = 0;

            if (FindTheSecondVoxelOfNucleotideTowardsItsNeighbour(ParticlePrevious, PosX, PosY, PosZ, SecondPosX, SecondPosY, SecondPosZ) == true)
            {
                // the voxel is ADDED to the nucleotide. GenerateParticleVoxelsWhenSelectedSpaceIsFree must not be used for this, because it
                // ASSIGNS the list of voxels of the particle instead of adding to it, so the first voxel would be thrown away and the nucleotide
                // would still hold only one - which is exactly what the first measurement of this change showed.
                SetValueToSpaceVoxelWithFillingListOfVoxelsOfParticle(&ParticleOfThisNucleotide->ListOfVoxels, ParticleOfThisNucleotide->ParticleUniqueId, SecondPosX, SecondPosY, SecondPosZ);

                CellEngineBasicParticlesOperations::GetMinMaxCoordinatesForParticle<UnsignedInt, vector3_16>(*ParticleOfThisNucleotide, &Particle::ListOfVoxels, &ParticleKind::ListOfVoxels, true);

                NumberOfNucleotidesWhichTookASecondVoxel++;
            }
            else
                NumberOfNucleotidesWhichCouldNotTakeASecondVoxel++;
        }
    }

    return ParticleOfThisNucleotide;
}

// the chromosome is circular, so the last nucleotide of each strand is the neighbour of the first one
void CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::CloseBothStrandsOfChromosomeIntoCircles()
{
    for (UnsignedInt IndexOfStrand = 0; IndexOfStrand < 2; IndexOfStrand++)
    {
        if (Genomes[IndexOfStrand].size() < 3)
            continue;

        Particle& ParticleOfFirst = GetParticleFromUniqueId(Genomes[IndexOfStrand].front());
        Particle& ParticleOfLast = GetParticleFromUniqueId(Genomes[IndexOfStrand].back());

        ParticleOfLast.Next = &ParticleOfFirst;
        ParticleOfFirst.Prev = &ParticleOfLast;
    }
}

char CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetLetterOfGenomeForNucleotide(const UnsignedInt IndexOfBasePair) const
{
    if (GenomesLines.empty() == true || GenomesLines[0].empty() == true)
        return 'A';

    return GenomesLines[0][IndexOfBasePair % GenomesLines[0].size()];
}

UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::DrawNucleotidesOfBothStrandsIntoVoxelSpace(const vector<NucleotideOfChromosomePosition>& NucleotidesOfFirstStrand, const vector<NucleotideOfChromosomePosition>& NucleotidesOfSecondStrand)
{
    UnsignedInt NumberOfNucleotidesDrawn = 0;

    try
    {
        const double NanometresPerVoxel = CellEngineChromosomeChainGenerator::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
        const double CentreOfSpaceInVoxels = 0.5 * static_cast<double>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

        Genomes[0].reserve(NucleotidesOfFirstStrand.size());
        Genomes[1].reserve(NucleotidesOfSecondStrand.size());

        Particle* ParticlePreviousOfFirstStrand = nullptr;
        Particle* ParticlePreviousOfSecondStrand = nullptr;

        UnsignedInt NumberOfNucleotidesMovedToFreeVoxel = 0;
        UnsignedInt NumberOfNucleotidesNotPlaced = 0;

        // [V44 2027-01] the fourth way of joining places the two nucleotides of a base pair TOGETHER, as the two halves of one square of four
        // voxels, and not one strand after the other, because where one half of the square goes decides where the other half can go
        const bool TheWholeBasePairIsOneSquareOfFourVoxels = CellEngineConfigDataObject.TypeOfPlacingNucleotidesInVoxelSpace == CellEngineConfigData::TypesOfPlacingNucleotidesInVoxelSpace::AlwaysTwoVoxelsForEachNucleotide && CellEngineConfigDataObject.TypeOfJoiningTheTwoVoxelsOfOneNucleotide == CellEngineConfigData::TypesOfJoiningTheTwoVoxelsOfOneNucleotide::ASquareOfFourVoxelsForTheWholeBasePair;

        for (UnsignedInt IndexOfBasePair = 0; IndexOfBasePair < NucleotidesOfFirstStrand.size(); IndexOfBasePair++)
        {
            const char LetterOfFirstStrand = GetLetterOfGenomeForNucleotide(IndexOfBasePair);
            const char LetterOfSecondStrand = CellEngineUseful::GetLetterFromChainIdForDNAorRNA(CellEngineUseful::GetPairedChainIdForDNAorRNA(CellEngineUseful::GetChainIdFromLetterForDNAorRNA(LetterOfFirstStrand)));

            if (TheWholeBasePairIsOneSquareOfFourVoxels == true)
            {
                if (DrawOneBasePairAsASquareOfFourVoxels(ParticlePreviousOfFirstStrand, ParticlePreviousOfSecondStrand, NucleotidesOfFirstStrand[IndexOfBasePair], NucleotidesOfSecondStrand[IndexOfBasePair], LetterOfFirstStrand, LetterOfSecondStrand, IndexOfBasePair, NanometresPerVoxel, CentreOfSpaceInVoxels, NumberOfNucleotidesMovedToFreeVoxel, NumberOfNucleotidesNotPlaced) == true)
                    NumberOfNucleotidesDrawn += 2;

                continue;
            }

            // GenomeIndex is the POSITION IN THE GENOME in base pairs, and not the index in Genomes[], because a nucleotide whose voxel
            // lies inside a ribosome is not placed at all. Numbering by the index in Genomes[] would then shift every nucleotide after the
            // gap by one, and a promoter read from OPERONS_SYN3A.DAT would no longer point at the base pair it names.
            Particle* const ParticleOfFirstStrand = DrawOneNucleotideOfStrandIntoVoxelSpace(ParticlePreviousOfFirstStrand, NucleotidesOfFirstStrand[IndexOfBasePair], LetterOfFirstStrand, 0, IndexOfBasePair, NanometresPerVoxel, CentreOfSpaceInVoxels, NumberOfNucleotidesMovedToFreeVoxel, NumberOfNucleotidesNotPlaced);
            Particle* const ParticleOfSecondStrand = DrawOneNucleotideOfStrandIntoVoxelSpace(ParticlePreviousOfSecondStrand, NucleotidesOfSecondStrand[IndexOfBasePair], LetterOfSecondStrand, 1, IndexOfBasePair, NanometresPerVoxel, CentreOfSpaceInVoxels, NumberOfNucleotidesMovedToFreeVoxel, NumberOfNucleotidesNotPlaced);

            // the two nucleotides of one base pair know each other, which is what a special reaction at a promoter walks across
            if (ParticleOfFirstStrand != ParticlePreviousOfFirstStrand && ParticleOfSecondStrand != ParticlePreviousOfSecondStrand)
            {
                PairedNucleotide<Particle>::LinkPairedNucleotides(ParticleOfFirstStrand, ParticleOfSecondStrand);

                NumberOfNucleotidesDrawn += 2;
            }

            ParticlePreviousOfFirstStrand = ParticleOfFirstStrand;
            ParticlePreviousOfSecondStrand = ParticleOfSecondStrand;
        }

        CloseBothStrandsOfChromosomeIntoCircles();

        StatisticsOfLastGeneratedNucleotides.NumberOfNucleotidesMovedToFreeVoxel = NumberOfNucleotidesMovedToFreeVoxel;
        StatisticsOfLastGeneratedNucleotides.NumberOfNucleotidesNotPlaced = NumberOfNucleotidesNotPlaced;
    }
    CATCH("drawing nucleotides of both strands into voxel space")

    return NumberOfNucleotidesDrawn;
}

// [V34 2027-01] Particles is the container of SECTORS, so Particles.size() is the number of sectors in X and NOT the number of particles. The
// count before the generation and the count after it both used it, so the difference was always zero and the log said "particles added = 0"
// while more than a million nucleotides had in fact been added. This counts the particles themselves, in every sector. Only the log used those
// numbers, so nothing in the simulation was ever wrong because of it.
UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetNumberOfParticlesInEverySector() const
{
    UnsignedInt NumberOfParticlesInEverySector = 0;

    for (const auto& ParticlesInSectorsXPos : Particles)
        for (const auto& ParticlesInSectorsYPos : ParticlesInSectorsXPos)
            for (const auto& ParticlesInSectorsZPos : ParticlesInSectorsYPos)
                NumberOfParticlesInEverySector += ParticlesInSectorsZPos.Particles.size();

    return NumberOfParticlesInEverySector;
}

void CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::LogStatisticsOfGenerationOfNucleotides(const UnsignedInt NumberOfNucleotidesDrawn, const UnsignedInt NumberOfParticlesBeforeGeneration) const
{
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: base pairs = " << StatisticsOfLastGeneratedNucleotides.NumberOfBasePairsGenerated << ", nucleotides drawn = " << NumberOfNucleotidesDrawn << ", particles added = " << GetNumberOfParticlesInEverySector() - NumberOfParticlesBeforeGeneration));
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: axis = " << StatisticsOfLastGeneratedNucleotides.LengthOfAxisInNm << " nm, distance between neighbour nucleotides = " << StatisticsOfLastGeneratedNucleotides.MeanDistanceBetweenNeighbourNucleotidesInNm << " nm, between strands = " << StatisticsOfLastGeneratedNucleotides.MinimalDistanceBetweenNucleotidesOfBothStrandsInNm << " nm"));
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: nucleotides which took a SECOND voxel = " << NumberOfNucleotidesWhichTookASecondVoxel << ", which wanted one and could NOT take it = " << NumberOfNucleotidesWhichCouldNotTakeASecondVoxel));
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: the place the curve asked for did not touch the neighbour = " << NumberOfTimesThePlaceOfTheCurveDidNotTouchTheNeighbour << ", of those a touching voxel WAS found = " << NumberOfTimesAVoxelTouchingTheNeighbourWasFound << ", every touching voxel was TAKEN = " << NumberOfTimesEveryVoxelTouchingTheNeighbourWasTaken));
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: needed a search wider than the ordinary one = " << NumberOfNucleotidesWhichNeededTheLongSearch << ", the widest search ever needed = " << GreatestDistanceEverNeededToPlaceANucleotide << " voxels"));
    LoggersManagerObject.Log(STREAM("CHROMOSOME AS NUCLEOTIDES: moved to a free voxel = " << StatisticsOfLastGeneratedNucleotides.NumberOfNucleotidesMovedToFreeVoxel << ", not placed = " << StatisticsOfLastGeneratedNucleotides.NumberOfNucleotidesNotPlaced << ", angle of closure of frame = " << StatisticsOfLastGeneratedNucleotides.AngleOfClosureOfFrameInDegrees << " deg, time = " << StatisticsOfLastGeneratedNucleotides.TimeOfGenerationInSeconds << " s"));

    // [V44 2027-01] only the fourth way of joining fills these in
    if (NumberOfBasePairsPlacedAsASquare > 0 || NumberOfBasePairsForWhichNoSquareCouldBeFound > 0)
    {
        LoggersManagerObject.Log(STREAM("CHROMOSOME AS SQUARES OF FOUR VOXELS: base pairs placed as a square = " << NumberOfBasePairsPlacedAsASquare << ", base pairs for which no square of four free voxels could be found = " << NumberOfBasePairsForWhichNoSquareCouldBeFound));
        LoggersManagerObject.Log(STREAM("CHROMOSOME AS SQUARES OF FOUR VOXELS: meeting the square before by a wall or an edge on BOTH strands = " << NumberOfSquaresMeetingTheOneBeforeByAWallOrAnEdgeOnBothStrands << ", on ONE strand only = " << NumberOfSquaresMeetingTheOneBeforeByAWallOrAnEdgeOnOneStrandOnly << ", only by a CORNER = " << NumberOfSquaresMeetingTheOneBeforeOnlyByACorner << ", not meeting it AT ALL = " << NumberOfSquaresNotMeetingTheOneBeforeAtAll));
        LoggersManagerObject.Log(STREAM("CHROMOSOME AS SQUARES OF FOUR VOXELS: the furthest a square was ever looked for = " << GreatestDistanceEverNeededToFindASquare << " voxels"));
    }
}

bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GenerateChromosomeOfWholeCellAsNucleotides(const UnsignedInt NumberOfBasePairsOfGenome, const bool TakeRibosomesAsObstacles, const std::uint64_t Seed)
{
    bool ChromosomeWasGenerated = false;

    try
    {
        EraseAllDNAParticles();

        const UnsignedInt NumberOfParticlesBeforeGeneration = GetNumberOfParticlesInEverySector();
        const UnsignedInt NumberOfBasePairsOfGenomeUsed = GetNumberOfBasePairsOfGenomeToGenerate(NumberOfBasePairsOfGenome);

        ChromosomeChainParameters ParametersOfChain = CellEngineChromosomeChainGenerator::GetParametersForVoxelSpaceOfSize(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, NumberOfBasePairsOfGenomeUsed);
        ParametersOfChain.Seed = Seed;

        // [AD 3 2026-12] WAY B: the folding is told to keep away from the chain it has already laid, by a distance given in VOXELS in the
        // configuration and turned into nanometres here, where the size of a voxel is known. The purpose is that the two helices wound around
        // two pieces of the axis can never want the same voxel, so that no nucleotide has to be moved and none is left out.
        // [AD 3 2026-12] how far the axis keeps from the surface of a particle already standing in the space. It has to be at least the radius of
        // the helix wound around the axis, or a nucleotide of that helix lands inside the particle and is left out of the genome.
        if (CellEngineConfigDataObject.MarginOfAvoidanceOfObstaclesByChromosomeInNm > 0.0)
            ParametersOfChain.MarginOfAvoidanceOfObstaclesInNm = CellEngineConfigDataObject.MarginOfAvoidanceOfObstaclesByChromosomeInNm;

        if (CellEngineConfigDataObject.FoldingOfChromosomeKeepsAwayFromTheChainAlreadyLaid == true)
            ParametersOfChain.ExtraClearanceFromTheChainInNm = static_cast<double>(CellEngineConfigDataObject.DistanceInVoxelsKeptByFoldingFromTheChainAlreadyLaid) * CellEngineParticlesPhysicalSizesInVoxelSpace::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

        const vector<ChromosomeObstacleSphere> Obstacles = (TakeRibosomesAsObstacles == true ? GetObstaclesForChromosomeFromParticlesAlreadyPlaced() : vector<ChromosomeObstacleSphere>());

        LoggersManagerObject.Log(STREAM("GENERATION OF CHROMOSOME AS NUCLEOTIDES: genome = " << NumberOfBasePairsOfGenomeUsed << " bp, obstacles = " << Obstacles.size() << ", voxel = " << CellEngineChromosomeChainGenerator::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension) << " nm, arc per nucleotide = " << CellEngineChromosomeDoubleHelixGenerator::GetArcPerNucleotideInNm(DoubleHelixParameters{}) << " nm"));

        CellEngineChromosomeChainGenerator ChainGeneratorObject;

        if (ChainGeneratorObject.GenerateCircularChromosome(ParametersOfChain, Obstacles) == false)
            return false;

        StatisticsOfLastGeneratedChromosome = ChainGeneratorObject.GetStatistics();

        DoubleHelixParameters ParametersOfHelix;
        ParametersOfHelix.NumberOfBasePairsOfGenome = NumberOfBasePairsOfGenomeUsed;
        // [V35 2027-01] a narrower spiral, so that two nucleotides which follow one another can land in voxels which touch
        ParametersOfHelix.RadiusOfBackboneInNm = CellEngineConfigDataObject.RadiusOfBackboneOfDoubleHelixInNm;

        CellEngineChromosomeDoubleHelixGenerator HelixGeneratorObject;

        // [AD 3 2026-12] the axis is pushed out of everything which already stands in the space, by the radius of the helix wound around it plus
        // one voxel, so that not one nucleotide of either strand can land inside such a particle and be left out of the genome
        const double MarginOfPushingOutOfObstaclesInNm = CellEngineConfigDataObject.PushTheAxisOfChromosomeOutOfParticlesAlreadyPlaced == true ? ParametersOfHelix.RadiusOfBackboneInNm + CellEngineChromosomeChainGenerator::GetNanometresPerVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension) : 0.0;

        ChromosomeWasGenerated = HelixGeneratorObject.GenerateNucleotidesOfBothStrands(ChainGeneratorObject.GetBeads(), ParametersOfHelix, Obstacles, MarginOfPushingOutOfObstaclesInNm);

        StatisticsOfLastGeneratedNucleotides = HelixGeneratorObject.GetStatistics();

        const UnsignedInt NumberOfNucleotidesDrawn = DrawNucleotidesOfBothStrandsIntoVoxelSpace(HelixGeneratorObject.GetNucleotidesOfFirstStrand(), HelixGeneratorObject.GetNucleotidesOfSecondStrand());

        GetMinMaxCoordinatesForDNA();

        LogStatisticsOfGenerationOfNucleotides(NumberOfNucleotidesDrawn, NumberOfParticlesBeforeGeneration);
    }
    CATCH("generating chromosome of whole cell as nucleotides")

    return ChromosomeWasGenerated;
}

// The one entry point which the menu calls. One particle per nucleotide is possible only where the arc which a backbone travels per base
// pair is at least one voxel, which holds at 1024^3 and 2048^3 and not at 512^3 or 256^3 - see CellEngineChromosomeDoubleHelixGenerator.h.
// Below that the generator keeps one particle per bead of ten base pairs, and says so in the log, so the resolution is never silent.
bool CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GenerateChromosomeOfWholeCell(const UnsignedInt NumberOfBasePairsOfGenome, const bool TakeRibosomesAsObstacles, const std::uint64_t Seed)
{
    const bool EveryNucleotideCanHaveItsOwnVoxel = CellEngineChromosomeDoubleHelixGenerator::CanEveryNucleotideHaveItsOwnVoxel(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);

    if (EveryNucleotideCanHaveItsOwnVoxel == true && CellEngineConfigDataObject.GenerateChromosomeAsSingleNucleotidesInVoxelSpace == true)
        return GenerateChromosomeOfWholeCellAsNucleotides(NumberOfBasePairsOfGenome, TakeRibosomesAsObstacles, Seed);

    LoggersManagerObject.Log(STREAM("CHROMOSOME WILL BE GENERATED AS CHAIN OF BEADS OF TEN BASE PAIRS - " << (EveryNucleotideCanHaveItsOwnVoxel == false ? "a voxel of this space is longer than the arc which a backbone travels per base pair, so one particle per nucleotide does not fit the grid" : "single nucleotides are switched off in the configuration")));

    return GenerateChromosomeOfWholeCellAsChainOfBeads(NumberOfBasePairsOfGenome, TakeRibosomesAsObstacles, Seed);
}

UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetNumberOfBasePairsOfGenomeToGenerate(const UnsignedInt NumberOfBasePairsOfGenome) const
{
    if (NumberOfBasePairsOfGenome != 0)
        return NumberOfBasePairsOfGenome;

    return (GenomesLines.empty() == true || GenomesLines[0].empty() == true) ? 543379 : GenomesLines[0].size();
}

// [PHASES 2026-12] NEW: the cost of the chromosome, known before it is paid
UnsignedInt CellEngineGenomeNucleicAcidsParticlesInVoxelSpaceGenerator::GetExpectedNumberOfParticlesOfChromosome(const UnsignedInt SizeOfSimulationSpaceInEachDimension)
{
    constexpr UnsignedInt NumberOfBasePairsOfGenomeOfSyn3A = 543379;

    if (CellEngineChromosomeDoubleHelixGenerator::CanEveryNucleotideHaveItsOwnVoxel(SizeOfSimulationSpaceInEachDimension) == true && CellEngineConfigDataObject.GenerateChromosomeAsSingleNucleotidesInVoxelSpace == true)
        return 2 * NumberOfBasePairsOfGenomeOfSyn3A;

    return NumberOfBasePairsOfGenomeOfSyn3A / 10;
}
