
#ifndef CELL_ENGINE_USEFUL_H
#define CELL_ENGINE_USEFUL_H

#include <cmath>
#include <numbers>

#include "CellEngineTypes.h"
#include "CellEngineMacros.h"
#include "CellEngineConstants.h"
#include "CellEngineConfigData.h"

namespace CellEngineUseful
{
    template <typename T>
    constexpr T& AsLvalue(T&& Value) noexcept
    {
        return static_cast<T&>(Value);
    }

    template <typename T, typename U>
    bool all_equal_and(const T &t, const U &u)
    {
        return t == u;
    }

    template <typename T, typename U, typename... Others>
    bool all_equal_and(const T &t, const U &u, Others const &... args)
    {
        return (t == u) && all_equal_and(u, args...);
    }

    template <typename T, typename U>
    bool all_equal_or(const T &t, const U &u)
    {
        return t == u;
    }

    template <typename T, typename U, typename... Others>
    bool all_equal_or(const T &t, const U &u, Others const &... args)
    {
        return (t == u) || all_equal_or(u, args...);
    }

    template<typename T>
    bool IsIn(T first, std::vector<T> values)
    {
        return find(values.begin(), values.end(), first) != values.end();
    }

    static SectorPosType GetSectorPos(const RealType X, const RealType Y, const RealType Z)
    {
        const SignedInt SectorPosX = std::floor((X + CellEngineConfigDataObject.ShiftCenterX) / CellEngineConfigDataObject.SizeOfParticlesSectorX);
        const SignedInt SectorPosY = std::floor((Y + CellEngineConfigDataObject.ShiftCenterY) / CellEngineConfigDataObject.SizeOfParticlesSectorY);
        const SignedInt SectorPosZ = std::floor((Z + CellEngineConfigDataObject.ShiftCenterZ) / CellEngineConfigDataObject.SizeOfParticlesSectorZ);

        if (SectorPosX < 0 || SectorPosX > CellEngineConfigDataObject.NumberOfParticlesSectorsInX - 1)
            return { .PosX = -1, .PosY = SectorPosY, .PosZ = SectorPosZ };
        if (SectorPosY < 0 || SectorPosY > CellEngineConfigDataObject.NumberOfParticlesSectorsInY - 1)
            return { .PosX = SectorPosX, .PosY = -1, .PosZ = SectorPosZ };
        if (SectorPosZ < 0 || SectorPosZ > CellEngineConfigDataObject.NumberOfParticlesSectorsInZ - 1)
            return { .PosX = SectorPosX, .PosY = SectorPosY, .PosZ = -1, };

        return { .PosX = SectorPosX, .PosY = SectorPosY, .PosZ = SectorPosZ };
    }

    template <class Particle>
    static std::tuple<UnsignedInt, UnsignedInt, UnsignedInt> CheckCenterForSector(const Particle& ParticleObject, const ParticlesContainer<Particle>& ParticlesInSector, const char* Str)
    {
        const auto [SectorPosX, SectorPosY, SectorPosZ] = CellEngineUseful::GetSectorPos(ParticleObject.Center.X, ParticleObject.Center.Y, ParticleObject.Center.Z);

        #if defined(SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION) || defined(SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION) || defined(SIMULATION_DETAILED_DEBUG_LOG_CHECKING_CORRECTNESS_PARTICLES_POSITION_IN_SECTOR)
        if (ParticlesInSector[SectorPosX][SectorPosY][SectorPosZ].Particles.find(ParticleObject.ParticleUniqueId) == ParticlesInSector[SectorPosX][SectorPosY][SectorPosZ].Particles.end())
            LoggersManagerObject.LogUnconditional(STREAM(Str << " Error particle not existing in sector = " << ParticleObject.ParticleKindId << " " << ParticleObject.ParticleUniqueId << " SectorPosX = " << SectorPosX << " SectorPosY = " << SectorPosY << " SectorPosZ = " << SectorPosZ << " P = (" << ParticleObject.Center.X << ", " << ParticleObject.Center.Y << ", " << ParticleObject.Center.Z << ")"));

        if (ParticlesInSector[SectorPosX][SectorPosY][SectorPosZ].Particles.find(ParticleObject.ParticleUniqueId)->second.Center != ParticleObject.Center)
            LoggersManagerObject.LogUnconditional(STREAM(Str << " Error particle center in sector = " << ParticleObject.ParticleKindId << " " << ParticleObject.ParticleUniqueId << " SectorPosX = " << SectorPosX << " SectorPosY = " << SectorPosY << " SectorPosZ = " << SectorPosZ));
        #endif

        return { SectorPosX, SectorPosY, SectorPosZ };
    }

    template <class Particle>
    static inline void MoveAllAtomsInParticleAtomsListByVector(Particle& ParticleObject, const RealType VectorX, const RealType VectorY, const RealType VectorZ)
    {
        try
        {
            for (auto& AtomObject : ParticleObject.ListOfAtoms)
            {
                AtomObject.X += VectorX;
                AtomObject.Y += VectorY;
                AtomObject.Z += VectorZ;
            }
        }
        CATCH_AND_THROW("moving all atoms from atoms list by vector")
    }

    static void SwitchOffLogs()
    {
        LoggersManagerObject.InitializePrintingParameters(false, false, CellEngineConfigDataObject.PrintLogLineNumberToConsole, CellEngineConfigDataObject.PrintLogDateTimeToConsole, CellEngineConfigDataObject.PrintLogProcessIdToConsole, CellEngineConfigDataObject.PrintLogProcessPriorityLevelToConsole, CellEngineConfigDataObject.PrintLogThreadIdToConsole, CellEngineConfigDataObject.PrintLogLineNumberToFile, CellEngineConfigDataObject.PrintLogDateTimeToFile, CellEngineConfigDataObject.PrintLogProcessIdToFile, CellEngineConfigDataObject.PrintLogProcessPriorityLevelToFile, CellEngineConfigDataObject.PrintLogThreadIdToFile, CellEngineConfigDataObject.MaximalNumberOfLinesInOneFile, CellEngineConfigDataObject.PrintLogToCommonFileWhenPrintLogToSpecialFile);
    }

    static void SwitchOnLogs()
    {
        LoggersManagerObject.InitializePrintingParameters(CellEngineConfigDataObject.PrintLogToConsole, CellEngineConfigDataObject.PrintLogToFiles, CellEngineConfigDataObject.PrintLogLineNumberToConsole, CellEngineConfigDataObject.PrintLogDateTimeToConsole, CellEngineConfigDataObject.PrintLogProcessIdToConsole, CellEngineConfigDataObject.PrintLogProcessPriorityLevelToConsole, CellEngineConfigDataObject.PrintLogThreadIdToConsole, CellEngineConfigDataObject.PrintLogLineNumberToFile, CellEngineConfigDataObject.PrintLogDateTimeToFile, CellEngineConfigDataObject.PrintLogProcessIdToFile, CellEngineConfigDataObject.PrintLogProcessPriorityLevelToFile, CellEngineConfigDataObject.PrintLogThreadIdToFile, CellEngineConfigDataObject.MaximalNumberOfLinesInOneFile, CellEngineConfigDataObject.PrintLogToCommonFileWhenPrintLogToSpecialFile);
    }

    inline bool IsRNANucleotideEqual(const UniqueIdUInt32Type ParticleKindId,  const ChainIdUInt16Type ChainId)
    {
        return ((ParticleKindId == CellEngineConfigDataObject.ATP_ID && ChainId == ACode) || (ParticleKindId == CellEngineConfigDataObject.CTP_ID && ChainId == CCode) || (ParticleKindId == CellEngineConfigDataObject.GTP_ID && ChainId == GCode) || (ParticleKindId == CellEngineConfigDataObject.UTP_ID && ChainId == TCode));
    }

    inline bool IsRNANucleotidePairedForRNAEqual(const UniqueIdUInt32Type ParticleKindId,  const ChainIdUInt16Type ChainId)
    {
        return ((ParticleKindId == CellEngineConfigDataObject.ATP_ID && ChainId == TCode) || (ParticleKindId == CellEngineConfigDataObject.CTP_ID && ChainId == GCode) || (ParticleKindId == CellEngineConfigDataObject.GTP_ID && ChainId == CCode) || (ParticleKindId == CellEngineConfigDataObject.UTP_ID && ChainId == ACode));
    }

    inline bool IsFreeDNANucleotide(const UniqueIdUInt32Type ParticleKindId)
    {
        return (ParticleKindId == CellEngineConfigDataObject.ATP_ID || ParticleKindId == CellEngineConfigDataObject.CTP_ID || ParticleKindId == CellEngineConfigDataObject.GTP_ID || ParticleKindId == CellEngineConfigDataObject.TTP_ID);
    }

    inline bool IsFreeRNANucleotide(const UniqueIdUInt32Type ParticleKindId)
    {
        return (ParticleKindId == CellEngineConfigDataObject.ATP_ID || ParticleKindId == CellEngineConfigDataObject.CTP_ID || ParticleKindId == CellEngineConfigDataObject.GTP_ID || ParticleKindId == CellEngineConfigDataObject.UTP_ID);
    }

    inline char GetLetterFromNucleotidePairedForRNA(const UniqueIdUInt32Type ParticleKindId)
    {
        if (ParticleKindId == CellEngineConfigDataObject.ATP_ID)
            return 'U';
        if (ParticleKindId == CellEngineConfigDataObject.CTP_ID)
            return 'G';
        if (ParticleKindId == CellEngineConfigDataObject.GTP_ID)
            return 'C';
        if (ParticleKindId == CellEngineConfigDataObject.TTP_ID)
            return 'A';
        if (ParticleKindId == CellEngineConfigDataObject.UTP_ID)
            return 'U';

        return 'I';
    }

    inline char GetLetterFromNucleotideForDNAorRNA(const UniqueIdUInt32Type ParticleKindId)
    {
        if (ParticleKindId == CellEngineConfigDataObject.ATP_ID)
            return 'A';
        if (ParticleKindId == CellEngineConfigDataObject.CTP_ID)
            return 'C';
        if (ParticleKindId == CellEngineConfigDataObject.GTP_ID)
            return 'G';
        if (ParticleKindId == CellEngineConfigDataObject.TTP_ID)
            return 'T';
        if (ParticleKindId == CellEngineConfigDataObject.UTP_ID)
            return 'U';

        return 'I';
    }

    inline bool IsDNAorRNA(const UniqueIdUInt32Type ParticleKindId)
    {
        return ParticleKindId == CellEngineConfigDataObject.DNAIdentifier || ParticleKindId == CellEngineConfigDataObject.RNAIdentifier;
    }

    inline bool IsDNA(const UniqueIdUInt32Type ParticleKindId)
    {
        return ParticleKindId == CellEngineConfigDataObject.DNAIdentifier;
    }

    inline bool IsRNA(const UniqueIdUInt32Type ParticleKindId)
    {
        return ParticleKindId == CellEngineConfigDataObject.RNAIdentifier;
    }

    inline bool IsNucleotide(const std::string_view ChainName)
    {
        return (ChainName == "NU01" || ChainName == "NU11" || ChainName == "NU02" || ChainName == "NU12" || ChainName == "NU03" || ChainName == "NU13" || ChainName == "NU04" || ChainName == "NU14");
    }

    inline ChainIdUInt16Type GetChainIdFromChainName(const std::string_view ChainName)
    {
        return ChainName.substr(0, 2) == "NU" || ChainName.substr(0, 2) == "NV" ? stoi(std::string(ChainName).substr(2, 2)) : 0;
    }

    inline char GetLetterFromChainIdForDNAorRNA(const ChainIdUInt16Type ChainId)
    {
        switch (ChainId)
        {
            case ACode : return 'A';
            case CCode : return 'C';
            case GCode : return 'G';
            case TCode : return 'T';
            case UCode : return 'U';

            case TCodeAdd : return 'T';
            case GCodeAdd : return 'G';
            case CCodeAdd : return 'C';
            case ACodeAdd : return 'A';
            case UCodeAdd : return 'U';

            default : break;
        }

        return 'I';
    }

    inline ChainIdUInt16Type GetChainIdFromLetterForDNAorRNA(const char Letter)
    {
        switch (Letter)
        {
            case 'A' : return ACode;
            case 'C' : return CCode;
            case 'G' : return GCode;
            case 'T' : return TCode;
            case 'U' : return UCode;

            case 'R' : return RCode;
            case 'Y' : return YCode;
            case 'S' : return SCode;
            case 'W' : return WCode;
            case 'K' : return KCode;
            case 'M' : return MCode;
            case 'B' : return BCode;
            case 'D' : return DCode;
            case 'H' : return HCode;
            case 'V' : return VCode;

            case 'N' : return NCode;

            default : break;
        }

        return 0;
    }

    inline ChainIdUInt16Type GetPairedChainIdForDNAorRNA(const ChainIdUInt16Type ChainId)
    {
        switch (ChainId)
        {
            case 1 : return 4;
            case 2 : return 3;
            case 3 : return 2;
            case 4 : return 1;
            case 5 : return 1;

            default : break;
        }

        return 0;
    }

    bool inline CompareIUPACNucleotideCode(const ChainIdUInt16Type LetterIUPAC, const ChainIdUInt16Type LetterToCheck)
    {
        if (LetterIUPAC == NCode)
            return true;

        if (LetterIUPAC == ACode && LetterToCheck == ACode)
            return true;

        if (LetterIUPAC == CCode && LetterToCheck == CCode)
            return true;

        if (LetterIUPAC == GCode && LetterToCheck == GCode)
            return true;

        if (LetterIUPAC == TCode && LetterToCheck == TCode)
            return true;

        if (LetterIUPAC == UCode && LetterToCheck == UCode)
            return true;

        if (LetterIUPAC == RCode && (LetterToCheck == ACode || LetterToCheck == GCode))
            return true;

        if (LetterIUPAC == YCode && (LetterToCheck == CCode || LetterToCheck == TCode))
            return true;

        if (LetterIUPAC == SCode && (LetterToCheck == GCode || LetterToCheck == CCode))
            return true;

        if (LetterIUPAC == WCode && (LetterToCheck == ACode || LetterToCheck == TCode))
            return true;

        if (LetterIUPAC == KCode && (LetterToCheck == GCode || LetterToCheck == TCode))
            return true;

        if (LetterIUPAC == MCode && (LetterToCheck == ACode || LetterToCheck == CCode))
            return true;

        if (LetterIUPAC == BCode && (LetterToCheck == CCode || LetterToCheck == GCode || LetterToCheck == TCode))
            return true;

        if (LetterIUPAC == DCode && (LetterToCheck == ACode || LetterToCheck == GCode || LetterToCheck == TCode))
            return true;

        if (LetterIUPAC == HCode && (LetterToCheck == ACode || LetterToCheck == CCode || LetterToCheck == TCode))
            return true;

        if (LetterIUPAC == VCode && (LetterToCheck == ACode || LetterToCheck == CCode || LetterToCheck == GCode))
            return true;

        return false;
    }

    bool inline CompareIUPACNucleotideLetterCode(const char LetterIUPAC, const char LetterToCheck)
    {
        if (LetterIUPAC == 'N')
            return true;

        if (LetterIUPAC == 'A' && LetterToCheck == 'A')
            return true;

        if (LetterIUPAC == 'C' && LetterToCheck == 'C')
            return true;

        if (LetterIUPAC == 'G' && LetterToCheck == 'G')
            return true;

        if (LetterIUPAC == 'T' && LetterToCheck == 'T')
            return true;

        if (LetterIUPAC == 'R' && (LetterToCheck == 'A' || LetterToCheck == 'G'))
            return true;

        if (LetterIUPAC == 'Y' && (LetterToCheck == 'C' || LetterToCheck == 'T'))
            return true;

        if (LetterIUPAC == 'S' && (LetterToCheck ==	'G' || LetterToCheck == 'C'))
            return true;

        if (LetterIUPAC == 'W' && (LetterToCheck ==	'A' || LetterToCheck == 'T'))
            return true;

        if (LetterIUPAC == 'K' && (LetterToCheck ==	'G' || LetterToCheck == 'T'))
            return true;

        if (LetterIUPAC == 'M' && (LetterToCheck ==	'A' || LetterToCheck == 'C'))
            return true;

        if (LetterIUPAC == 'B' && (LetterToCheck ==	'C' || LetterToCheck == 'G' || LetterToCheck == 'T'))
            return true;

        if (LetterIUPAC == 'D' && (LetterToCheck ==	'A' || LetterToCheck == 'G' || LetterToCheck == 'T'))
            return true;

        if (LetterIUPAC == 'H' && (LetterToCheck ==	'A' || LetterToCheck == 'C' || LetterToCheck == 'T'))
            return true;

        if (LetterIUPAC == 'V' && (LetterToCheck ==	'A' || LetterToCheck == 'C' || LetterToCheck == 'G'))
            return true;

        return false;
    }

    inline void CompareSequences(const std::vector<ChainIdUInt16Type>& TemplateSequence, const std::vector<ChainIdUInt16Type>& NucleotidesSequenceToCompareVector, bool& FoundSequenceNotFit, const bool PrintLogsBool)
    {
        if (NucleotidesSequenceToCompareVector.size() >= TemplateSequence.size())
        {
            #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
            if (PrintLogsBool == true)
                LoggersManagerObject.Log(STREAM("LOOP COMPARISON SIZE = " << std::to_string(NucleotidesSequenceToCompareVector.size()) << " " << std::to_string(TemplateSequence.size())));
            #endif

            for (UnsignedInt NucleotideNum = 0; NucleotideNum < TemplateSequence.size(); NucleotideNum++)
                if (CompareIUPACNucleotideCode(TemplateSequence[NucleotideNum], NucleotidesSequenceToCompareVector[NucleotideNum]) == false)
                {
                    #ifdef SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION
                    if (PrintLogsBool == true)
                        LoggersManagerObject.Log(STREAM("LOOP COMPARISON BREAK = " << std::to_string(NucleotideNum) << "#"));
                    #endif

                    FoundSequenceNotFit = true;
                    break;
                }
        }
        else
            FoundSequenceNotFit = true;
    }

    inline std::vector<ChainIdUInt16Type> ConvertStringSequenceToChainIdSequence(const std::string& SequenceStr)
    {
        std::vector<ChainIdUInt16Type> ChainIdSequence;

        for (const auto& NucleotideLetter : SequenceStr)
            ChainIdSequence.emplace_back(CellEngineUseful::GetChainIdFromLetterForDNAorRNA(NucleotideLetter));

        return ChainIdSequence;
    }

    inline vector3_16 GetVector3FormVMathVec3ForColor(const vmath::vec3& Color)
    {
        return { static_cast<uint16_t>(Color.X() * 100.00f), static_cast<uint16_t>(Color.Y() * 100.00f), static_cast<uint16_t>(Color.Z() * 100.00f) };
    }

    inline vmath::vec3 GetVMathVec3FromVector3ForColor(vector3_16 Color)
    {
        return { static_cast<float>(Color.X) / 100.00f, static_cast<float>(Color.Y) / 100.00f, static_cast<float>(Color.Z) / 100.00f };
    }

    // [TRANSLATION BEGINS AS IT DOES IN NATURE 2026-12] ADDED - WHERE, IF ANYWHERE, A RIBOSOME MAY BEGIN TO READ AN RNA.
    //
    // The whole of the reason for these three functions is written beside the settings in CellEngineConfigData.h. In short: the single test
    // which asked whether the letters begin with an invented marker is replaced by the two ways a real bacterium of this kind begins, and the
    // reading then starts at the FIRST CODON OF THE PROTEIN which these functions find, and not at a fixed place eight letters along.

    // the three letters standing at this place - are they the first codon of a protein?
    // [THE RADIUS OF A PARTICLE 2026-12] Gives how many voxels wide the half of a particle is, worked out from how many voxels the particle fills,
// by treating the particle as a ball: a ball of radius R fills about 4/3 * pi * R * R * R voxels, so R is the cube root of 3V / 4pi. It is kept
// here, in one single place, because more than one part of the program needs exactly the same number and they must never disagree.
inline UnsignedInt GetRadiusInVoxelsOfParticleFromNumberOfItsVoxels(const std::size_t NumberOfVoxelsOfParticle)
{
    if (NumberOfVoxelsOfParticle <= 1)
        return 1;

    return std::max<UnsignedInt>(1, static_cast<UnsignedInt>(std::lround(std::cbrt(3.0 * static_cast<double>(NumberOfVoxelsOfParticle) / (4.0 * std::numbers::pi)))));
}

inline bool AreTheseLettersAStartCodonOfTranslation(const std::string& SequenceOfRNA, const UnsignedInt PositionOfTheThreeLetters)
    {
        if (PositionOfTheThreeLetters + 3 > SequenceOfRNA.length())
            return false;

        const std::string ThreeLetters = SequenceOfRNA.substr(PositionOfTheThreeLetters, 3);

        return ThreeLetters == "AUG" || ThreeLetters == "GUG" || ThreeLetters == "UUG" || ThreeLetters == "ATG" || ThreeLetters == "GTG" || ThreeLetters == "TTG";
    }

    // the letters standing at this place - are they the stretch which the ribosome holds on to? Not every letter has to fit, because in a
    // genome as poor in guanine as this one the stretch is usually shorter than the full six letters, so it is enough that as many of them
    // fit as the setting asks for.
    inline bool DoTheseLettersFitTheSequenceOfShineDalgarno(const std::string& SequenceOfRNA, const UnsignedInt PositionOfTheStretch, const std::string& SequenceOfShineDalgarno, const UnsignedInt SmallestNumberOfLettersWhichMustFit)
    {
        if (PositionOfTheStretch + SequenceOfShineDalgarno.length() > SequenceOfRNA.length())
            return false;

        UnsignedInt NumberOfLettersWhichFit = 0;

        for (UnsignedInt IndexOfLetter = 0; IndexOfLetter < SequenceOfShineDalgarno.length(); IndexOfLetter++)
            if (SequenceOfRNA[PositionOfTheStretch + IndexOfLetter] == SequenceOfShineDalgarno[IndexOfLetter])
                NumberOfLettersWhichFit++;

        return NumberOfLettersWhichFit >= SmallestNumberOfLettersWhichMustFit;
    }

    // Finds the place where the ribosome would begin to read, and says whether there is one at all.
    //
    // WAY TWO is tried first, because it costs three letters: if the RNA itself begins with the first codon of a protein, that is where reading
    // begins and nothing more need be looked at. WAY ONE is tried afterwards: every place from the beginning of the RNA onwards is tested for
    // the stretch which the ribosome holds on to, and where one fits, the first codon of a protein is looked for at the allowed distances behind
    // it. The search stops after the number of letters the setting allows, because the beginning of a protein always stands near the beginning
    // of its messenger, and a search without an end would be paid for in every sector of every step.
    inline bool FindWhereTranslationMayBeginInRNA(const std::string& SequenceOfRNA, const std::string& SequenceOfShineDalgarno, const UnsignedInt SmallestNumberOfLettersWhichMustFit, const UnsignedInt SmallestDistanceToStartCodon, const UnsignedInt GreatestDistanceToStartCodon, const UnsignedInt GreatestNumberOfLettersToSearch, UnsignedInt& PositionWhereTranslationBegins)
    {
        if (SequenceOfRNA.length() < 3)
            return false;

        if (AreTheseLettersAStartCodonOfTranslation(SequenceOfRNA, 0) == true)
        {
            PositionWhereTranslationBegins = 0;

            return true;
        }

        const UnsignedInt LastPlaceToLookAt = std::min<UnsignedInt>(GreatestNumberOfLettersToSearch, SequenceOfRNA.length());

        for (UnsignedInt PositionOfTheStretch = 0; PositionOfTheStretch + SequenceOfShineDalgarno.length() <= LastPlaceToLookAt; PositionOfTheStretch++)
            if (DoTheseLettersFitTheSequenceOfShineDalgarno(SequenceOfRNA, PositionOfTheStretch, SequenceOfShineDalgarno, SmallestNumberOfLettersWhichMustFit) == true)
                for (UnsignedInt DistanceToTry = SmallestDistanceToStartCodon; DistanceToTry <= GreatestDistanceToStartCodon; DistanceToTry++)
                    if (AreTheseLettersAStartCodonOfTranslation(SequenceOfRNA, PositionOfTheStretch + SequenceOfShineDalgarno.length() + DistanceToTry) == true)
                    {
                        PositionWhereTranslationBegins = PositionOfTheStretch + SequenceOfShineDalgarno.length() + DistanceToTry;

                        return true;
                    }

        return false;
    }

    class AtomDescriptionTexts
    {
    public:
        std::string Texts[10];
    };

    inline AtomDescriptionTexts AtomDescriptionTextsObject;
}

#endif
