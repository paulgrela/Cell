
#ifndef CELL_ENGINE_RANDOM_DEVICE_ENGINE_H
#define CELL_ENGINE_RANDOM_DEVICE_ENGINE_H

#include <random>

struct SavedGeneratedRandomValue
{
    std::uint16_t Type{ 0 };
    UnsignedInt ValueUnsignedInt{ 0 };
    SignedInt ValueSignedInt{ 0 };
    float ValueFloat{ 0 };
};

class CellEngineRandomDeviceEngine
{
protected:
    std::mt19937_64 mt64R{ std::random_device{}() };
public:
    virtual ~CellEngineRandomDeviceEngine() = default;
    void RandomGeneratorSetSeedByRandomDevice();
    void RandomGeneratorSetSeedByTime();
    // [VOXEL THREADS 2026-12] NEW: seeds mt64R with a given value. Blocks of the voxel space seed it with hash(seed, step, sector) before every reaction,
    // so the result does not depend on which thread executes the sector (identical results for any number of threads).
    void RandomGeneratorSetSeed(const std::uint64_t Seed)
    {
        mt64R.seed(Seed);
    }
public:
    template <template <class T> class U, class T>
    T GetRandomValue(U<T>& UniformDistributionObject);

    template <class T>
    void SaveRandomValue(T RandomValue);

    template <template <class T> class U, class T>
    T GetRandomValueInside1(U<T>& UniformDistributionObject);

    template <template <class T> class U, class T>
    T GetRandomValueInside2(U<T>& UniformDistributionObject);
public:
    void SetGeneratingRandomValuesParameters(const bool SaveGeneratedRandomValuesInVectorToFileBoolParam, const bool GetRandomValuesFromSavedGeneratedRandomValuesInVectorBoolParam)
    {
        SaveGeneratedRandomValuesInVectorToFileBool = SaveGeneratedRandomValuesInVectorToFileBoolParam;
        GetRandomValuesFromSavedGeneratedRandomValuesInVectorBool = GetRandomValuesFromSavedGeneratedRandomValuesInVectorBoolParam;
    }
protected:
    bool SaveGeneratedRandomValuesInVectorToFileBool = false;
    bool GetRandomValuesFromSavedGeneratedRandomValuesInVectorBool = false;
public:
    UnsignedInt GetRandomValueIndex = 0;
public:
    std::vector<SavedGeneratedRandomValue> SavedGeneratedRandomValuesVector;
public:
    void ClearSavedGeneratedRandomValuesVector()
    {
        SavedGeneratedRandomValuesVector.clear();
    }
    void WriteSavedGeneratedRandomValuesVectorToFile();
    void ReadSavedGeneratedRandomValuesVectorFromFile();
};

#endif

