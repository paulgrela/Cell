
#ifndef CELL_ENGINE_SIMULATION_EXECUTION_MEASURE_TIME_STATISTICS_DATA_H
#define CELL_ENGINE_SIMULATION_EXECUTION_MEASURE_TIME_STATISTICS_DATA_H

#include <chrono>

#include "Logger.h"
#include "DateTimeUtils.h"

class CellEngineSimulationExecutionMeasureTimeStatisticsData
{
public:
    std::common_type_t<std::chrono::duration<long, std::ratio<1, 1000000000>>, std::chrono::duration<long, std::ratio<1, 1000000000>>> ExecutionDurationTimeForFindingParticles { 0 };
    std::common_type_t<std::chrono::duration<long, std::ratio<1, 1000000000>>, std::chrono::duration<long, std::ratio<1, 1000000000>>> ExecutionDurationTimeForSavingFoundParticles { 0 };
    std::common_type_t<std::chrono::duration<long, std::ratio<1, 1000000000>>, std::chrono::duration<long, std::ratio<1, 1000000000>>> ExecutionDurationTimeForMakingChemicalReactions { 0 };
    std::common_type_t<std::chrono::duration<long, std::ratio<1, 1000000000>>, std::chrono::duration<long, std::ratio<1, 1000000000>>> ExecutionDurationTimeForMakingCancelledChemicalReactions { 0 };
    std::common_type_t<std::chrono::duration<long, std::ratio<1, 1000000000>>, std::chrono::duration<long, std::ratio<1, 1000000000>>> ExecutionDurationTimeForMakingChemicalReactionsSpecialFunctions { 0 };
    std::common_type_t<std::chrono::duration<long, std::ratio<1, 1000000000>>, std::chrono::duration<long, std::ratio<1, 1000000000>>> ExecutionDurationTimeForChoosingParticlesForMakingChemicalReactions { 0 };
public:
    void ZeroMeasureTime()
    {
        ExecutionDurationTimeForFindingParticles = std::chrono::seconds::zero();
        ExecutionDurationTimeForSavingFoundParticles = std::chrono::seconds::zero();
        ExecutionDurationTimeForMakingChemicalReactions = std::chrono::seconds::zero();
        ExecutionDurationTimeForMakingCancelledChemicalReactions = std::chrono::seconds::zero();
        ExecutionDurationTimeForMakingChemicalReactionsSpecialFunctions = std::chrono::seconds::zero();
        ExecutionDurationTimeForChoosingParticlesForMakingChemicalReactions = std::chrono::seconds::zero();
    }
public:
    void PrintMeasureTime() const
    {
        LoggersManagerObject.Log(STREAM(""));
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLine(ExecutionDurationTimeForFindingParticles, "Execution of finding particles has taken time: ","Execution in threads")));
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLine(ExecutionDurationTimeForSavingFoundParticles, "Execution of saving found particles has taken time: ","Execution in threads")));
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLine(ExecutionDurationTimeForMakingChemicalReactions, "Execution of making chemical reactions has taken time: ","Execution in threads")));
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLine(ExecutionDurationTimeForMakingCancelledChemicalReactions, "Execution of making cancelled chemical reactions has taken time: ","Execution in threads")));
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLine(ExecutionDurationTimeForMakingChemicalReactionsSpecialFunctions, "Execution of making chemical reactions special functions has taken time: ","Execution in threads")));
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLine(ExecutionDurationTimeForChoosingParticlesForMakingChemicalReactions, "Execution of saving choosing particles for making chemical reactions has taken time: ","Execution in threads")));
    }
public:
    // [VOXEL THREADS 2026-12] NEW (with FIX of ERROR 5 OF 5): adds times measured by another thread (its own object) - joins statistics of threads in one sum
    void AddMeasureTime(const CellEngineSimulationExecutionMeasureTimeStatisticsData& MeasureTimeStatisticsOfOtherThread)
    {
        ExecutionDurationTimeForFindingParticles += MeasureTimeStatisticsOfOtherThread.ExecutionDurationTimeForFindingParticles;
        ExecutionDurationTimeForSavingFoundParticles += MeasureTimeStatisticsOfOtherThread.ExecutionDurationTimeForSavingFoundParticles;
        ExecutionDurationTimeForMakingChemicalReactions += MeasureTimeStatisticsOfOtherThread.ExecutionDurationTimeForMakingChemicalReactions;
        ExecutionDurationTimeForMakingCancelledChemicalReactions += MeasureTimeStatisticsOfOtherThread.ExecutionDurationTimeForMakingCancelledChemicalReactions;
        ExecutionDurationTimeForMakingChemicalReactionsSpecialFunctions += MeasureTimeStatisticsOfOtherThread.ExecutionDurationTimeForMakingChemicalReactionsSpecialFunctions;
        ExecutionDurationTimeForChoosingParticlesForMakingChemicalReactions += MeasureTimeStatisticsOfOtherThread.ExecutionDurationTimeForChoosingParticlesForMakingChemicalReactions;
    }
};

// [VOXEL THREADS 2026-12] FIX (ERROR 5 OF 5 - global time statistics written from all threads): thread_local - every thread has its own object and adds to it with plain
// additions, without any synchronization. One thread (also full atom and MPI executions) works exactly as before. The parallel algorithm of voxel space blocks
// joins the objects of its worker threads in the object of the thread which started the execution (AddMeasureTime), after the worker threads have finished.
// Before: inline CellEngineSimulationExecutionMeasureTimeStatisticsData CellEngineExecutionTimeStatisticsObject;
inline thread_local CellEngineSimulationExecutionMeasureTimeStatisticsData CellEngineExecutionTimeStatisticsObject;

#endif
