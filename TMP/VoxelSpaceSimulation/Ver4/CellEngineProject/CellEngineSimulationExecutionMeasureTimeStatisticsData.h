
#ifndef CELL_ENGINE_SIMULATION_EXECUTION_MEASURE_TIME_STATISTICS_DATA_H
#define CELL_ENGINE_SIMULATION_EXECUTION_MEASURE_TIME_STATISTICS_DATA_H

#include <chrono>
#include <array>
#include <atomic>
#include <cstdint>

#include "Logger.h"
#include "DateTimeUtils.h"

// [VOXEL THREADS 2026-12] FIX (ERROR 5 OF 5 - global time statistics written from all threads): sum of durations which many threads can add at the same time.
// "+=" on a plain duration is read-add-write - two threads at the same moment lose one addition (data race, undefined behaviour, reported
// by ThreadSanitizer). Every thread adds to its own slot (own cache line, no waiting), reading adds all slots. Used like a duration:
// "+= duration", "= zero" and conversion to the duration type expected by GetDurationTimeInOneLine.
class ThreadSafeDurationSum
{
public:
    using DurationType = std::common_type_t<std::chrono::duration<long, std::ratio<1, 1000000000>>, std::chrono::duration<long, std::ratio<1, 1000000000>>>;
private:
    static constexpr std::size_t NumberOfSlots = 128;
    struct alignas(64) SlotForThread
    {
        std::atomic<std::int64_t> Nanoseconds{ 0 };
    };
    std::array<SlotForThread, NumberOfSlots> Slots{};
private:
    static std::size_t GetSlotOfCurrentThread()
    {
        static std::atomic<std::size_t> NextSlotIndex{ 0 };
        thread_local const std::size_t SlotIndex = NextSlotIndex.fetch_add(1, std::memory_order_relaxed) % NumberOfSlots;
        return SlotIndex;
    }
public:
    template <class Rep, class Period>
    ThreadSafeDurationSum& operator+=(const std::chrono::duration<Rep, Period> Duration)
    {
        Slots[GetSlotOfCurrentThread()].Nanoseconds.fetch_add(std::chrono::duration_cast<std::chrono::nanoseconds>(Duration).count(), std::memory_order_relaxed);
        return *this;
    }
    template <class Rep, class Period>
    ThreadSafeDurationSum& operator=(const std::chrono::duration<Rep, Period> Duration)
    {
        for (auto& Slot : Slots)
            Slot.Nanoseconds.store(0, std::memory_order_relaxed);
        Slots[0].Nanoseconds.store(std::chrono::duration_cast<std::chrono::nanoseconds>(Duration).count(), std::memory_order_relaxed);
        return *this;
    }
    [[nodiscard]] DurationType Get() const
    {
        std::int64_t SumOfNanoseconds = 0;
        for (const auto& Slot : Slots)
            SumOfNanoseconds += Slot.Nanoseconds.load(std::memory_order_relaxed);
        return std::chrono::duration_cast<DurationType>(std::chrono::nanoseconds(SumOfNanoseconds));
    }
    operator DurationType() const
    {
        return Get();
    }
};

class CellEngineSimulationExecutionMeasureTimeStatisticsData
{
public:
    // [VOXEL THREADS 2026-12] FIX (ERROR 5 OF 5): ThreadSafeDurationSum instead of a plain duration - these sums are added by all threads of the simulation.
    // Before (every line): std::common_type_t<std::chrono::duration<long, std::ratio<1, 1000000000>>, std::chrono::duration<long, std::ratio<1, 1000000000>>> ExecutionDurationTimeFor... { 0 };
    ThreadSafeDurationSum ExecutionDurationTimeForFindingParticles;
    ThreadSafeDurationSum ExecutionDurationTimeForSavingFoundParticles;
    ThreadSafeDurationSum ExecutionDurationTimeForMakingChemicalReactions;
    ThreadSafeDurationSum ExecutionDurationTimeForMakingCancelledChemicalReactions;
    ThreadSafeDurationSum ExecutionDurationTimeForMakingChemicalReactionsSpecialFunctions;
    ThreadSafeDurationSum ExecutionDurationTimeForChoosingParticlesForMakingChemicalReactions;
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
};

inline CellEngineSimulationExecutionMeasureTimeStatisticsData CellEngineExecutionTimeStatisticsObject;

#endif
