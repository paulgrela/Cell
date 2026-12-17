
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_PARALLEL_EXECUTION_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_PARALLEL_EXECUTION_H

// PARALLEL EXECUTION OF MOLECULAR DYNAMICS
//
// Two levels that can be combined freely:
//   1) threads inside one process  - class ThreadPool (Standard C++ Threads only, no OpenMP),
//   2) several processes           - interface IProcessGroup; SingleProcessGroup is used without MPI, MPIProcessGroup (separate file) with MPI.
//
// THE RULE THAT MAKES EVERYTHING SIMPLE: "THE OWNER COMPUTES".
// Atoms are numbered 0..N-1. Every process owns one continuous range of atoms and every thread of the process owns a continuous part of that range.
// A thread computes the COMPLETE force acting on each of its own atoms and writes only to its own atoms. Consequences:
//   - no locks, no atomic variables and no merging of force arrays - threads never write to the same memory,
//   - processes do not send forces to each other at all; the only data exchanged in every step are the new positions,
//   - the result does not depend on the number of threads or processes: positions after any number of steps are identical bit by bit
//     (random numbers of the thermostat are a function of (seed, atom number, step number), not of a per-thread generator).
// The price: an interaction between atoms owned by two different threads is computed twice (once for each atom). This is the same trade-off that
// GPU molecular dynamics programs make, and it is what allows thousands of cores to work without waiting for each other.

#include <atomic>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>
#include <cstdint>
#include <exception>
#include <functional>

#include "CellEngineMolecularDynamicsSimulationTypes.h"

namespace CellEngineMDS
{
    class ThreadPool
    {
    public:
        explicit ThreadPool(UnsignedInt NumberOfThreadsParam);
        ~ThreadPool();
        ThreadPool(const ThreadPool&) = delete;
        ThreadPool& operator=(const ThreadPool&) = delete;
    public:
        [[nodiscard]] UnsignedInt GetNumberOfThreads() const { return NumberOfThreads; }
        // Executes Task(ThreadIndex) once for every ThreadIndex = 0 .. NumberOfThreads - 1, each on a different thread, and returns when all calls have finished.
        // The calling thread executes ThreadIndex 0. An exception thrown by any call is thrown again in the calling thread.
        void RunOnAllThreads(const std::function<void(UnsignedInt)>& Task);
    private:
        void WorkerLoop(UnsignedInt ThreadIndex);
    private:
        UnsignedInt NumberOfThreads;
        std::vector<std::thread> Workers;
        const std::function<void(UnsignedInt)>* CurrentTask{ nullptr };
        std::atomic<std::uint32_t> Generation{ 0 };
        std::atomic<std::uint32_t> NumberOfUnfinishedWorkers{ 0 };
        std::atomic<bool> StopRequested{ false };
        std::mutex ExceptionMutex;
        std::exception_ptr FirstException;
    };

    // group of processes that simulate one system together
    class IProcessGroup
    {
    public:
        virtual ~IProcessGroup() = default;
    public:
        [[nodiscard]] virtual UnsignedInt GetNumberOfProcesses() const = 0;
        [[nodiscard]] virtual UnsignedInt GetIndexOfThisProcess() const = 0;
        // Data is an array of elements, each element is NumberOfRealsPerElement real numbers. Process p owns elements Boundaries[p] .. Boundaries[p + 1] - 1.
        // After the call every process has the current values of all elements.
        virtual void ExchangeOwnedRanges(MDSRealType* Data, UnsignedInt NumberOfRealsPerElement, const std::vector<UnsignedInt>& Boundaries) = 0;
        [[nodiscard]] virtual MDSRealType MaximumOverProcesses(MDSRealType LocalValue) = 0;
        virtual void SumOverProcesses(MDSRealType* Values, UnsignedInt NumberOfValues) = 0;
    };

    class SingleProcessGroup final : public IProcessGroup
    {
    public:
        [[nodiscard]] UnsignedInt GetNumberOfProcesses() const override { return 1; }
        [[nodiscard]] UnsignedInt GetIndexOfThisProcess() const override { return 0; }
        void ExchangeOwnedRanges(MDSRealType*, UnsignedInt, const std::vector<UnsignedInt>&) override {}
        [[nodiscard]] MDSRealType MaximumOverProcesses(const MDSRealType LocalValue) override { return LocalValue; }
        void SumOverProcesses(MDSRealType*, UnsignedInt) override {}
    };

    // everything a simulation needs to run in parallel; injected into the constructors of the simulation classes
    struct ParallelExecutionContext
    {
        std::shared_ptr<ThreadPool> Threads;
        std::shared_ptr<IProcessGroup> Processes;

        static std::shared_ptr<ParallelExecutionContext> Create(const UnsignedInt NumberOfThreads, std::shared_ptr<IProcessGroup> ProcessesParam = nullptr)
        {
            auto Context = std::make_shared<ParallelExecutionContext>();
            Context->Threads = std::make_shared<ThreadPool>(NumberOfThreads);
            Context->Processes = ProcessesParam != nullptr ? std::move(ProcessesParam) : std::make_shared<SingleProcessGroup>();
            return Context;
        }
    };

    // Splits items 0 .. N-1 into NumberOfParts continuous parts of nearly equal total weight. PrefixWeights[i] = sum of weights of items 0 .. i-1 (N + 1 values).
    // If AllowedCuts is not empty, a part may begin only at one of these item numbers (sorted, used when whole molecules must stay in one part).
    std::vector<UnsignedInt> ComputeBalancedBoundaries(const std::vector<UnsignedInt>& PrefixWeights, UnsignedInt NumberOfParts, const std::vector<UnsignedInt>& AllowedCuts);

    // ---------------------------------------------------------------------------------------------------------------------------------
    // random numbers that do not depend on the number of threads and processes ("counter based" generator: a strong 64-bit hash of the key)
    // ---------------------------------------------------------------------------------------------------------------------------------
    inline std::uint64_t MixBits64(std::uint64_t Value)
    {
        Value += 0x9E3779B97F4A7C15ULL;
        Value = (Value ^ (Value >> 30)) * 0xBF58476D1CE4E5B9ULL;
        Value = (Value ^ (Value >> 27)) * 0x94D049BB133111EBULL;
        return Value ^ (Value >> 31);
    }

    inline MDSRealType UniformRandomNumberFromBits(const std::uint64_t Bits)
    {
        return (static_cast<MDSRealType>(Bits >> 11) + 0.5) * (1.0 / 9007199254740992.0);
    }

    // three independent random numbers with the normal distribution (mean 0, variance 1) for the given object in the given step
    inline void GenerateThreeGaussianRandomNumbers(const std::uint64_t Seed, const std::uint64_t ObjectIndex, const std::uint64_t StepIndex, const std::uint64_t Stream, MDSRealType& Gaussian1, MDSRealType& Gaussian2, MDSRealType& Gaussian3)
    {
        const std::uint64_t Key = MixBits64(MixBits64(MixBits64(Seed ^ (Stream * 0xD6E8FEB86659FD93ULL)) ^ ObjectIndex) ^ (StepIndex * 0xA24BAED4963EE407ULL));
        const MDSRealType U1 = UniformRandomNumberFromBits(MixBits64(Key));
        const MDSRealType U2 = UniformRandomNumberFromBits(MixBits64(Key + 1));
        const MDSRealType U3 = UniformRandomNumberFromBits(MixBits64(Key + 2));
        const MDSRealType U4 = UniformRandomNumberFromBits(MixBits64(Key + 3));
        const MDSRealType Radius1 = std::sqrt(-2.0 * std::log(U1));
        const MDSRealType Radius2 = std::sqrt(-2.0 * std::log(U3));
        Gaussian1 = Radius1 * std::cos(2.0 * Units::Pi * U2);
        Gaussian2 = Radius1 * std::sin(2.0 * Units::Pi * U2);
        Gaussian3 = Radius2 * std::cos(2.0 * Units::Pi * U4);
    }
}

#endif
