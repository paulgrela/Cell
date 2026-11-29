
#include <algorithm>

#include "CellEngineMolecularDynamicsSimulationParallelExecution.h"

namespace CellEngineMDS
{
    ThreadPool::ThreadPool(const UnsignedInt NumberOfThreadsParam) : NumberOfThreads(std::max<UnsignedInt>(1, NumberOfThreadsParam))
    {
        Workers.reserve(NumberOfThreads - 1);
        for (UnsignedInt ThreadIndex = 1; ThreadIndex < NumberOfThreads; ++ThreadIndex)
            Workers.emplace_back([this, ThreadIndex]{ WorkerLoop(ThreadIndex); });
    }

    ThreadPool::~ThreadPool()
    {
        StopRequested.store(true);
        Generation.fetch_add(1);
        Generation.notify_all();
        for (std::thread& Worker : Workers)
            Worker.join();
    }

    // A worker sleeps (without using the processor) until the number of the generation changes, executes the current task once and reports that it has finished.
    // std::atomic::wait / notify (C++20) are used instead of a mutex with a condition variable: hundreds of threads wake up without queueing on one mutex.
    void ThreadPool::WorkerLoop(const UnsignedInt ThreadIndex)
    {
        std::uint32_t SeenGeneration = 0;
        while (true)
        {
            Generation.wait(SeenGeneration);
            SeenGeneration = Generation.load();
            if (StopRequested.load() == true)
                return;
            try
            {
                (*CurrentTask)(ThreadIndex);
            }
            catch (...)
            {
                const std::lock_guard<std::mutex> Lock(ExceptionMutex);
                if (FirstException == nullptr)
                    FirstException = std::current_exception();
            }
            if (NumberOfUnfinishedWorkers.fetch_sub(1) == 1)
                NumberOfUnfinishedWorkers.notify_one();
        }
    }

    void ThreadPool::RunOnAllThreads(const std::function<void(UnsignedInt)>& Task)
    {
        if (NumberOfThreads == 1)
        {
            Task(0);
            return;
        }

        CurrentTask = &Task;
        NumberOfUnfinishedWorkers.store(static_cast<std::uint32_t>(NumberOfThreads - 1));
        Generation.fetch_add(1);
        Generation.notify_all();

        try
        {
            Task(0);
        }
        catch (...)
        {
            const std::lock_guard<std::mutex> Lock(ExceptionMutex);
            if (FirstException == nullptr)
                FirstException = std::current_exception();
        }

        for (std::uint32_t Unfinished = NumberOfUnfinishedWorkers.load(); Unfinished != 0; Unfinished = NumberOfUnfinishedWorkers.load())
            NumberOfUnfinishedWorkers.wait(Unfinished);

        if (FirstException != nullptr)
        {
            const std::exception_ptr ExceptionToThrow = FirstException;
            FirstException = nullptr;
            std::rethrow_exception(ExceptionToThrow);
        }
    }

    std::vector<UnsignedInt> ComputeBalancedBoundaries(const std::vector<UnsignedInt>& PrefixWeights, const UnsignedInt NumberOfParts, const std::vector<UnsignedInt>& AllowedCuts)
    {
        const UnsignedInt NumberOfItems = PrefixWeights.size() - 1;
        const UnsignedInt TotalWeight = PrefixWeights[NumberOfItems];
        std::vector<UnsignedInt> Boundaries(NumberOfParts + 1, NumberOfItems);
        Boundaries[0] = 0;
        for (UnsignedInt Part = 1; Part < NumberOfParts; ++Part)
        {
            // the first allowed position at which the weight of everything before it reaches Part / NumberOfParts of the total weight
            const UnsignedInt Target = static_cast<UnsignedInt>(static_cast<long double>(TotalWeight) * static_cast<long double>(Part) / static_cast<long double>(NumberOfParts));
            UnsignedInt Cut;
            if (AllowedCuts.empty() == true)
                Cut = static_cast<UnsignedInt>(std::lower_bound(PrefixWeights.begin(), PrefixWeights.end(), Target) - PrefixWeights.begin());
            else
            {
                const auto CutIterator = std::partition_point(AllowedCuts.begin(), AllowedCuts.end(), [&](const UnsignedInt Position){ return PrefixWeights[Position] < Target; });
                Cut = CutIterator == AllowedCuts.end() ? NumberOfItems : *CutIterator;
            }
            Boundaries[Part] = std::clamp<UnsignedInt>(Cut, Boundaries[Part - 1], NumberOfItems);
        }
        return Boundaries;
    }
}
