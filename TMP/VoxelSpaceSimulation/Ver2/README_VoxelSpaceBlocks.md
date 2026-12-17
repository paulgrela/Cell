# CellEngine – parallel voxel simulation in colored blocks (C++ threads only)

Base: branch `FullAtomSimulation`, commit `b3c62df`.

## Where are the changes

Every file in `CellEngineProject/` of this archive contains changes (15 changed files + 1 new file `CellEngineVoxelSpaceBlocksForThreads.h`);
files which are not in the archive were not changed. Every changed place is marked with a comment `[VOXEL THREADS 2026-12]` followed by
`NEW:` (new code), `FIX:` (bug fix, the comment shows the former code after `Before:`) or `CHANGED:`.

* `CHANGES.md` - list of all files and all marked places with line numbers,
* `Changes.html` - side-by-side comparison with the original files (open in a browser),
* `grep -rn "VOXEL THREADS 2026-12" CellEngineProject` or CLion *Find in Path* (Ctrl+Shift+F) - all marked places in the code.

## Apply

```bash
cd Cell
git apply CellEngine_VoxelSpaceBlocks_b3c62df.patch
```

or copy the files from `CellEngineProject/` of this archive over yours (one new file: `CellEngineVoxelSpaceBlocksForThreads.h`, header only - nothing to add to CMakeLists.txt).

## Use

```cpp
auto& Space = *CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer;

Space.VoxelSpaceBlocksOptions.NumberOfWorkerThreads = 0;   // 0 = all thread objects (NumberOfX*Y*ZParallelTasksInSimulation)
Space.VoxelSpaceBlocksOptions.Seed = 0;                    // != 0 -> identical result for any number of threads
Space.GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(NumberOfSteps);
Space.CheckConsistencyOfVoxelSpaceAndParticles(true);      // debug check of voxels vs particles
```

ImGui: new buttons under the voxel thread buttons - **MAKE N STEPS IN VOXEL SPACE BLOCKS IN THREADS (NEW)** (uses steps outside x inside) and **CHECK CONSISTENCY OF VOXEL SPACE AND PARTICLES**.

Thread objects must exist (`CreateSimulationSpaceForParallelExecution`, done in `SetStartValues`); the number of workers is at most the number of thread objects.
Run with `numactl --interleave=all` on a multi-socket machine.

## Options (`VoxelSpaceBlocksParallelExecutionOptions`)

| option | default | meaning |
|---|---|---|
| `NumberOfWorkerThreads` | 0 | 0 = all thread objects |
| `MinimalSizeOfBlock` | 0 | 0 = reaction sector (32); block is a multiple of the sector, halo = block / 2 |
| `NucleicAcidsAndLinkedParticlesReactionsInSerialPhase` | true | DNA/RNA, linked particles and reactions with special functions react in the serial phase |
| `PinWorkerThreadsToCPUs` | true | uses `CellEngineThreadPinning` |
| `JoinReactionsStatisticsAfterRun` | true | adds `SavedReactionsMap` of workers to the main object and clears them |
| `GatherParticlesToMainContainerAfterRun` | true | false = particles stay in blocks for the next run (faster, main container empty) |
| `CheckConsistencyOfVoxelSpaceAfterRun` | false | debug, O(size of space) |
| `PrintStatistics` | true | one summary in the log after every run |
| `Seed` | 0 | 0 = random seed |

## Test program (headless)

`tests/CellEngineVoxelSpaceBlocksTest.cpp` builds a voxel space with ~129 000 particles of 7 shapes (1 voxel ... sphere of 20 000 voxels),
8 reactions conserving "mass" (one with a special function), linked pairs of particles, and checks consistency, conservation, pointers,
determinism for 1/2/3/4 threads and continuation between runs.

Build against an existing CMake build directory of `CellEngineProject` (all objects except `CellEngineMain.cpp.o`):

```bash
BUILD=/path/to/build; SRC=/path/to/Cell/CellEngineProject
FLAGS=$(sed -n 's/^CXX_INCLUDES = //p' $BUILD/CMakeFiles/CellEngineProject.dir/flags.make)
c++ -fopenmp -O3 -std=gnu++23 -I$SRC $FLAGS -c tests/CellEngineVoxelSpaceBlocksTest.cpp -o test.o
OBJS=$(tr ' ' '\n' < $BUILD/CMakeFiles/CellEngineProject.dir/link.txt | grep '\.o$' | grep -v CellEngineMain.cpp.o | sed "s|^|$BUILD/|")
LIBS=$(tr ' ' '\n' < $BUILD/CMakeFiles/CellEngineProject.dir/link.txt | grep -v '\.o$' | grep -v '^-o$\|^CellEngineProject$\|/c++$')
c++ -o CellEngineVoxelSpaceBlocksTest test.o $OBJS $LIBS
./CellEngineVoxelSpaceBlocksTest all      # also: diffusion reactions determinism nucleic speed block64 odd determined old big
```

`old` runs the former `FirstSendParticlesForThreads` + `GenerateNStepsOfSimulationForWholeCellSpaceInThreads` + gather for comparison.
