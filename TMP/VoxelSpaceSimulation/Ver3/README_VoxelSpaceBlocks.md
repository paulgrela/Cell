# CellEngine – parallel voxel simulation in colored blocks (C++ threads only) – v3

Base: branch `FullAtomSimulation`, commit `b3c62df`.

## New in v3: running the new algorithm from the GUI

The new controls are in `CellEngineImGuiMenu.h`, in `SimulationsVoxelSimulationSpaceParametersMenu` (header **SIMULATIONS VOXEL SPACE**),
directly below the former buttons START / MAKE / GATHER / MAKE FULL N STEPS ... IN THREADS, which are not changed.
They are drawn by the new function `VoxelSpaceBlocksSimulationMenu(StringLength, IDButton)` - one call line in the menu.
`ImGuiMenu_VoxelSpaceBlocks.png` shows how the menu looks after a run and a consistency check, `ImGuiMenu_VoxelSpaceBlocks_ParticlesInBlocks.png`
shows the warning while particles are in the blocks (frames drawn by the test program, window 560 pixels wide as in `imgui.ini`, default dark style).

How to test it:

1. Load the cell as usual (voxel simulation space).
2. Set **Num Of Steps Outside** and **Num Of Steps Inside** (number of steps = outside x inside) and **Type Of Simulation** at the top of the menu.
3. Optionally: **Threads** (0 = all thread objects = NumberOfX x Y x ZParallelTasksInSimulation from the configuration),
   **Block** (0 = reaction sector), **Seed** (0 = random; the same seed and block give the same result for any number of threads).
4. Press **MAKE N STEPS IN VOXEL SPACE BLOCKS IN THREADS (NEW)**. This one button does everything: it sends the particles to the blocks,
   makes all steps and gathers the particles back, so the cell is drawn as before. The statistics of the run appear below the buttons
   (and in the log when "Print statistics" is checked).
5. Press **CHECK CONSISTENCY OF VOXEL SPACE AND PARTICLES (NEW)** - the result is shown below the button ("0 errors" in green) and the details are in the log.

For many runs one after another, uncheck **Gather particles after every run**: the particles then stay in the blocks between runs
(no sending and gathering) and the main container is empty, so nothing is drawn. Press **GATHER PARTICLES FROM VOXEL SPACE BLOCKS (NEW)** to draw them.
**SEND PARTICLES TO VOXEL SPACE BLOCKS (NEW)** is optional - MAKE N STEPS sends the particles by itself.

Do not mix the new buttons with the former ones:

* the former START copies particles to the objects of threads and the former GATHER replaces the main container with these copies -
  after the former START, press the former GATHER before using the new buttons;
* after SEND (NEW), or a run with "Gather particles after every run" unchecked, press GATHER (NEW) before the other buttons
  (saving to a file, the former buttons, generators of particles) - the menu shows a yellow warning while the particles are in the blocks.

As with the former buttons, the window does not respond during a run (the simulation runs inside the button's function).

If in your local file the former three buttons are in another function (e.g. `ReactionsVoxelSimulationSpaceParametersMenu`),
move the line `VoxelSpaceBlocksSimulationMenu(StringLength, IDButton);` below them - it needs only `StringLength` and the `int IDButton` of that function.

## Where are the changes

Every file in `CellEngineProject/` of this archive contains changes (15 changed files + 1 new file `CellEngineVoxelSpaceBlocksForThreads.h`);
files which are not in the archive were not changed. Every changed place is marked with a comment `[VOXEL THREADS 2026-12]` followed by
`NEW:` (new code), `FIX:` (bug fix, the comment shows the former code after `Before:`) or `CHANGED:`.

* `CHANGES.md` - what is new in v3, list of all files and all marked places with line numbers,
* `Changes.html` - side-by-side comparison with the original files (open in a browser),
* `CellEngine_VoxelSpaceBlocks_v2_to_v3.patch` - only the changes since the previous package (2 files),
* `grep -rn "VOXEL THREADS 2026-12" CellEngineProject` or CLion *Find in Path* (Ctrl+Shift+F) - all marked places in the code.

## Apply

On a clean `b3c62df`:

```bash
cd Cell
git apply CellEngine_VoxelSpaceBlocks_b3c62df.patch
```

If v2 is already applied (files of the previous package): `git apply CellEngine_VoxelSpaceBlocks_v2_to_v3.patch`, or copy only
`CellEngineImGuiMenu.h` and `CellEngineSimulationParallelTasksExecutionManager.h`.

Or copy the files from `CellEngineProject/` of this archive over yours (one new file: `CellEngineVoxelSpaceBlocksForThreads.h`, header only - nothing to add to CMakeLists.txt).

## Use from code

```cpp
auto& Space = *CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer;

Space.VoxelSpaceBlocksOptions.NumberOfWorkerThreads = 0;   // 0 = all thread objects (NumberOfX*Y*ZParallelTasksInSimulation)
Space.VoxelSpaceBlocksOptions.Seed = 0;                    // != 0 -> identical result for any number of threads
Space.GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(NumberOfSteps);
Space.CheckConsistencyOfVoxelSpaceAndParticles(true);      // debug check of voxels vs particles
```

Thread objects must exist (`CreateSimulationSpaceForParallelExecution`, done in `SetStartValues`); the number of workers is at most the number of thread objects.
Run with `numactl --interleave=all` on a multi-socket machine.

## Options (`VoxelSpaceBlocksParallelExecutionOptions`)

| option | default | in the menu | meaning |
|---|---|---|---|
| `NumberOfWorkerThreads` | 0 | Threads | 0 = all thread objects |
| `MinimalSizeOfBlock` | 0 | Block | 0 = reaction sector (32); block is a multiple of the sector, halo = block / 2 |
| `Seed` | 0 | Seed | 0 = random seed |
| `NucleicAcidsAndLinkedParticlesReactionsInSerialPhase` | true | DNA, RNA, linked, special reactions in serial phase | DNA/RNA, linked particles and reactions with special functions react in the serial phase |
| `GatherParticlesToMainContainerAfterRun` | true | Gather particles after every run | false = particles stay in blocks for the next run (faster, main container empty) |
| `PinWorkerThreadsToCPUs` | true | Pin threads to CPUs | uses `CellEngineThreadPinning` |
| `JoinReactionsStatisticsAfterRun` | true | Join reactions statistics after every run | adds `SavedReactionsMap` of workers to the main object and clears them |
| `CheckConsistencyOfVoxelSpaceAfterRun` | false | Check consistency after every run | debug, O(size of space) |
| `PrintStatistics` | true | Print statistics of every run to log | one summary in the log after every run |

## Test program (headless, Linux)

`tests/CellEngineVoxelSpaceBlocksTest.cpp` builds a voxel space with ~129 000 particles of 7 shapes (1 voxel ... sphere of 20 000 voxels),
8 reactions conserving "mass" (one with a special function), linked pairs of particles, and checks consistency, conservation, pointers,
determinism for 1/2/3/4 threads and continuation between runs. New mode `imgui`: it draws the menu without a window and a GPU,
clicks MAKE N STEPS, the checkbox "Gather particles after every run" (off), SEND, MAKE N STEPS, GATHER, the checkbox (on again) and CHECK CONSISTENCY
through ImGui input events (as the GLFW backend gives them) and checks the result of every click; frames are saved as `imgui_menu_*.ppm`.
`all` includes `imgui`.

Build against an existing CMake build directory of `CellEngineProject` (all objects except `CellEngineMain.cpp.o`):

```bash
tests/build_test.sh /path/to/Cell/CellEngineProject /path/to/build
tests/out/CellEngineVoxelSpaceBlocksTest all      # also: imgui diffusion reactions determinism nucleic speed block64 odd determined old big
```

`old` runs the former `FirstSendParticlesForThreads` + `GenerateNStepsOfSimulationForWholeCellSpaceInThreads` + gather for comparison.
`tests/TestResults_2cores.txt` is the output of `all` on the 2-core machine where the package was made.
