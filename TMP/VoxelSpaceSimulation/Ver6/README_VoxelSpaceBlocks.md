# CellEngine – parallel voxel simulation in colored blocks (C++ threads only) – v6

Base: branch `FullAtomSimulation`, commit `05f41e8` (your commit with v5 integrated).

## New in v6: refactoring and renaming of "Run" to "Execution"

Nothing in the behaviour of the simulation changed - all 17 fingerprints of the tests are bit-identical to v5 and the speed is the same.

* **Refactoring:** 18 long functions which I created or corrected were split into 91 new methods with descriptive names, as in the example
  accepted in our conversation. The longest function had 198 lines and has 57 lines of calls now; the longest new method has 38 lines.
  Every new method has a comment `[VOXEL THREADS 2026-12] NEW (refactoring): ...`; the `FIX (ERROR n OF 5)` comments stayed with their code.
  New methods have no `try / CATCH` of their own - an exception goes to the `CATCH` of the function which calls them, exactly as before.
* **Renaming:** every name of a function or variable of mine with the word "Run" has "Execution" now (`ExecutionStatistics`,
  `NumberOfStepsInExecution`, `GetStatisticsOfLastExecutionInVoxelSpaceBlocks`, `ExecuteWorkerThreadForVoxelSpaceBlocks`, ...), also in
  `CellEngineVoxelSpaceBlocksForThreads.h`, where nothing else changed. Your own names with "Run" (`FirstDiffusionStepStampOfCurrentRun`,
  `RunSteps`, `RunOnAllThreads`, ...) are not changed. Comments and the texts of the menu were changed in the same way.

`CHANGES.md` has the table of all split functions (lines before and after) and the table of all renamed names.

## Time statistics - own object of every thread (v5)

The fix of error 5:

* `CellEngineSimulationExecutionMeasureTimeStatisticsData.h` is the class from GitHub again (plain durations, no atomic operations). The global object is
  `thread_local`: every thread has its own object and adds to it with plain additions, without any synchronization. One thread - also full atom
  simulation and MPI processes - works exactly as in GitHub. New function `AddMeasureTime` adds the times of another object.
* The parallel algorithm of voxel space blocks: every worker thread hands over its object when it finishes, the thread which started the run joins them
  in one sum, adds it to its own object and prints it with the statistics of the run (option "Print statistics").
* Your former functions in threads (START / MAKE / GATHER, also full atom in threads) do not join the times of their threads - they never printed them
  (before v4 these times were added to the one global object with lost additions). They can be joined in the same way if needed.

## Fixes of the 5 errors of the former code (v4)

Everything from v3 is kept (the parallel algorithm, all comments, the GUI buttons). Every fix is marked in the code with
`[VOXEL THREADS 2026-12] FIX (ERROR n OF 5 - ...)` and shows the former code after `Before:` - search for `ERROR 1 OF 5` ... `ERROR 5 OF 5`.

| error | fix | effect on results |
|---|---|---|
| 1 - a found particle was counted twice (`UpdateNucleotides == true`) | counted once (`CellEngineChemicalReactionsInSimulationSpace.cpp`) | e.g. A + A is not "possible" with one A any more - possible reactions are drawn more often |
| 2 - `SizeYParam` used as the size in Z of the searched space | `SizeZParam` (same file) | different only for non-cubic searched spaces |
| 3 - determined mode: `Centers[CenterIndex]` read past the end (more products than removed reactants) | such a product is placed in a random free position in the sector (`CellEngineSimulationSpace.cpp`) | reactions like C -> A + B are well defined in the determined mode |
| 4 - a cancelled reaction restored reactants with old links (one-sided / dangling pointers) | links of reactants and partners saved before the erase and restored exactly (`CellEngineChemicalReactionsInBasicSimulationSpace.h/.cpp`, `CellEngineSimulationSpace.cpp`) | cancelled reactions leave DNA chains, paired nucleotides and linked particles exactly as before |
| 5 - one global object of time statistics written by all threads (data race) | v5: `thread_local` - own object of every thread, plain additions; the parallel algorithm joins the objects of its threads (`CellEngineSimulationExecutionMeasureTimeStatisticsData.h`) | none on the model - printed times are correct |

Two small additional fixes found while testing: a null entry in a partner's list crashed `DeleteLinkedParticlesPointersList`
(`CellEngineNucleicAcidsBasicOperations.h`), and `NumberOfAllParticlesInMPISimulation` was not initialized - the log showed a random number
"NUMBER OF ALL PARTICLES BEFORE SIMULATION" at the start of every run in threads (`CellEngineBasicParallelTasksExecutionData.h`).

Results can differ from runs before v4 - this is expected: error 1 matters where a reaction needs 2 or more particles of one kind and only one
is near (rare kinds), error 3 only in the determined mode, error 4 only for cancelled reactions of linked particles. In the test model (dense
populations, random placement) the results were bit-identical to v3. ThreadSanitizer without suppressions: 0 warnings.
`CHANGES.md` has the details and the line numbers.

## Running the new algorithm from the GUI (v3)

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

Every file in `CellEngineProject/` of this archive contains changes (13 files changed against your commit 05f41e8);
files which are not in the archive were not changed. Every changed place is marked with a comment `[VOXEL THREADS 2026-12]` followed by
`NEW:` (new code), `FIX:` (bug fix, the comment shows the former code after `Before:`) or `CHANGED:`.

* `CHANGES.md` - what is new in v6, v5 and v4, list of all files and all marked places with line numbers,
* `Changes.html` - side-by-side comparison with the original files (open in a browser),
* `CellEngine_VoxelSpaceBlocks_05f41e8.patch` - all changes of this package against your commit 05f41e8 (only refactoring and renaming),
* `grep -rn "VOXEL THREADS 2026-12" CellEngineProject` or CLion *Find in Path* (Ctrl+Shift+F) - all marked places in the code.

## Apply

On your commit `05f41e8`:

```bash
cd Cell
git apply CellEngine_VoxelSpaceBlocks_05f41e8.patch
```

Or copy the 13 files from `CellEngineProject/` of this archive over yours (no new file, nothing to add to CMakeLists.txt).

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
determinism for 1/2/3/4 threads and continuation between runs. Mode `fixes`: 8 unit tests of the fixes of the 5 errors - each of them
fails when its fix is removed (checked for errors 1, 2, 4 and the join of error 5). Mode `determined` is part of `all` now (with linked particles and with reactions
with more products than reactants). Mode `imgui`: it draws the menu without a window and a GPU,
clicks MAKE N STEPS, the checkbox "Gather particles after every run" (off), SEND, MAKE N STEPS, GATHER, the checkbox (on again) and CHECK CONSISTENCY
through ImGui input events (as the GLFW backend gives them) and checks the result of every click; frames are saved as `imgui_menu_*.ppm`.
`all` includes `imgui`.

Build against an existing CMake build directory of `CellEngineProject` (all objects except `CellEngineMain.cpp.o`):

```bash
tests/build_test.sh /path/to/Cell/CellEngineProject /path/to/build
tests/out/CellEngineVoxelSpaceBlocksTest all      # also: fixes imgui diffusion reactions determinism nucleic speed block64 odd determined old big
```

`old` runs the former `FirstSendParticlesForThreads` + `GenerateNStepsOfSimulationForWholeCellSpaceInThreads` + gather for comparison.
`tests/TestResults_2cores.txt` is the output of `all` on the 2-core machine where the package was made (46 checks, all passed).
