# Refactoring and renaming against branch FullAtomSimulation, commit 05f41e8

13 changed files. Every file in `CellEngineProject/` of this archive contains changes - files which are not in the archive were not changed.

## What is new in this version (v6, 19 Dec 2026) - refactoring and renaming

Base: commit `05f41e8` of branch `FullAtomSimulation` (your commit with v5 integrated). Nothing in the behaviour of the simulation changed -
all 17 fingerprints of the tests are bit-identical to v5 and the speed is the same (see "Checks" below).

### 1. Refactoring - long functions split into methods with descriptive names

Every function which I created or corrected and which was long is now a short function which calls new methods, as in the example accepted in our conversation.
**18 long functions** were split into **91 new methods** (nested where it helps: a method calls its own submethods). Every new method has a comment
`[VOXEL THREADS 2026-12] NEW (refactoring): ...` saying what it does; the `FIX (ERROR n OF 5)` comments stayed with the code they explain.

| function | lines before | lines now |
|---|---|---|
| `GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads` | 198 | 57 (only calls) |
| `ProcessVoxelSpaceBlockInBlocksPhase` | 125 | 21 |
| `VoxelSpaceBlocksSimulationMenu` (ImGui) | 101 | 25 |
| `PrepareVoxelSpaceBlocksForThreads` | 94 | 32 |
| `PrepareRequiredLevelsOfChemicalReactionsForVoxelSpaceBlocks` | 92 | 6 |
| `CheckConsistencyOfVoxelSpaceAndParticles` | 90 | 32 |
| `ProcessDeferredWorkOfVoxelSpaceBlock` | 83 | 5 |
| `MakeChemicalReaction` | 69 | 48 |
| `SendParticlesFromMainContainerToVoxelSpaceBlocks` | 61 | 21 |
| `ExecuteCompletionOfStageInVoxelSpaceBlocks` | 59 | 18 |
| `ExecuteWorkerThreadForVoxelSpaceBlocks` | 59 | 31 |
| `ComputeFingerprintOfVoxelSpaceAndParticles` | 59 | 27 |
| `UpdateFoundNucleotidesForFoundParticlesInProximity` | 53 | 17 |
| `CancelChemicalReaction` | 50 | 25 |
| `GatherParticlesFromVoxelSpaceBlocksToMainContainer` | 49 | 24 |
| `MigrateParticlesOfVoxelSpaceBlockPass1ExtractLeavingParticles` | 42 | 22 |
| `RestoreLinksOfParticlesAfterCancelledReaction` | 37 | 17 |
| `EraseParticleChosenForReactionAndGetCentersForNewProductsOfReaction` | 38 | 27 |

Other changes of the same refactoring:

* the structure `RestoreWorkersSimulationSpacesAfterExecution` (the guard of the indexes of parallel tasks) was moved outside the function, before it,
* duplicated code became one method used in several places: `ClearDeferredWorkOfVoxelSpaceBlock` (block phase and preparation of an execution),
  `MoveParticleInDiffusionInsideVoxelSpaceBlock` (normal and deferred diffusion), `ExecuteSerialPhaseAndSwitchToMigrationInVoxelSpaceBlocks` (two places
  of the completion of a stage), `GetIndexOfListOfDeferredWorkForLevel` and `MarkThatDeferredWorkExistsForLevel` (reactions and diffusion),
  `ForEveryParticleInMainContainerAndInVoxelSpaceBlocks` (debug check and fingerprint),
* new methods do not have their own `try / CATCH`: an exception goes to the `CATCH` of the function which calls them, exactly as before the refactoring.
  A `CATCH` in every method would swallow errors and let the execution continue in a broken state,
* no change of speed: all new methods are in the same file as the function which calls them, objects are passed by reference, nothing is copied.
  See the measurements in "Checks".

### 2. Renaming: "Run" -> "Execution"

Every name of a function and of a variable which I created and which contained the word "Run" has "Execution" now, in all files (also in
`CellEngineVoxelSpaceBlocksForThreads.h`, where nothing else changed). Your own `FirstDiffusionStepStampOfCurrentRun` and all your other names
with "Run" (`RunSteps`, `RunOnAllThreads`, ...) are NOT changed.

| before (v5) | now (v6) |
|---|---|
| `VoxelSpaceBlocksRunStatistics` | `VoxelSpaceBlocksExecutionStatistics` |
| `RunStatistics` | `ExecutionStatistics` |
| `RunWorkerThreadForVoxelSpaceBlocks` | `ExecuteWorkerThreadForVoxelSpaceBlocks` (verb - "ExecutionWorkerThread..." would not be English) |
| `GetStatisticsOfLastRunInVoxelSpaceBlocks` | `GetStatisticsOfLastExecutionInVoxelSpaceBlocks` |
| `NumberOfStepsInRun` | `NumberOfStepsInExecution` |
| `CurrentStepInRun` | `CurrentStepInExecution` |
| `NumberOfParticlesBeforeRun` / `NumberOfParticlesAfterRun` | `NumberOfParticlesBeforeExecution` / `NumberOfParticlesAfterExecution` |
| `GatherParticlesToMainContainerAfterRun` | `GatherParticlesToMainContainerAfterExecution` |
| `JoinReactionsStatisticsAfterRun` | `JoinReactionsStatisticsAfterExecution` |
| `CheckConsistencyOfVoxelSpaceAfterRun` | `CheckConsistencyOfVoxelSpaceAfterExecution` |
| `RestoreWorkersSimulationSpacesAfterRun` (+ `...Object`) | `RestoreWorkersSimulationSpacesAfterExecution` (+ `...Object`) |
| `MeasureTimeStatisticsOfRun` | `MeasureTimeStatisticsOfExecution` |

The word "run" in comments and in the texts of the ImGui menu ("LAST RUN:" -> "LAST EXECUTION:", "after every run" -> "after every execution")
was changed in the same way, so the comments match the names.

### Checks

* the whole project builds without errors and without new warnings,
* all 46 checks of the tests pass (modes: fixes, imgui, diffusion, reactions, determinism, nucleic, speed, block64, odd, determined, old),
* **all 17 fingerprints of simulations are bit-identical to v5** - the refactoring and the renaming changed nothing in the results,
* speed (256^3, ~129 000 particles, median of 5 alternating measurements on a 2-core machine): 1 thread v5 171.7 ms/step, v6 169.1 ms/step;
  2 threads v5 93.3 ms/step, v6 91.1 ms/step - no slowdown (the difference is smaller than the variation between measurements),
* ThreadSanitizer (whole project with -fsanitize=thread) without any suppressions: 0 warnings,
* the ImGui menu was drawn and its buttons and checkboxes clicked in the headless test - 8 checks of the menu pass.

## Time statistics - own object of every thread (v5)

The fix of error 5, unchanged in v6 (only the names and the comments got "Execution" in place of "Run"):

* `CellEngineSimulationExecutionMeasureTimeStatisticsData.h` - back to the class from GitHub (plain durations, no atomic operations).
  The global object is `thread_local`: every thread has its own object and adds to it with plain additions, without any synchronization.
  One thread - also full atom simulation and MPI processes - works exactly as in GitHub. New function `AddMeasureTime` adds the times of another object.
* the parallel algorithm of voxel space blocks: every worker thread hands over its object when it finishes (`VoxelSpaceBlocksWorkerData::MeasureTimeStatisticsOfThread`),
  the thread which started the execution joins them in one sum, adds it to its own object and prints it with the statistics of the run.
* your former functions in threads (START / MAKE / GATHER, also full atom in threads): the times measured in their threads are not joined - they were never
  printed by an execution in threads (before v4 they were added to the one global object with lost additions). They can be joined in the same way if needed.
* tests: 2 tests of error 5 - 8 threads with own objects joined exactly; an execution of the parallel algorithm adds the times of its 4 worker threads
  to the object of the thread which started it (this test fails when the join is removed - checked).

## Fixes of the 5 errors of the former code (v4)

Everything from v3 is kept: the parallel algorithm in colored blocks, all comments and the GUI buttons in `CellEngineImGuiMenu.h`.
Added: fixes of the 5 errors (search for `ERROR 1 OF 5` ... `ERROR 5 OF 5`) and 2 small additional fixes found while testing them.
Line numbers below are of the original files (b3c62df).

| error | where in b3c62df | what was wrong | fix | effect on results |
|---|---|---|---|---|
| 1 | `CellEngineChemicalReactionsInSimulationSpace.cpp:137` | with `UpdateNucleotides == true` a found particle was counted twice (here and at line 157) | the counting at line 137 removed | `IsChemicalReactionPossible` no longer accepts e.g. A + A with one A found - fewer wasted draws, possible reactions drawn more often |
| 2 | `CellEngineChemicalReactionsInSimulationSpace.cpp:177` | `SizeYParam` passed as the size in Z of the searched space | `SizeZParam` | different only for non-cubic searched spaces (electric diffusion around particles with different Y and Z sizes, non-cubic sectors) |
| 3 | `CellEngineSimulationSpace.cpp:271` (called at 392) | determined mode: `Centers[CenterIndex]` read past the end when a reaction has more products than removed reactants (undefined behaviour) | a product without its reactant is placed in a random free position in the sector | reactions like C -> A + B in the determined mode are well defined |
| 4 | `CellEngineChemicalReactionsInBasicSimulationSpace.cpp:26`, `CellEngineSimulationSpace.cpp:255` | a cancelled reaction put the reactants back with their old links - one-sided or dangling pointers | links of the reactants and of their partners are saved before the erase and restored exactly (order and null entries of lists too) | cancelled reactions do not change DNA chains, paired nucleotides or linked particles any more (no dangling pointers) |
| 5 | `CellEngineSimulationExecutionMeasureTimeStatisticsData.h:42` | one global object of time statistics, added with `+=` from all threads (data race) | v5: `thread_local` - own object of every thread, plain additions; the parallel algorithm joins the objects of its threads after they finish | none on the model - printed times are correct |
| additional | `CellEngineNucleicAcidsBasicOperations.h:177` | `DeleteLinkedParticlesPointersList` dereferenced a null entry in the list of a partner (crash, found by the new test of error 4) | null check | none (no crash) |
| additional | `CellEngineBasicParallelTasksExecutionData.h:151` | `NumberOfAllParticlesInMPISimulation` not initialized - random number in the log at the start of every run in threads | `= 0` | none (log only) |

In the new algorithm (`CellEngineSimulationParallelTasksExecutionManager.cpp/.h`) the level of a reaction (blocks / super blocks / serial phase) is now computed
with the placement of every product, because of the fix of error 3.

Results of simulations can differ from runs before v4 - this is expected: error 1 matters where a reaction needs 2 or more particles of one kind
and only one is near (rare kinds), error 3 only in the determined mode, error 4 only for cancelled reactions of linked particles. In the test model
(dense populations, random placement) the results were bit-identical to v3. The `Before:` part of every comment shows the former code.

ThreadSanitizer (whole project built with -fsanitize=thread) without any suppressions: 0 warnings in the modes `fixes`, `reactions` and `nucleic`
(v3 needed a suppression for the race on the time statistics - error 5) - checked again for v5.

Tests (`tests/`): new mode `fixes` - 8 unit tests of the fixes (each of them fails when its fix is removed - checked for errors 1, 2, 4 and the join of error 5);
the mode `determined` is now part of `all`, with linked particles and with reactions with more products than reactants.

## How to find the changes

* Every changed place has a comment with the marker **`[VOXEL THREADS 2026-12]`**:
  * `NEW:` new code (functions, members, includes, buttons, the new file),
  * `FIX:` bug fix in existing code - the comment shows the former code after `Before:`,
  * `CHANGED:` small change of existing code (e.g. `private:` -> `protected:`).
* Search for the marker: `grep -rn "VOXEL THREADS 2026-12" CellEngineProject` or in CLion *Edit > Find > Find in Path* (Ctrl+Shift+F).
* Exact changed lines: `CellEngine_VoxelSpaceBlocks_05f41e8.patch` (lines starting with `+` were added, with `-` removed; `@@ -a,b +c,d @@` gives the line numbers before and after), or `Changes.html` (side by side, open in a browser).
* All changes of this package against your commit 05f41e8: `CellEngine_VoxelSpaceBlocks_05f41e8.patch` (only the refactoring and the renaming).
* After `git apply CellEngine_VoxelSpaceBlocks_05f41e8.patch`: `git diff` or in CLion *Git > Commit* window - every changed line is highlighted.

## Files

| file | lines added / removed | what changed |
|---|---|---|
| `CellEngineChemicalReactionsInBasicSimulationSpace.cpp` | +65 / -33 | v6 REFACTORING: RestoreLinksOfParticlesAfterCancelledReaction 37 -> 17 lines, 4 new methods. FIX: backup of an erased reactant is a copy, not std::move (std::move emptied ListOfVoxels, so voxels of erased reactants were never cleared - "ghost voxels" after every reaction). v4 FIX (ERROR 4 OF 5): links of the reactant and of its partners are saved before the erase; 2 new functions at the end save and restore them. |
| `CellEngineChemicalReactionsInBasicSimulationSpace.h` | +4 / -0 | v6 REFACTORING: declarations of the new methods. v4 FIX (ERROR 4 OF 5): struct LinksOfParticleBeforeReaction, member LinksOfParticlesBeforeReaction and declarations of SaveLinksOfParticleBeforeReaction / RestoreLinksOfParticlesAfterCancelledReaction. |
| `CellEngineChemicalReactionsInSimulationSpace.cpp` | +56 / -39 | v6 REFACTORING: UpdateFoundNucleotidesForFoundParticlesInProximity 53 -> 17 lines, 3 new methods. v4 FIX (ERROR 1 OF 5): a found particle was counted twice when UpdateNucleotides == true (second counting removed); v4 FIX (ERROR 2 OF 5): SizeZParam instead of SizeYParam as the size in Z of the searched space. |
| `CellEngineChemicalReactionsInSimulationSpace.h` | +4 / -0 | v6 REFACTORING: declarations of the new methods. NEW: virtual RestoreSpaceForParticle (empty here; full atom space has no voxels). |
| `CellEngineImGuiMenu.h` | +124 / -84 | v6 REFACTORING: VoxelSpaceBlocksSimulationMenu 101 -> 25 lines, split into 7 new methods (warnings, options, buttons, check button, state of particles, statistics). NEW (v3): function VoxelSpaceBlocksSimulationMenu - group of controls of the new algorithm (threads, block size, seed, 6 options, buttons MAKE N STEPS / SEND / GATHER / CHECK CONSISTENCY (NEW), state of particles, statistics of the last run), called in SimulationsVoxelSimulationSpaceParametersMenu below the former buttons, which are not changed. |
| `CellEngineSimulationExecutionMeasureTimeStatisticsData.h` | +2 / -2 | v5 FIX (ERROR 5 OF 5): the global object of time statistics is thread_local - every thread has its own object with plain additions (no synchronization); new function AddMeasureTime joins objects of threads. The class is otherwise unchanged. |
| `CellEngineSimulationParallelTasksExecutionManager.cpp` | +1140 / -704 | v6 REFACTORING: 11 long functions split into 72 new methods with descriptive names (the longest was 198 lines, now the longest is 57 lines of calls); every "Run" in names is now "Execution". NEW: 5 includes at the top and the whole new section at the END of the file (from "BEGIN OF NEW CODE" to "END OF NEW CODE"). All former functions are unchanged. v4: the level of a reaction (blocks / super blocks / serial phase) is computed with the placement of every product (consequence of the fix of ERROR 3 OF 5). v5: worker threads hand over their time statistics when they finish, the run joins them in the object of the thread which started it (AddMeasureTime) and prints them with the statistics of the run. |
| `CellEngineSimulationParallelTasksExecutionManager.h` | +108 / -6 | v6 REFACTORING: declarations of the new methods. NEW: include of the new header, forward declaration, block of new declarations (from "BEGIN OF NEW DECLARATIONS" to "END OF NEW DECLARATIONS"); v3: AreParticlesInVoxelSpaceBlocks() for the ImGui menu; v4: parameter of GetRequiredLevelOfVoxelsExtentInVoxelSpaceBlocks (placement of a product). |
| `CellEngineSimulationSpace.cpp` | +62 / -50 | v6 REFACTORING: MakeChemicalReaction 69 -> 48 and CancelChemicalReaction 50 -> 25 lines, 3 new methods. FIX: CancelChemicalReaction puts the voxels of re-added reactants back into the space. v4 FIX (ERROR 4 OF 5): and restores their links and the links of their partners; v4 FIX (ERROR 3 OF 5): a product without its removed reactant is placed in a random position (was Centers[CenterIndex] read past the end); guard in LogParticleData. |
| `CellEngineSimulationSpace.h` | +5 / -0 | v6 REFACTORING: declarations of the new methods. CHANGED: GetAllPossibleReactionsFromParticlesInProximity private -> protected (one word). |
| `CellEngineVoxelSimulationSpace.cpp` | +30 / -9 | v6 REFACTORING: GenerateOneRandomReactionForVoxelSpaceBlockSector split, 2 new methods. NEW: owner flag of the voxel space; FIX: destructor frees the space only in the owner (was: every thread object); FIX: center of new products; NEW: 6 functions used by worker threads; NEW: exclusive region in GetBoundsForThreadSector; FIX: negative positions in 2 placement checks. |
| `CellEngineVoxelSimulationSpace.h` | +3 / -0 | v6 REFACTORING: declarations of the new methods. NEW: members and declarations of the new functions. |
| `CellEngineVoxelSpaceBlocksForThreads.h` | +18 / -18 | v6: only the renaming of "Run" to "Execution" (VoxelSpaceBlocksExecutionStatistics, NumberOfStepsInExecution, ...) - the structures are not changed. NEW FILE: options, blocks, worker data (v5: with the time statistics of the worker thread), statistics and state of the algorithm. |

## Every marked place (line numbers in the new files)

### CellEngineChemicalReactionsInBasicSimulationSpace.cpp

* line 26: FIX (ERROR 4 OF 5): links of the reactant and of its partners are saved before RemoveParticle cuts them (see CancelChemicalReaction).
* line 32: FIX: COPY, NOT MOVE. Before: ParticlesBackup.emplace_back(std::move(ParticleObjectToBeErased));
* line 44: FIX (ERROR 4 OF 5): links of the particle erased in the current reaction and of all its partners are saved, and the particle is marked as erased -
* line 69: FIX (ERROR 4 OF 5): saves all links of a particle, only the first time in the current reaction - later its links may be already cut
* line 81: FIX (ERROR 4 OF 5): called by CancelChemicalReaction after the erased reactants were put back (at new addresses). Copies in ParticlesBackup
* line 103: FIX (ERROR 4 OF 5): for every reactant erased in the cancelled reaction - its address before the reaction and its address now
* line 119: FIX (ERROR 4 OF 5): address of a particle now - the address of a restored reactant changed, every other address is the same as before the reaction
* line 129: FIX (ERROR 4 OF 5): all links of one particle (Prev, Next, PairedNucleotidePtr and the whole list of linked particles - with the same order

### CellEngineChemicalReactionsInBasicSimulationSpace.h

* line 28: FIX (ERROR 4 OF 5 - cancelled reaction restored reactants with old links): all links of one particle as they were before the reaction
* line 50: FIX (ERROR 4 OF 5): links of particles changed by erasing reactants of the current reaction (first state of every particle),

### CellEngineChemicalReactionsInSimulationSpace.cpp

* line 91: NEW (refactoring): nucleotides of DNA or RNA with a free ending (no next or no previous nucleotide) found in proximity
* line 105: NEW (refactoring): free nucleotides and nucleotides of RNA found in proximity - with RNA in one particle an RNA particle is recognized
* line 135: NEW (refactoring): transfer RNA found in proximity - charged with an amino acid or uncharged
* line 154: FIX (ERROR 1 OF 5 - particle kind counted twice): this function is called only from SaveParticleFoundInProximity,
* line 197: FIX (ERROR 2 OF 5 - SizeY instead of SizeZ): the size of the searched space in Z was SizeYParam

### CellEngineChemicalReactionsInSimulationSpace.h

* line 13: NEW: puts the voxels of a particle back into the space - called by CancelChemicalReaction for every reactant put back into the container
* line 22: NEW (refactoring): parts of UpdateFoundNucleotidesForFoundParticlesInProximity

### CellEngineImGuiMenu.h

* line 923: NEW: result of the last check of consistency started from the menu (-1 = not checked since the last execution started from the menu).
* line 932: NEW: title of the group and the warnings - the new buttons must not be mixed with the former buttons of threads, which work on copies of particles
* line 946: NEW: number of threads, minimal size of a block, seed and the options of the algorithm (kept in VoxelSpaceBlocksOptions between frames)
* line 973: NEW: buttons of the algorithm - one button is enough for a normal execution: it sends particles to blocks, makes all steps and gathers them back
* line 994: NEW: button of the debug check of voxels and particles with the number of errors of the last check under it
* line 1008: NEW: warning shown while the particles are in the blocks - then the main container is empty and nothing is drawn
* line 1020: NEW: statistics of the last execution of the algorithm (the same numbers which are printed to the log)
* line 1039: NEW: group of controls of the new parallel simulation of the voxel space in colored blocks (C++ threads, no mutexes).
* line 1115: NEW: controls and buttons of the new parallel simulation of the voxel space in colored blocks (C++ threads, no mutexes),

### CellEngineSimulationExecutionMeasureTimeStatisticsData.h

* line 41: NEW (with FIX of ERROR 5 OF 5): adds times measured by another thread (its own object) - joins statistics of threads in one sum
* line 53: FIX (ERROR 5 OF 5 - global time statistics written from all threads): thread_local - every thread has its own object and adds to it with plain

### CellEngineSimulationParallelTasksExecutionManager.cpp

* line 7: NEW: std::iota, std::accumulate
* line 8: NEW: std::random_device (random seed of an execution)
* line 9: NEW: std::jthread
* line 18: NEW: objects of worker threads are CellEngineVoxelSimulationSpace objects
* line 19: NEW: levels required by chemical reactions
* line 2462: BEGIN OF NEW CODE - everything from here to the end of the file is new
* line 2500: NEW: stages of one step: 0..7 - phases of blocks (one color each), 8..15 - phases of super blocks (only in steps which need them),
* line 2510: NEW: SplitMix64 mixing function - a fast and good hash of 64 bits
* line 2519: NEW: hash of 4 values = counter based random number (always the same for the same seed, step and particle or sector, whichever thread computes it)
* line 2525: NEW: minimal and maximal coordinates of the voxels of a particle
* line 2545: NEW: size of a particle in voxels in every dimension (max - min + 1)
* line 2562: NEW: how far voxels of a new product of a kind can reach from the position chosen for it (decides in which level a reaction can be executed)
* line 2583: NEW (with FIX of ERROR 3 OF 5): is the product number ProductIndex of the reaction placed in a random position in the sector? In the random mode
* line 2599: NEW: SimulationSpaceSectorBounds from integer start (inclusive) and end (exclusive)
* line 2608: NEW: called by std::barrier on one thread when all threads have arrived (before they are released) - see ExecuteCompletionOfStageInVoxelSpaceBlocks
* line 2614: NEW: statistics of the last execution (moves, reactions, deferred work, migrations, times, errors) - e.g. to show in ImGui
* line 2621: NEW: index of the block containing a point (center of a particle), index = (bx * NumberOfBlocksY + by) * NumberOfBlocksZ + bz
* line 2635: NEW: index of the reaction sector inside a block containing a point, or NoSectorInVoxelSpaceBlock when the point is outside of the block
* line 2650: NEW: bounds of one reaction sector of a block (EndPos inclusive as in ActualSimulationSpaceSectorBoundsObject) - products of its reaction are placed in it
* line 2666: NEW: exclusive region of a block = block + halo (block size / 2) in every direction, cut to the space; regions of blocks of one color never overlap
* line 2674: NEW: exclusive region of a super block = super block + halo (super block size / 2), cut to the space
* line 2686: NEW: the whole space as the region - used in the serial phase, when only one thread works
* line 2693: NEW: level in which a particle (or a new product) of a given size can be processed safely: 1 - blocks, 2 - super blocks, 3 - serial phase
* line 2694: CHANGED (with FIX of ERROR 3 OF 5): the last parameter tells directly whether the extent is of a new product placed in a random position
* line 2716: NEW: DNA / RNA or a particle linked with other particles - its reactions may change particles far from the sector
* line 2722: NEW: level required by a particle - by its size, and as a candidate for a reaction also by its links (option NucleicAcidsAndLinkedParticlesReactionsInSerialPhase)
* line 2734: NEW: seed of the random generator for one sector in one step and level - the same whichever thread executes the sector
* line 2741: NEW: random diffusion vector of a particle in the current step - each of 27 vectors from {-1, 0, 1}^3 with the same probability
* line 2752: NEW: saves the reaction of a sector for the super blocks phases (RequiredLevel 2) or for the serial phase (3);
* line 2767: NEW: saves the diffusion move of a too large particle for the super blocks phases (RequiredLevel 2) or for the serial phase (3)
* line 2781: NEW: prepares the simulation space object of a worker thread to process one block (details inside)
* line 2792: NEW: gives the map of particles and the generator of unique ids back to the block and switches off the exclusive region
* line 2800: NEW: sorted unique ids of particles of the block whose centers lie in the given sector = candidates for a reaction in this sector
* line 2813: NEW: reactions are executed in this simulation (type of simulation is not "only diffusion")
* line 2819: NEW: diffusion is executed in this simulation (type of simulation is not "only reactions")
* line 2825: NEW: buffers of reactions and diffusion deferred by this block to super blocks phases and to the serial phase are emptied
* line 2834: NEW: lists of candidates of every sector and the list of particles to diffuse are emptied before the one pass over particles of a block
* line 2848: NEW: level required by the size of one particle of a block (1 - blocks, 2 - super blocks, 3 - serial phase).
* line 2868: NEW: one particle is added as a candidate of the sector of its center and the level required by this sector is raised when necessary
* line 2882: NEW: ONE PASS over particles of the block - sector of every particle, level required by its size (and links), list of particles to diffuse
* line 2903: NEW: one random reaction in one sector of a block (as GenerateOneRandomReactionForSelectedSpace for this sector), deferred when the sector
* line 2939: NEW: CHEMICAL REACTIONS - one random reaction in every sector of the block
* line 2948: NEW: one particle moved by a random vector from {-1, 0, 1}^3 (the same vector for the same particle in the same step, whatever the number of threads)
* line 2960: NEW: DIFFUSION - every particle of the block (existing at the beginning of the step) in order of unique ids
* line 2983: NEW: MAIN WORK OF A THREAD - one block in one phase: one random reaction in every sector of the block, then diffusion of every particle of the block.
* line 3007: NEW: index of the list of deferred work for a level - [0] for the super blocks phases, [1] for the serial phase
* line 3013: NEW: the stages of super blocks phases and the serial phase are executed only when some work was deferred to them in this step
* line 3023: NEW: in the super blocks level - does the deferred sector (its particles now) or the chosen reaction need the serial phase?
* line 3042: NEW: one deferred sector of a block - a reaction drawn again (when no reaction was chosen before) or the chosen reaction executed,
* line 3083: NEW: all sectors of a block deferred to the current level
* line 3095: NEW: all particles of a block whose diffusion was deferred to the current level
* line 3122: NEW: deferred reactions and diffusion of one block - executed in the super blocks phases (CurrentLevel 2) or in the serial phase (3).
* line 3130: NEW: one super block (k x k x k blocks) in a super blocks phase - deferred work of all its blocks with the larger exclusive region of the super block
* line 3149: NEW: serial phase - executed by one thread in the completion function of a barrier, the whole space is its region
* line 3175: NEW: one particle whose center left the block is extracted (as a node, not copied) into the outbox of the direction of its new block,
* line 3198: NEW: particles in the outboxes are sorted by unique id, so pass 2 inserts them in the same order whatever the number of threads
* line 3206: NEW: migration pass 1 (parallel over blocks) - particles whose centers left the block are extracted (as nodes, not copied) into 27 outboxes of the block
* line 3230: NEW: migration pass 2 (parallel over blocks) - the block takes the particles from the outboxes of its 26 neighbors directed to it
* line 3262: NEW: migration of particles which moved further than to a neighbor block (serial, after pass 2)
* line 3291: NEW: random order of colors for the next step and (every 64 steps) order of blocks in phases - the most loaded blocks first
* line 3307: NEW: the serial phase is executed by this one thread and the next stage is the migration
* line 3316: NEW: end of a step - particles which moved further than to a neighbor block are migrated, flags of deferred work are cleared
* line 3334: NEW: next stage of a step: phases of blocks -> (phases of super blocks) -> serial phase -> migration pass 1 -> pass 2 -> next step
* line 3363: NEW: switches the stages of a step - executed by ONE thread after all threads arrived at the barrier and before they are released,
* line 3384: NEW: index of the next work item (block or super block) of the current stage - dynamic scheduling of work items between the threads
* line 3390: NEW: blocks of the color of the current phase, taken one by one from the common atomic counter
* line 3400: NEW: super blocks of the color of the current phase, taken one by one from the common atomic counter
* line 3410: NEW: all blocks of the migration pass 1 (extracting leaving particles), taken one by one from the common atomic counter
* line 3419: NEW: all blocks of the migration pass 2 (inserting arriving particles), taken one by one from the common atomic counter
* line 3428: NEW: work of one thread in the current stage of the step
* line 3443: NEW (with FIX of ERROR 5 OF 5): times measured in this thread (its own thread_local object - plain additions, no synchronization, also
* line 3451: NEW: function of one worker thread - in every stage it takes work items (blocks or super blocks) from the common atomic counter,
* line 3485: NEW: size of one reaction sector in one dimension - from the configuration (0 = 32), never larger than the whole space
* line 3491: NEW: size of a block in one dimension - the smallest multiple of the reaction sector not smaller than MinimalSizeOfBlock of the options
* line 3499: NEW: do the blocks have to be built again? (first execution or changed size of the space, of a block or of a reaction sector)
* line 3507: NEW: before the old blocks are destroyed - their particles go back to the main container (they will be sent to the new blocks)
* line 3524: NEW: sizes, halos and numbers of blocks and of sectors in a block are saved in the state
* line 3541: NEW: one block - its indexes, bounds and generator of unique ids of its products, and its color (parity of its indexes - 8 colors)
* line 3561: NEW: all blocks of the voxel space with their colors - two blocks of the same color never touch, also not at a corner, so their exclusive
* line 3584: NEW: seed of all random choices - taken from the options or drawn once; the counter of steps starts from 0 with a new seed
* line 3597: NEW: one data object per worker thread, with buffers for all sectors of one block
* line 3613: NEW: geometry of blocks (size = multiple of reaction sector, halo = size / 2), blocks with colors and generators of unique ids, seed,
* line 3648: NEW: halo needed by a product of a reaction - a product placed in a random position of the sector spreads from its corner, a product placed
* line 3650: CHANGED (with FIX of ERROR 3 OF 5): computed by the placement of this product, because in the determined mode a product without its removed
* line 3657: NEW: the largest halo needed by any product of any reaction, in every dimension
* line 3675: NEW: number of blocks in a super block in every dimension - the smallest number (at least 2) whose halo is large enough for the largest
* line 3693: NEW: super blocks of BlocksInSuperBlock^3 blocks with halo = half of a super block, every block gets its super block, again 8 colors
* line 3725: NEW: does this reaction have to be executed in the serial phase because of the option for nucleic acids, linked particles and special functions?
* line 3745: NEW: level required by one reaction - by its kinds of particles and by the sizes of its products (a product of an unknown kind goes to the serial phase)
* line 3750: CHANGED (with FIX of ERROR 3 OF 5): placement of every product decided separately (IsProductPlacedInRandomPositionForVoxelSpaceBlocks)
* line 3765: NEW: level required by every chemical reaction - products which do not fit into the exclusive region of a block, and (option) nucleic acids or special functions
* line 3776: NEW: size of super blocks (from the largest particles and products) and the level required by every chemical reaction
* line 3784: NEW: the largest sizes of existing particles decide the size of super blocks - every particle sent to a block is measured
* line 3797: NEW: unique ids which already exist must never be created again by the generators of blocks - the counter of the prefix of this unique id
* line 3817: NEW: one particle (as a node taken out of the main container) is put into the block of its center, or kept aside when it is not a real particle
* line 3848: NEW (replaces FirstSendParticlesForThreads for this algorithm): moves particles from the main container to maps of blocks by their centers -
* line 3872: NEW: particles of one block are moved (as nodes, not copied) to the main container; particles whose unique ids are already there are kept aside.
* line 3895: NEW: particles which were not in any block (without voxels or with wrong unique ids) are put back into the main container;
* line 3915: NEW (replaces GatherParticlesFromThreadsToParticlesInMainThread for this algorithm): moves particles from blocks back to the main container
* line 3942: NEW: the same as below with number of steps = outside * inside (as in the former functions and the ImGui fields)
* line 3948: NEW (moved outside GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads in the refactoring): object of thread with index 0 would use the main container
* line 3965: NEW: the main voxel simulation space object from which an execution may be started, nullptr when an execution is not possible (with the reason in the log)
* line 3984: NEW: simulation space objects of threads (CreateSimulationSpaceForParallelExecution) used as workers - one object per thread,
* line 4000: NEW: statistics of the execution start empty and get the parameters of the execution and the geometry of blocks
* line 4014: NEW: number of all particles kept in the blocks (with the particles which could not be put into a block)
* line 4026: NEW: particles are sent from the main container to the blocks and the time of sending is saved in the statistics of the execution
* line 4034: NEW: every worker gets the index of a parallel task 1, 2, ... (the former indexes are saved for the guard) and the object
* line 4047: NEW: buffers of reactions and diffusion deferred to super blocks phases and to the serial phase are emptied before the execution
* line 4054: NEW: counters of steps and stages, atomic variables of the work given to threads and the order of colors of the first step
* line 4069: NEW: worker threads (pinned to CPUs when the option is set) execute all steps and the destructor of jthread waits for all of them
* line 4094: NEW: all steps of the execution done by the worker threads - indexes of parallel tasks of the workers, buffers of deferred work and the state
* line 4109: NEW: counters of all worker threads added to the statistics of the execution and the number of particles counted after the execution
* line 4133: NEW (with FIX of ERROR 5 OF 5): times measured by the worker threads in their own objects joined in one sum (and zeroed, so they are never added twice)
* line 4147: NEW: counters of reactions of workers (NumberOfExecutedReactions, ...) and counters of diffusion are added to the main object as in the former threads version
* line 4158: NEW: statistics of reactions saved by workers go to the current step of statistics of the main object (and are cleared, so they are never added twice)
* line 4179: NEW: particles are gathered from the blocks to the main container and the time of gathering is saved in the statistics of the execution
* line 4187: NEW: summary of the execution in the log - parameters, particles, moves, reactions, deferred work, times and measured times of the threads
* line 4196: NEW (with FIX of ERROR 5 OF 5): measured times of this execution - sums of all worker threads
* line 4200: NEW: MAIN FUNCTION - N steps of simulation (chemical reactions and diffusion) of the whole voxel space in colored blocks with C++ threads.
* line 4238: NEW (with FIX of ERROR 5 OF 5): times measured by the worker threads joined in one sum and added to the object of time statistics
* line 4260: NEW: number of threads of a parallel scan of the whole voxel space (debug check and fingerprint) - all CPUs of the machine
* line 4266: NEW: one particle of the debug check - key of the map, unique id used twice, voxels outside the space or not containing the unique id of the particle,
* line 4302: NEW: every not empty voxel must belong to an existing particle (no "ghost voxels") - parallel scan of the whole space, every thread takes
* line 4334: NEW: debug check - every voxel of every particle contains its unique id, every not empty voxel belongs to an existing particle,
* line 4369: NEW: hash of one particle - its unique id, its kind and the hash of its voxels (independent of the order of voxels in the list)
* line 4379: NEW: sum of hashes of all not empty voxels of the space - parallel scan, every thread takes every NumberOfThreadsForScan-th plane of X
* line 4404: NEW: hash of the whole state (particles and voxels) independent of the order in containers - to compare results of executions with different numbers of threads
* line 4433: END OF NEW CODE - parallel execution of the voxel space in colored blocks

### CellEngineSimulationParallelTasksExecutionManager.h

* line 10: NEW: options, blocks and state of the parallel execution in colored blocks
* line 13: NEW: forward declaration for the functions of worker threads
* line 114: BEGIN OF NEW DECLARATIONS - parallel execution of the voxel space with C++ threads in COLORED BLOCKS
* line 122: NEW (refactoring): parts of SendParticlesFromMainContainerToVoxelSpaceBlocks and of GatherParticlesFromVoxelSpaceBlocksToMainContainer
* line 133: NEW (refactoring): parts of CheckConsistencyOfVoxelSpaceAndParticles and of ComputeFingerprintOfVoxelSpaceAndParticles
* line 139: NEW (refactoring): calls FunctionForParticleObject(unique id, particle) for every particle of the main container, of the blocks and of the particles
* line 158: NEW (used by the ImGui menu VoxelSpaceBlocksSimulationMenu): true between send and gather - then the main container of particles is empty
* line 164: NEW (refactoring): parts of GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads
* line 184: NEW (refactoring): parts of PrepareVoxelSpaceBlocksForThreads
* line 195: NEW (refactoring): parts of PrepareRequiredLevelsOfChemicalReactionsForVoxelSpaceBlocks
* line 207: NEW (refactoring): parts of ExecuteCompletionOfStageInVoxelSpaceBlocks and of ExecuteWorkerThreadForVoxelSpaceBlocks
* line 218: NEW (refactoring): parts of ProcessVoxelSpaceBlockInBlocksPhase
* line 234: NEW (refactoring): parts of ProcessDeferredWorkOfVoxelSpaceBlock
* line 242: NEW (refactoring): parts of MigrateParticlesOfVoxelSpaceBlockPass1ExtractLeavingParticles
* line 260: CHANGED (with FIX of ERROR 3 OF 5): last parameter was "bool ExtentOfNewProduct" - now the placement of the product is given directly
* line 269: END OF NEW DECLARATIONS

### CellEngineSimulationSpace.cpp

* line 222: FIX (ERROR 3 OF 5): Centers[CenterIndex] is printed only if it exists (the function is not called anywhere now).
* line 231: NEW (refactoring): one product of a cancelled reaction is removed from the simulation space and its unique id is saved as cancelled when the option is set
* line 247: NEW (refactoring): the erased reactants of a cancelled reaction are put back into the simulation space, with their voxels and with their links.
* line 248: FIX: the reactants were erased together with their voxels - after putting them back to the container their voxels must be set again,
* line 251: FIX (ERROR 4 OF 5 - cancelled reaction restored reactants with old links): the copies put back here still have pointers from the moment of their
* line 266: NEW (refactoring): one product of a reaction is created and placed in the simulation space; when there is no free place for it the whole reaction
* line 268: FIX (ERROR 3 OF 5 - Centers[CenterIndex] read past the end): in the determined mode the product number CenterIndex is placed at the center of the

### CellEngineSimulationSpace.h

* line 51: CHANGED: was private - now used also by CellEngineVoxelSimulationSpace::GenerateOneRandomReactionForVoxelSpaceBlockSector
* line 57: NEW (refactoring): part of MakeChemicalReaction - one product created and placed (or the reaction cancelled)
* line 59: NEW (refactoring): parts of CancelChemicalReaction

### CellEngineVoxelSimulationSpace.cpp

* line 44: NEW: only this (main) object frees the voxel space in the destructor
* line 63: FIX: objects of threads only borrow the voxel space of the main object (SpacePointer copied in the constructor),
* line 88: FIX: center of a new particle. Before: GetMinMaxCoordinatesForParticle<UnsignedInt, vector3_16>(GetParticleFromUniqueId(ParticleUniqueId), ...);
* line 101: NEW: center of the bounding box of voxels of a particle (in voxel coordinates) - the same value as GetMinMaxCoordinatesForParticle computes.
* line 120: NEW: switches this object (object of a worker thread) into processing of one block of the voxel space and sets the exclusive region of the thread
* line 128: NEW: diffusion move of one particle by a vector, only if all new voxels are free and lie inside the exclusive region of the current block.
* line 137: NEW: fills the containers of "particles found in proximity" (as FindParticlesInProximityOfSimulationSpaceForSelectedSpace does)
* line 156: NEW: one reaction drawn with equal probability from the reactions possible in this sector
* line 164: NEW: does the chosen reaction need a larger exclusive region than the current level has? Then it is not executed now but deferred
* line 183: NEW: one random reaction in one sector of a block - the equivalent of GenerateOneRandomReactionForSelectedSpace for the parallel execution.
* line 214: NEW: executes a reaction chosen before (deferred from a former level) with the current particles of the sector.
* line 295: NEW: during parallel processing of a block of the voxel space a thread may touch only voxels of its exclusive region (block + halo)
* line 515: FIX: a negative position (product placed from the center of a reactant near the border of the space) is outside of the space,
* line 526: FIX: the same as above for diffusion. Before: return CheckFreeSpaceAndBoundsForListOfVoxels(..., VectorX, VectorY, VectorZ, ...);

### CellEngineVoxelSimulationSpace.h

* line 21: NEW: true only in the object which allocated the voxel space (main object) - objects of threads only borrow SpacePointer and must not free it
* line 24: NEW: state of the object of a worker thread while it processes one block of the voxel space (set by SetProcessingOfVoxelSpaceBlock)
* line 29: NEW: center of the bounding box of voxels of a particle (voxel coordinates) - particles are assigned to blocks by it
* line 32: NEW: functions used by CellEngineSimulationParallelTasksExecutionManager for the parallel execution in voxel space blocks (colored blocks):
* line 38: NEW (refactoring): parts of GenerateOneRandomReactionForVoxelSpaceBlockSector
* line 45: NEW: fills "particles found in proximity" from the list of particles of a sector (instead of scanning voxels of the sector)

### CellEngineVoxelSpaceBlocksForThreads.h

* line 16: NEW FILE - the whole file is new (types used by the parallel execution of the voxel space in colored blocks)
* line 103: NEW (with FIX of ERROR 5 OF 5): times measured in the worker thread (its own thread_local CellEngineExecutionTimeStatisticsObject),

