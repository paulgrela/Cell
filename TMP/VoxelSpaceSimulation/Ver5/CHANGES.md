# All changes against branch FullAtomSimulation, commit b3c62df

21 files: 20 existing files were changed and 1 file is new. Every file in `CellEngineProject/` of this archive contains changes - files which are not in the archive were not changed.

## What is new in this version (v5, 17 Dec 2026) - time statistics: own object of every thread

Only the fix of error 5 changed since v4 (`CellEngine_VoxelSpaceBlocks_v4_to_v5.patch` shows exactly these changes):

* `CellEngineSimulationExecutionMeasureTimeStatisticsData.h` - back to the class from GitHub (plain durations, no atomic operations).
  The global object is `thread_local`: every thread has its own object and adds to it with plain additions, without any synchronization.
  One thread - also full atom simulation and MPI processes - works exactly as in GitHub. New function `AddMeasureTime` adds the times of another object.
* the parallel algorithm of voxel space blocks: every worker thread hands over its object when it finishes (`VoxelSpaceBlocksWorkerData::MeasureTimeStatisticsOfThread`),
  the thread which started the run joins them in one sum, adds it to its own object and prints it with the statistics of the run.
* your former functions in threads (START / MAKE / GATHER, also full atom in threads): the times measured in their threads are not joined - they were never
  printed by a run in threads (before v4 they were added to the one global object with lost additions). They can be joined in the same way if needed.
* tests: 2 tests of error 5 - 8 threads with own objects joined exactly; a run of the parallel algorithm adds the times of its 4 worker threads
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
* Exact changed lines: `CellEngine_VoxelSpaceBlocks_b3c62df.patch` (lines starting with `+` were added, with `-` removed; `@@ -a,b +c,d @@` gives the line numbers before and after), or `Changes.html` (side by side, open in a browser).
* Changes since the previous package (v4): `CellEngine_VoxelSpaceBlocks_v4_to_v5.patch`.
* After `git apply CellEngine_VoxelSpaceBlocks_b3c62df.patch`: `git diff` or in CLion *Git > Commit* window - every changed line is highlighted.

## Files

| file | lines added / removed | what changed |
|---|---|---|
| `CellEngineBasicParallelTasksExecutionData.h` | +3 / -1 | v4 FIX (additional): NumberOfAllParticlesInMPISimulation initialized to 0 - it was printed with a random value at the start of every run in threads. |
| `CellEngineChemicalReactionsInBasicSimulationSpace.cpp` | +76 / -2 | FIX: backup of an erased reactant is a copy, not std::move (std::move emptied ListOfVoxels, so voxels of erased reactants were never cleared - "ghost voxels" after every reaction). v4 FIX (ERROR 4 OF 5): links of the reactant and of its partners are saved before the erase; 2 new functions at the end save and restore them. |
| `CellEngineChemicalReactionsInBasicSimulationSpace.h` | +20 / -0 | v4 FIX (ERROR 4 OF 5): struct LinksOfParticleBeforeReaction, member LinksOfParticlesBeforeReaction and declarations of SaveLinksOfParticleBeforeReaction / RestoreLinksOfParticlesAfterCancelledReaction. |
| `CellEngineChemicalReactionsInSimulationSpace.cpp` | +8 / -2 | v4 FIX (ERROR 1 OF 5): a found particle was counted twice when UpdateNucleotides == true (second counting removed); v4 FIX (ERROR 2 OF 5): SizeZParam instead of SizeYParam as the size in Z of the searched space. |
| `CellEngineChemicalReactionsInSimulationSpace.h` | +5 / -0 | NEW: virtual RestoreSpaceForParticle (empty here; full atom space has no voxels). |
| `CellEngineChemicalReactionsInVoxelSimulationSpace.cpp` | +11 / -0 | NEW: RestoreSpaceForParticle - writes the id of a particle back into its voxels. |
| `CellEngineChemicalReactionsInVoxelSimulationSpace.h` | +1 / -0 | NEW: declaration of RestoreSpaceForParticle. |
| `CellEngineColors.cpp` | +10 / -0 | FIX: GetRandomColor uses a thread_local generator when MultiThreaded is true (shared generator = data race). |
| `CellEngineImGuiMenu.h` | +113 / -0 | NEW (v3): function VoxelSpaceBlocksSimulationMenu - group of controls of the new algorithm (threads, block size, seed, 6 options, buttons MAKE N STEPS / SEND / GATHER / CHECK CONSISTENCY (NEW), state of particles, statistics of the last run), called in SimulationsVoxelSimulationSpaceParametersMenu below the former buttons, which are not changed. |
| `CellEngineNucleicAcidsBasicOperations.h` | +4 / -1 | v4 FIX (additional, found by the test of ERROR 4 OF 5): DeleteLinkedParticlesPointersList dereferenced null entries in the list of a partner (crash). |
| `CellEngineParticleUniqueIdGenerator.h` | +9 / -0 | NEW: InitializeWithPrefix - generator of a block with prefix (block index + 1) << 44. |
| `CellEngineParticlesVoxelsOperations.h` | +17 / -2 | FIX: CheckFreeSpaceAndBoundsForListOfVoxels and CheckFreeSpaceAndBoundsForParticleMovedByVector test bounds BEFORE reading a voxel. |
| `CellEngineRandomDeviceEngine.h` | +6 / -0 | NEW: RandomGeneratorSetSeed(seed) - seeds mt64R. |
| `CellEngineSimulationExecutionMeasureTimeStatisticsData.h` | +16 / -1 | v5 FIX (ERROR 5 OF 5): the global object of time statistics is thread_local - every thread has its own object with plain additions (no synchronization); new function AddMeasureTime joins objects of threads. The class is otherwise unchanged. |
| `CellEngineSimulationParallelTasksExecutionManager.cpp` | +1544 / -0 | NEW: 5 includes at the top and the whole new section at the END of the file (from "BEGIN OF NEW CODE" to "END OF NEW CODE"). All former functions are unchanged. v4: the level of a reaction (blocks / super blocks / serial phase) is computed with the placement of every product (consequence of the fix of ERROR 3 OF 5). v5: worker threads hand over their time statistics when they finish, the run joins them in the object of the thread which started it (AddMeasureTime) and prints them with the statistics of the run. |
| `CellEngineSimulationParallelTasksExecutionManager.h` | +57 / -0 | NEW: include of the new header, forward declaration, block of new declarations (from "BEGIN OF NEW DECLARATIONS" to "END OF NEW DECLARATIONS"); v3: AreParticlesInVoxelSpaceBlocks() for the ImGui menu; v4: parameter of GetRequiredLevelOfVoxelsExtentInVoxelSpaceBlocks (placement of a product). |
| `CellEngineSimulationSpace.cpp` | +24 / -4 | FIX: CancelChemicalReaction puts the voxels of re-added reactants back into the space. v4 FIX (ERROR 4 OF 5): and restores their links and the links of their partners; v4 FIX (ERROR 3 OF 5): a product without its removed reactant is placed in a random position (was Centers[CenterIndex] read past the end); guard in LogParticleData. |
| `CellEngineSimulationSpace.h` | +1 / -1 | CHANGED: GetAllPossibleReactionsFromParticlesInProximity private -> protected (one word). |
| `CellEngineVoxelSimulationSpace.cpp` | +140 / -4 | NEW: owner flag of the voxel space; FIX: destructor frees the space only in the owner (was: every thread object); FIX: center of new products; NEW: 6 functions used by worker threads; NEW: exclusive region in GetBoundsForThreadSector; FIX: negative positions in 2 placement checks. |
| `CellEngineVoxelSimulationSpace.h` | +24 / -0 | NEW: members and declarations of the new functions. |
| `CellEngineVoxelSpaceBlocksForThreads.h` | +202 / -0 | NEW FILE: options, blocks, worker data (v5: with the time statistics of the worker thread), statistics and state of the algorithm. |

## Every marked place (line numbers in the new files)

### CellEngineBasicParallelTasksExecutionData.h

* line 151: FIX (additional): was not initialized - SetZeroForAllParallelExecutionVariables prints it at the start of every run in threads

### CellEngineChemicalReactionsInBasicSimulationSpace.cpp

* line 26: FIX (ERROR 4 OF 5): links of the reactant and of its partners are saved before RemoveParticle cuts them (see CancelChemicalReaction).
* line 43: FIX: COPY, NOT MOVE. Before: ParticlesBackup.emplace_back(std::move(ParticleObjectToBeErased));
* line 55: FIX (ERROR 4 OF 5): saves all links of a particle, only the first time in the current reaction - later its links may be already cut
* line 67: FIX (ERROR 4 OF 5): called by CancelChemicalReaction after the erased reactants were put back (at new addresses). Copies in ParticlesBackup

### CellEngineChemicalReactionsInBasicSimulationSpace.h

* line 28: FIX (ERROR 4 OF 5 - cancelled reaction restored reactants with old links): all links of one particle as they were before the reaction
* line 50: FIX (ERROR 4 OF 5): links of particles changed by erasing reactants of the current reaction (first state of every particle),

### CellEngineChemicalReactionsInSimulationSpace.cpp

* line 137: FIX (ERROR 1 OF 5 - particle kind counted twice): this function is called only from SaveParticleFoundInProximity,
* line 180: FIX (ERROR 2 OF 5 - SizeY instead of SizeZ): the size of the searched space in Z was SizeYParam

### CellEngineChemicalReactionsInSimulationSpace.h

* line 13: NEW: puts the voxels of a particle back into the space - called by CancelChemicalReaction for every reactant put back into the container

### CellEngineChemicalReactionsInVoxelSimulationSpace.cpp

* line 49: NEW: opposite of ClearSpaceForParticle - writes the unique id of the particle into all voxels from its ListOfVoxels.

### CellEngineChemicalReactionsInVoxelSimulationSpace.h

* line 13: NEW: sets voxels of a particle back to its unique id (used by CancelChemicalReaction)

### CellEngineColors.cpp

* line 72: FIX (NEW BLOCK): many worker threads create new particles (products of reactions) at the same time and every new particle

### CellEngineImGuiMenu.h

* line 923: NEW: group of controls of the new parallel simulation of the voxel space in colored blocks (C++ threads, no mutexes).
* line 1075: NEW: controls and buttons of the new parallel simulation of the voxel space in colored blocks (C++ threads, no mutexes),

### CellEngineNucleicAcidsBasicOperations.h

* line 177: FIX (additional, found by the test of ERROR 4 OF 5): a null entry in the list of the partner (possible - see

### CellEngineParticleUniqueIdGenerator.h

* line 35: NEW: generator with an explicit prefix and last counter. Every block of the voxel space has its own generator with prefix

### CellEngineParticlesVoxelsOperations.h

* line 94: FIX: BOUNDS ARE CHECKED BEFORE THE VOXEL IS READ - so a voxel outside the given bounds is never touched.
* line 99: FIX: tested position computed once, then bounds are tested first and the voxel is read only inside the bounds
* line 116: FIX: BOUNDS ARE CHECKED BEFORE THE VOXEL IS READ - for X = 0 and VectorX = -1 the unsigned TestedPosX wraps around to a huge value,
* line 124: FIX: first bounds, then the voxel (two separate tests instead of one condition which read the voxel first)

### CellEngineRandomDeviceEngine.h

* line 23: NEW: seeds mt64R with a given value. Blocks of the voxel space seed it with hash(seed, step, sector) before every reaction,

### CellEngineSimulationExecutionMeasureTimeStatisticsData.h

* line 41: NEW (with FIX of ERROR 5 OF 5): adds times measured by another thread (its own object) - joins statistics of threads in one sum
* line 53: FIX (ERROR 5 OF 5 - global time statistics written from all threads): thread_local - every thread has its own object and adds to it with plain

### CellEngineSimulationParallelTasksExecutionManager.cpp

* line 7: NEW: std::iota, std::accumulate
* line 8: NEW: std::random_device (random seed of a run)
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
* line 2614: NEW: statistics of the last run (moves, reactions, deferred work, migrations, times, errors) - e.g. to show in ImGui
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
* line 2774: NEW: saves the diffusion move of a too large particle for the super blocks phases (RequiredLevel 2) or for the serial phase (3)
* line 2795: NEW: prepares the simulation space object of a worker thread to process one block (details inside)
* line 2806: NEW: gives the map of particles and the generator of unique ids back to the block and switches off the exclusive region
* line 2814: NEW: sorted unique ids of particles of the block whose centers lie in the given sector = candidates for a reaction in this sector
* line 2827: NEW: MAIN WORK OF A THREAD - one block in one phase: one random reaction in every sector of the block, then diffusion of every particle of the block.
* line 2955: NEW: deferred reactions and diffusion of one block - executed in the super blocks phases (CurrentLevel 2) or in the serial phase (3)
* line 3040: NEW: one super block (k x k x k blocks) in a super blocks phase - deferred work of all its blocks with the larger exclusive region of the super block
* line 3059: NEW: serial phase - executed by one thread in the completion function of a barrier, the whole space is its region
* line 3085: NEW: migration pass 1 (parallel over blocks) - particles whose centers left the block are extracted (as nodes, not copied) into 27 outboxes of the block
* line 3129: NEW: migration pass 2 (parallel over blocks) - the block takes the particles from the outboxes of its 26 neighbors directed to it
* line 3161: NEW: migration of particles which moved further than to a neighbor block (serial, after pass 2)
* line 3190: NEW: random order of colors for the next step and (every 64 steps) order of blocks in phases - the most loaded blocks first
* line 3206: NEW: switches the stages of a step: phases of blocks -> (phases of super blocks) -> serial phase -> migration pass 1 -> pass 2 -> next step
* line 3267: NEW: function of one worker thread - in every stage it takes work items (blocks or super blocks) from the common atomic counter,
* line 3323: NEW (with FIX of ERROR 5 OF 5): times measured in this thread (its own thread_local object - plain additions, no synchronization, also
* line 3329: NEW: geometry of blocks (size = multiple of reaction sector, halo = size / 2), blocks with colors and generators of unique ids, seed,
* line 3426: NEW: size of super blocks (from the largest particles and products) and the level required by every chemical reaction
* line 3432: CHANGED (with FIX of ERROR 3 OF 5): the halo needed by every product is computed by its own placement (center of a reactant or random position),
* line 3504: CHANGED (with FIX of ERROR 3 OF 5): placement of every product decided separately (IsProductPlacedInRandomPositionForVoxelSpaceBlocks)
* line 3520: NEW (replaces FirstSendParticlesForThreads for this algorithm): moves particles from the main container to maps of blocks by their centers -
* line 3584: NEW (replaces GatherParticlesFromThreadsToParticlesInMainThread for this algorithm): moves particles from blocks back to the main container
* line 3636: NEW: the same as below with number of steps = outside * inside (as in the former functions and the ImGui fields)
* line 3642: NEW: MAIN FUNCTION - N steps of simulation (chemical reactions and diffusion) of the whole voxel space in colored blocks with C++ threads.
* line 3786: NEW (with FIX of ERROR 5 OF 5): times measured by the worker threads joined in one sum and added to the object of time statistics
* line 3836: NEW (with FIX of ERROR 5 OF 5): measured times of this run - sums of all worker threads
* line 3843: NEW: debug check - every voxel of every particle contains its unique id, every not empty voxel belongs to an existing particle,
* line 3936: NEW: hash of the whole state (particles and voxels) independent of the order in containers - to compare results of runs with different numbers of threads
* line 3997: END OF NEW CODE - parallel execution of the voxel space in colored blocks

### CellEngineSimulationParallelTasksExecutionManager.h

* line 10: NEW: options, blocks and state of the parallel execution in colored blocks
* line 13: NEW: forward declaration for the functions of worker threads
* line 114: BEGIN OF NEW DECLARATIONS - parallel execution of the voxel space with C++ threads in COLORED BLOCKS
* line 125: NEW (used by the ImGui menu VoxelSpaceBlocksSimulationMenu): true between send and gather - then the main container of particles is empty
* line 158: CHANGED (with FIX of ERROR 3 OF 5): last parameter was "bool ExtentOfNewProduct" - now the placement of the product is given directly
* line 167: END OF NEW DECLARATIONS

### CellEngineSimulationSpace.cpp

* line 222: FIX (ERROR 3 OF 5): Centers[CenterIndex] is printed only if it exists (the function is not called anywhere now).
* line 258: FIX: the reactants were erased together with their voxels - after putting them back to the container their voxels must be set again,
* line 267: FIX (ERROR 4 OF 5 - cancelled reaction restored reactants with old links): the copies put back above still have pointers
* line 400: FIX (ERROR 3 OF 5 - Centers[CenterIndex] read past the end): in the determined mode the product number CenterIndex is placed

### CellEngineSimulationSpace.h

* line 51: CHANGED: was private - now used also by CellEngineVoxelSimulationSpace::GenerateOneRandomReactionForVoxelSpaceBlockSector

### CellEngineVoxelSimulationSpace.cpp

* line 44: NEW: only this (main) object frees the voxel space in the destructor
* line 63: FIX: objects of threads only borrow the voxel space of the main object (SpacePointer copied in the constructor),
* line 88: FIX: center of a new particle. Before: GetMinMaxCoordinatesForParticle<UnsignedInt, vector3_16>(GetParticleFromUniqueId(ParticleUniqueId), ...);
* line 101: NEW: center of the bounding box of voxels of a particle (in voxel coordinates) - the same value as GetMinMaxCoordinatesForParticle computes.
* line 120: NEW: switches this object (object of a worker thread) into processing of one block of the voxel space and sets the exclusive region of the thread
* line 128: NEW: diffusion move of one particle by a vector, only if all new voxels are free and lie inside the exclusive region of the current block.
* line 137: NEW: fills the containers of "particles found in proximity" (as FindParticlesInProximityOfSimulationSpaceForSelectedSpace does)
* line 156: NEW: one random reaction in one sector of a block - the equivalent of GenerateOneRandomReactionForSelectedSpace for the parallel execution.
* line 193: NEW: executes a reaction chosen before (deferred from a former level) with the current particles of the sector.
* line 274: NEW: during parallel processing of a block of the voxel space a thread may touch only voxels of its exclusive region (block + halo)
* line 494: FIX: a negative position (product placed from the center of a reactant near the border of the space) is outside of the space,
* line 505: FIX: the same as above for diffusion. Before: return CheckFreeSpaceAndBoundsForListOfVoxels(..., VectorX, VectorY, VectorZ, ...);

### CellEngineVoxelSimulationSpace.h

* line 21: NEW: true only in the object which allocated the voxel space (main object) - objects of threads only borrow SpacePointer and must not free it
* line 24: NEW: state of the object of a worker thread while it processes one block of the voxel space (set by SetProcessingOfVoxelSpaceBlock)
* line 29: NEW: center of the bounding box of voxels of a particle (voxel coordinates) - particles are assigned to blocks by it
* line 32: NEW: functions used by CellEngineSimulationParallelTasksExecutionManager for the parallel execution in voxel space blocks (colored blocks):
* line 42: NEW: fills "particles found in proximity" from the list of particles of a sector (instead of scanning voxels of the sector)

### CellEngineVoxelSpaceBlocksForThreads.h

* line 16: NEW FILE - the whole file is new (types used by the parallel execution of the voxel space in colored blocks)
* line 103: NEW (with FIX of ERROR 5 OF 5): times measured in the worker thread (its own thread_local CellEngineExecutionTimeStatisticsObject),

