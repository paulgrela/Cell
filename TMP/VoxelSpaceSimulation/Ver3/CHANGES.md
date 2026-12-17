# All changes against branch FullAtomSimulation, commit b3c62df

16 files: 15 existing files were changed and 1 file is new. Every file in `CellEngineProject/` of this archive contains changes - files which are not in the archive were not changed.

## What is new in this version (v3, 15 Dec 2026) - running the new algorithm from the GUI

Only 2 files changed since v2 (`CellEngine_VoxelSpaceBlocks_v2_to_v3.patch` shows exactly these changes):

* `CellEngineImGuiMenu.h` - NEW function `VoxelSpaceBlocksSimulationMenu(StringLength, IDButton)`: a group of controls of the new algorithm.
  It is called in `SimulationsVoxelSimulationSpaceParametersMenu` (header "SIMULATIONS VOXEL SPACE") directly below the former buttons
  START / MAKE / GATHER / MAKE FULL N STEPS ... IN THREADS, which are not changed. It replaces the two buttons added in v2 at the same place.
  The group has: number of threads, minimal size of block, seed, 6 checkboxes of options, buttons
  **MAKE N STEPS IN VOXEL SPACE BLOCKS IN THREADS (NEW)**, **SEND PARTICLES TO VOXEL SPACE BLOCKS (NEW)**, **GATHER PARTICLES FROM VOXEL SPACE BLOCKS (NEW)**,
  **CHECK CONSISTENCY OF VOXEL SPACE AND PARTICLES (NEW)**, a warning when particles are in blocks and the statistics of the last run.
* `CellEngineSimulationParallelTasksExecutionManager.h` - NEW `AreParticlesInVoxelSpaceBlocks()` (inline, 4 lines) used by the menu.
* `tests/CellEngineVoxelSpaceBlocksTest.cpp` - NEW mode `imgui`: draws the menu without a window and clicks the new buttons and a checkbox
  through ImGui input events; `tests/build_test.sh` builds the test; `ImGuiMenu_VoxelSpaceBlocks.png` is a frame drawn by this test.

## How to find the changes

* Every changed place has a comment with the marker **`[VOXEL THREADS 2026-12]`**:
  * `NEW:` new code (functions, members, includes, buttons, the new file),
  * `FIX:` bug fix in existing code - the comment shows the former code after `Before:`,
  * `CHANGED:` small change of existing code (e.g. `private:` -> `protected:`).
* Search for the marker: `grep -rn "VOXEL THREADS 2026-12" CellEngineProject` or in CLion *Edit > Find > Find in Path* (Ctrl+Shift+F).
* Exact changed lines: `CellEngine_VoxelSpaceBlocks_b3c62df.patch` (lines starting with `+` were added, with `-` removed; `@@ -a,b +c,d @@` gives the line numbers before and after), or `Changes.html` (side by side, open in a browser).
* Changes since the previous package (v2): `CellEngine_VoxelSpaceBlocks_v2_to_v3.patch`.
* After `git apply CellEngine_VoxelSpaceBlocks_b3c62df.patch`: `git diff` or in CLion *Git > Commit* window - every changed line is highlighted.

## Files

| file | lines added / removed | what changed |
|---|---|---|
| `CellEngineChemicalReactionsInBasicSimulationSpace.cpp` | +4 / -1 | FIX: backup of an erased reactant is a copy, not std::move (std::move emptied ListOfVoxels, so voxels of erased reactants were never cleared - "ghost voxels" after every reaction). |
| `CellEngineChemicalReactionsInSimulationSpace.h` | +5 / -0 | NEW: virtual RestoreSpaceForParticle (empty here; full atom space has no voxels). |
| `CellEngineChemicalReactionsInVoxelSimulationSpace.cpp` | +11 / -0 | NEW: RestoreSpaceForParticle - writes the id of a particle back into its voxels. |
| `CellEngineChemicalReactionsInVoxelSimulationSpace.h` | +1 / -0 | NEW: declaration of RestoreSpaceForParticle. |
| `CellEngineColors.cpp` | +10 / -0 | FIX: GetRandomColor uses a thread_local generator when MultiThreaded is true (shared generator = data race). |
| `CellEngineImGuiMenu.h` | +113 / -0 | NEW (v3): function VoxelSpaceBlocksSimulationMenu - group of controls of the new algorithm (threads, block size, seed, 6 options, buttons MAKE N STEPS / SEND / GATHER / CHECK CONSISTENCY (NEW), state of particles, statistics of the last run), called in SimulationsVoxelSimulationSpaceParametersMenu below the former buttons, which are not changed. |
| `CellEngineParticleUniqueIdGenerator.h` | +9 / -0 | NEW: InitializeWithPrefix - generator of a block with prefix (block index + 1) << 44. |
| `CellEngineParticlesVoxelsOperations.h` | +17 / -2 | FIX: CheckFreeSpaceAndBoundsForListOfVoxels and CheckFreeSpaceAndBoundsForParticleMovedByVector test bounds BEFORE reading a voxel. |
| `CellEngineRandomDeviceEngine.h` | +6 / -0 | NEW: RandomGeneratorSetSeed(seed) - seeds mt64R. |
| `CellEngineSimulationParallelTasksExecutionManager.cpp` | +1507 / -0 | NEW: 5 includes at the top and the whole new section at the END of the file (from "BEGIN OF NEW CODE" to "END OF NEW CODE"). All former functions are unchanged. |
| `CellEngineSimulationParallelTasksExecutionManager.h` | +56 / -0 | NEW: include of the new header, forward declaration, block of new declarations (from "BEGIN OF NEW DECLARATIONS" to "END OF NEW DECLARATIONS"); v3: AreParticlesInVoxelSpaceBlocks() for the ImGui menu. |
| `CellEngineSimulationSpace.cpp` | +8 / -2 | FIX: CancelChemicalReaction puts the voxels of re-added reactants back into the space. |
| `CellEngineSimulationSpace.h` | +1 / -1 | CHANGED: GetAllPossibleReactionsFromParticlesInProximity private -> protected (one word). |
| `CellEngineVoxelSimulationSpace.cpp` | +140 / -4 | NEW: owner flag of the voxel space; FIX: destructor frees the space only in the owner (was: every thread object); FIX: center of new products; NEW: 6 functions used by worker threads; NEW: exclusive region in GetBoundsForThreadSector; FIX: negative positions in 2 placement checks. |
| `CellEngineVoxelSimulationSpace.h` | +24 / -0 | NEW: members and declarations of the new functions. |
| `CellEngineVoxelSpaceBlocksForThreads.h` | +197 / -0 | NEW FILE: options, blocks, worker data, statistics and state of the algorithm. |

## Every marked place (line numbers in the new files)

### CellEngineChemicalReactionsInBasicSimulationSpace.cpp

* line 26: FIX: COPY, NOT MOVE. Before: ParticlesBackup.emplace_back(std::move(ParticleObjectToBeErased));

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

### CellEngineParticleUniqueIdGenerator.h

* line 35: NEW: generator with an explicit prefix and last counter. Every block of the voxel space has its own generator with prefix

### CellEngineParticlesVoxelsOperations.h

* line 94: FIX: BOUNDS ARE CHECKED BEFORE THE VOXEL IS READ - so a voxel outside the given bounds is never touched.
* line 99: FIX: tested position computed once, then bounds are tested first and the voxel is read only inside the bounds
* line 116: FIX: BOUNDS ARE CHECKED BEFORE THE VOXEL IS READ - for X = 0 and VectorX = -1 the unsigned TestedPosX wraps around to a huge value,
* line 124: FIX: first bounds, then the voxel (two separate tests instead of one condition which read the voxel first)

### CellEngineRandomDeviceEngine.h

* line 23: NEW: seeds mt64R with a given value. Blocks of the voxel space seed it with hash(seed, step, sector) before every reaction,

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
* line 2583: NEW: SimulationSpaceSectorBounds from integer start (inclusive) and end (exclusive)
* line 2592: NEW: called by std::barrier on one thread when all threads have arrived (before they are released) - see ExecuteCompletionOfStageInVoxelSpaceBlocks
* line 2598: NEW: statistics of the last run (moves, reactions, deferred work, migrations, times, errors) - e.g. to show in ImGui
* line 2605: NEW: index of the block containing a point (center of a particle), index = (bx * NumberOfBlocksY + by) * NumberOfBlocksZ + bz
* line 2619: NEW: index of the reaction sector inside a block containing a point, or NoSectorInVoxelSpaceBlock when the point is outside of the block
* line 2634: NEW: bounds of one reaction sector of a block (EndPos inclusive as in ActualSimulationSpaceSectorBoundsObject) - products of its reaction are placed in it
* line 2650: NEW: exclusive region of a block = block + halo (block size / 2) in every direction, cut to the space; regions of blocks of one color never overlap
* line 2658: NEW: exclusive region of a super block = super block + halo (super block size / 2), cut to the space
* line 2670: NEW: the whole space as the region - used in the serial phase, when only one thread works
* line 2677: NEW: level in which a particle (or a new product) of a given size can be processed safely: 1 - blocks, 2 - super blocks, 3 - serial phase
* line 2700: NEW: DNA / RNA or a particle linked with other particles - its reactions may change particles far from the sector
* line 2706: NEW: level required by a particle - by its size, and as a candidate for a reaction also by its links (option NucleicAcidsAndLinkedParticlesReactionsInSerialPhase)
* line 2718: NEW: seed of the random generator for one sector in one step and level - the same whichever thread executes the sector
* line 2725: NEW: random diffusion vector of a particle in the current step - each of 27 vectors from {-1, 0, 1}^3 with the same probability
* line 2736: NEW: saves the reaction of a sector for the super blocks phases (RequiredLevel 2) or for the serial phase (3);
* line 2758: NEW: saves the diffusion move of a too large particle for the super blocks phases (RequiredLevel 2) or for the serial phase (3)
* line 2779: NEW: prepares the simulation space object of a worker thread to process one block (details inside)
* line 2790: NEW: gives the map of particles and the generator of unique ids back to the block and switches off the exclusive region
* line 2798: NEW: sorted unique ids of particles of the block whose centers lie in the given sector = candidates for a reaction in this sector
* line 2811: NEW: MAIN WORK OF A THREAD - one block in one phase: one random reaction in every sector of the block, then diffusion of every particle of the block.
* line 2939: NEW: deferred reactions and diffusion of one block - executed in the super blocks phases (CurrentLevel 2) or in the serial phase (3)
* line 3024: NEW: one super block (k x k x k blocks) in a super blocks phase - deferred work of all its blocks with the larger exclusive region of the super block
* line 3043: NEW: serial phase - executed by one thread in the completion function of a barrier, the whole space is its region
* line 3069: NEW: migration pass 1 (parallel over blocks) - particles whose centers left the block are extracted (as nodes, not copied) into 27 outboxes of the block
* line 3113: NEW: migration pass 2 (parallel over blocks) - the block takes the particles from the outboxes of its 26 neighbors directed to it
* line 3145: NEW: migration of particles which moved further than to a neighbor block (serial, after pass 2)
* line 3174: NEW: random order of colors for the next step and (every 64 steps) order of blocks in phases - the most loaded blocks first
* line 3190: NEW: switches the stages of a step: phases of blocks -> (phases of super blocks) -> serial phase -> migration pass 1 -> pass 2 -> next step
* line 3251: NEW: function of one worker thread - in every stage it takes work items (blocks or super blocks) from the common atomic counter,
* line 3308: NEW: geometry of blocks (size = multiple of reaction sector, halo = size / 2), blocks with colors and generators of unique ids, seed,
* line 3405: NEW: size of super blocks (from the largest particles and products) and the level required by every chemical reaction
* line 3495: NEW (replaces FirstSendParticlesForThreads for this algorithm): moves particles from the main container to maps of blocks by their centers -
* line 3559: NEW (replaces GatherParticlesFromThreadsToParticlesInMainThread for this algorithm): moves particles from blocks back to the main container
* line 3611: NEW: the same as below with number of steps = outside * inside (as in the former functions and the ImGui fields)
* line 3617: NEW: MAIN FUNCTION - N steps of simulation (chemical reactions and diffusion) of the whole voxel space in colored blocks with C++ threads.
* line 3806: NEW: debug check - every voxel of every particle contains its unique id, every not empty voxel belongs to an existing particle,
* line 3899: NEW: hash of the whole state (particles and voxels) independent of the order in containers - to compare results of runs with different numbers of threads
* line 3960: END OF NEW CODE - parallel execution of the voxel space in colored blocks

### CellEngineSimulationParallelTasksExecutionManager.h

* line 10: NEW: options, blocks and state of the parallel execution in colored blocks
* line 13: NEW: forward declaration for the functions of worker threads
* line 114: BEGIN OF NEW DECLARATIONS - parallel execution of the voxel space with C++ threads in COLORED BLOCKS
* line 125: NEW (used by the ImGui menu VoxelSpaceBlocksSimulationMenu): true between send and gather - then the main container of particles is empty
* line 166: END OF NEW DECLARATIONS

### CellEngineSimulationSpace.cpp

* line 255: FIX: the reactants were erased together with their voxels - after putting them back to the container their voxels must be set again,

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

* line 15: NEW FILE - the whole file is new (types used by the parallel execution of the voxel space in colored blocks)

