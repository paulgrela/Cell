# v7 – DNA and RNA in the parallel phases – list of all changes against `bc12cd8`

10 files, **+314 / −4 lines**. Every change is marked with `[VOXEL THREADS DNA 2026-12]`, with `NEW:` or `CHANGED:` and `Before:` where a line was replaced.
`Changes.html` shows every change side by side.

## 1. `Cell/Common/Compilation/ConditionalCompilationConstants.h` (+7 / −0)

New constant `BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA` (defined = the back pointer is compiled in). Add the ending underscore to compile without it.

## 2. `CellEngineProject/CellEngineParticle.h` (+32 / −0)

In the template `LinkedParticles<T>`, under the constant:

| member | what it does |
|---|---|
| `T* ParticleDockedToThisParticlePtr` | the particle docked to this nucleotide (nullptr = free) |
| `SetParticleDockedToThisParticle` | store through `std::atomic_ref`, `memory_order_release` |
| `GetParticleDockedToThisParticle` | load through `std::atomic_ref`, `memory_order_acquire` |
| `IsAnyParticleDockedToThisParticle` | the same load, as a question |

`AddNewLinkToParticle` sets the back pointer of the particle it links to; `RemoveLastLinkToParticle` clears it when it pointed back at this particle.
Without the constant the file is byte for byte the old one apart from the include of `<atomic>`.

## 3. `CellEngineProject/CellEngineNucleicAcidsBasicOperations.h` (+6 / −0)

`DeleteLinkedParticlesPointersList` clears the back pointer of a partner which pointed at the particle erased now, so no back pointer ever points at an erased particle.

## 4. `CellEngineProject/CellEngineBasicParticlesOperations.h` (+29 / −0)

* `FindParticleFromUniqueId` – new: the particle of this unique id or `nullptr`, nothing is created.
* `GetParticleFromUniqueId` – changed: when `FindParticleByUniqueIdWithoutCreatingItInThread` is set (only in the workers of the voxel space blocks),
  the particle is only looked for; a miss is counted in `NumberOfParticlesNotFoundByUniqueIdInThread` and a thread-local empty particle is given back.
  `Before: return GetParticles()[ParticleUniqueId];` – `operator[]` created and inserted a default particle on a miss.
* Three `inline thread_local` variables for the flag, the counter and the empty particle – no synchronization, like the time statistics of v5.

## 5. `CellEngineProject/CellEngineParticlesVoxelsOperations.h` (+13 / −1)

`CheckFreeSpaceAndBoundsForListOfVoxels`: the test of the bounds is unchanged, but a position refused **by the bounds** is now counted in
`NumberOfWritesRefusedOutsideAllowedRegionInThread` and returns separately from an occupied voxel.
`Before: if (!(bounds) || GetSpaceVoxel(...) != GetZeroSimulationSpaceVoxel()) return false;`

## 6. `CellEngineProject/CellEngineVoxelSimulationSpace.cpp` (+75 / −1) and `.h` (+1 / −0)

* `IsPointInsideAllowedRegionOfVoxelSpaceBlock`, `IsVoxelHeldByLinkedGroupOfParticles` – new static helpers.
* `MoveLinkedGroupOfParticlesByVectorInsideAllowedRegionOfVoxelSpaceBlock` – new: a complex of linked particles is moved as one body. All new positions
  must be free (or held by the complex itself) and inside the exclusive region; then **all voxels of the complex are taken away first and written at the new
  positions afterwards**, so no particle of the complex erases a voxel written by another one. A particle of the complex lying outside the region before the
  move is the only case counted as a refused write (it would mean that the level of the complex was too low).
* `GenerateOneRandomReactionForVoxelSpaceBlockSector` – new: the counter of refused writes is read before and after the reaction. A reaction which wrote
  nothing because a write would have left the exclusive region gives the sector to the next level (`CurrentLevel + 1`) instead of counting as "not executed".
  This is deterministic: it depends on the positions of the particles only.

## 7. `CellEngineProject/CellEngineSimulationParallelTasksExecutionManager.cpp` (+139 / −1) and `.h` (+2 / −0)

* `SpecialReactionMemberFunctionTypeForVoxelSpaceBlocks`, `IsSpecialReactionFunctionOneOfForVoxelSpaceBlocks` – new: the member function kept in the
  `std::function` of a reaction is taken back with `target<>` and compared with the known functions.
* `GetRequiredLevelOfSpecialReactionFunctionForVoxelSpaceBlocks` – new: the classification, with the comment which explains why reading a chain needs no level:

| special function | level |
|---|---|
| none | blocks |
| `PolymeraseRNATranscriptionContinueEndedByHairpin`, `...EndedByCodonStop`, `RibosomeTranslationContinue` | blocks |
| `PolymeraseRNATranscriptionStart`, `PolymeraseRNATranscriptionFullStart`, `RibosomeTranslationStart` | super blocks |
| `CutDNA...` (5 functions), `LinkDNA...` (5 functions) | serial phase |
| any function unknown here | serial phase |

* `GetRequiredLevelOfChemicalReactionForVoxelSpaceBlocks` – changed: the level of the special function is taken into account together with the sizes of the products.
* `MaximalNumberOfParticlesInLinkedGroupForVoxelSpaceBlocks` (64), `CollectLinkedGroupOfParticleForVoxelSpaceBlocks`,
  `ExtendBoundingBoxByLinkedGroupOfParticleForVoxelSpaceBlocks` – new: all particles linked through links of links, and the bounding box of the whole complex.
* `GetRequiredLevelOfParticleOfVoxelSpaceBlockAndCorrectItsCenter` – changed: for a particle with links the bounding box of the whole complex decides the level
  (the center of the particle itself still decides which block owns it).
* `MoveLinkedGroupOfParticlesInDiffusionInsideVoxelSpaceBlock` – new, and `MoveParticleInDiffusionInsideVoxelSpaceBlock` calls it for a particle with links:
  the particle with the smallest unique id moves the whole complex, a complex holding a nucleotide of DNA or RNA does not move at all.
* `ExecuteWorkerThreadForVoxelSpaceBlocks` – new: the worker sets the flag against ghost particles at its start, hands over the two counters at its end.
* `SumCountersOfWorkerThreadsToStatisticsOfExecutionInVoxelSpaceBlocks` and `PrintStatisticsOfExecutionInVoxelSpaceBlocks` – new: the two counters are summed and printed.

## 8. `CellEngineProject/CellEngineVoxelSpaceBlocksForThreads.h` (+10 / −1)

* `NucleicAcidsAndLinkedParticlesReactionsInSerialPhase` – **default changed from `true` to `false`**. `true` now means only the old conservative rule of the
  sectors (every sector with a nucleic acid or a linked particle, and every reaction with a special function, in the serial phase), kept for comparison.
* `ParticlesNotFoundByUniqueId`, `WritesOutsideExclusiveRegion` – new counters in the statistics of an execution and in the data of a worker.
* `GroupOfLinkedParticles` – new reused buffer of one complex in the data of a worker, so no memory is allocated during the execution.

No structure and no class was removed or renamed in this file.

## New checks in the test (17 of them, 63 in total)

* `FOUR TIMES FEWER SECTORS IN THE SERIAL PHASE THAN WITH THE OLD RULE` and `TIME OF THE SERIAL PHASES SHORTER THAN WITH THE OLD RULE`
  (mode `dnacell`: `DNAIdentifier` is set to the kind of about a third of the particles, so nucleotides lie in nearly every sector, as in your cell)
* `TRANSCRIPTION AND TRANSLATION STEP BY STEP IN THE BLOCKS LEVEL`, `DOCKING TO DNA OR RNA IN THE SUPER BLOCKS LEVEL`,
  `CUTTING AND LINKING OF STRANDS IN THE SERIAL PHASE`, and the unknown function on the safe side (mode `dna`)
* `BACK POINTER OF THE NUCLEOTIDE POINTS AT THE DOCKED PARTICLE`, set and cleared (mode `dna`)
* `COMPLEXES OF LINKED PARTICLES MOVE AS ONE BODY (no complex torn apart by diffusion)` (mode `diffusion`)
* `no unique id asked for in a block which does not hold it` and `no write refused outside the exclusive region` in several modes
