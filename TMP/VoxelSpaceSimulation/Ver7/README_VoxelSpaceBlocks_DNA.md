# CellEngine – DNA and RNA in the parallel phases – v7

Base: branch `FullAtomSimulation`, commit `bc12cd8` (your commit with v6 integrated).
10 files changed, **+314 / −4 lines**. Every change is marked in the code with the comment `[VOXEL THREADS DNA 2026-12]`
and has `NEW:` or `CHANGED:` with `Before:` where a line was replaced.

`GetAllPossibleReactionsFromParticlesInProximity()` is **not touched** – not its signature, not its body, not its behaviour.

## What was wrong and what is new

The old rule sent a whole sector to the serial phase as soon as it held **one** nucleotide or one linked particle. In JCVI-syn3A the
chromosome lies in nearly every sector, so 7778 of your 10240 sectors went to one core: 0.59 s of your 0.68 s with 64 threads.

The new rule asks **what the chosen reaction writes**, not what lies in the sector:

| reaction | level | parallel? |
|---|---|---|
| no special function (ordinary metabolism) | blocks | yes, 8 colors of blocks |
| `PolymeraseRNATranscriptionContinue...`, `RibosomeTranslationContinue...` | blocks | yes – **the polymerase walking along a gene, the bulk of the work of a long run** |
| `PolymeraseRNATranscriptionStart...`, `PolymeraseRNATranscriptionFullStart...`, `RibosomeTranslationStart...` | super blocks | yes, 8 colors of super blocks |
| `CutDNA...`, `LinkDNA...` (Prev and Next are rewritten) | serial phase | no – and this is what makes every read of a chain safe |
| a special function unknown to the classification | serial phase | no (safe side – add new functions to the classification) |

**Reading the chain is free.** `GoSomeNucleotides` and `GoToGenomeIndex` walk the pointers `Prev` and `Next` and read only fields which no
thread changes during the parallel phases (`ParticleKindId`, `ChainId`, `GenomeIndex`, `Prev`, `Next`, `PairedNucleotidePtr`). Nucleotides of a
chain never move and are never erased, and addresses of particles stay valid, because the particles of a block live in nodes of a map which are
moved between blocks without moving the particle itself. So **no transfer of nucleotides into a thread is needed and no lock is needed** – your
own conclusion, and the code now relies on it. The cutting and linking reactions are the only ones which change a chain, and they are the only
ones in the serial phase, where no other thread walks any chain.

## Measured in the test of "DNA in nearly every sector"

The test sets `DNAIdentifier` to the kind of about a third of the particles, so nucleotides lie in nearly every sector, as in your cell:

| | sectors to the serial phase | time of the serial phases |
|---|---|---|
| old rule of the sectors | **5120 of 5120 (100 %)** | 1.00 (reference) |
| new rule of the reactions | **754 (15 %)**, 843 to super blocks | shorter in every run |

Mass is conserved, no consistency error, no broken link, and **the same number of reactions** (within a few percent – the draws differ
because a sector of the blocks level draws with the seed of its own level).

## The back pointer from a nucleotide to the particle docked to it

New constant in `Cell/Common/Compilation/ConditionalCompilationConstants.h`:

```cpp
#define BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA
```

Add the ending underscore (`..._DOCKED_TO_DNA_`) to compile **without** the back pointer and to compare the time of execution, exactly as you asked.

With the constant defined, `Particle` holds `ParticleDockedToThisParticlePtr`, written by `AddNewLinkToParticle` and cleared by
`RemoveLastLinkToParticle` and by `DeleteLinkedParticlesPointersList`. It is read and written through **`std::atomic_ref`**, not `std::atomic`:
`std::atomic` would make `Particle` non-copyable and break every container and every file reader of the project, while `atomic_ref` keeps the
field a plain pointer. 8 bytes per particle – 17 MB for 2.1 M particles against the 8.6 GB of the voxel array of 1024³.

Why it is needed: `LinkedParticlesPointersList` is the one field of a nucleotide which another thread may be writing, and a `std::vector`
being appended to while another thread reads it is a crash, not a theory. With the back pointer a thread walking the chain asks
`GetParticleDockedToThisParticle()` / `IsAnyParticleDockedToThisParticle()` and the read is always well defined. The renderer has the same
problem when it reads particles while the simulation runs.

One rule to keep the results reproducible: a reaction may **decide** only on occupancy inside its own exclusive region. A remote read is legal
and well defined, but a decision taken on it would depend on which thread was first and the fingerprints would stop matching.

**Your remark about longer promoter sequences is taken into account.** Nothing in the new rule depends on the length of `"TATAAT"`: the docking
reactions are classified by their function, not by their sequence, they get the exclusive region of the super blocks, and if a write would still
leave that region, it writes nothing, the counter `writes refused outside exclusive region` grows and the sector is given to the next level,
where the region is larger (the serial phase has the whole space). So a promoter of any length is handled correctly, and the statistics say
how often the larger region was needed.

## Complexes of linked particles are one body

A particle linked to others (polymerase with its RNA, ribosome with the protein in building, a protein docked to DNA) never diffuses alone any
more. The particle with the smallest unique id of the complex moves the whole complex by one vector, and a complex which holds a nucleotide of
DNA or RNA does not move at all. The bounding box of the **whole complex** decides the level of the particle, so a large complex gets the larger
exclusive region of the super blocks or of the serial phase. Before v7 diffusion moved every particle of a complex on its own, which would pull a
polymerase off its RNA – the new test `COMPLEXES OF LINKED PARTICLES MOVE AS ONE BODY` fails on the old code and passes now.

## The lookup of a particle by its unique id

`GetParticleFromUniqueId` was `GetParticles()[ParticleUniqueId]` – `operator[]` of the map, which on a miss **creates a default particle (no kind,
no voxels) and inserts it**. In a worker of the voxel space blocks, which holds the particles of one block only, such a ghost particle would then be
found by the next collecting of particles, by the checking of consistency, by the counters and by the gathering to the main container. In the
workers the particle is now only looked for; a miss is counted and logged. `find` and `operator[]` cost the same on a hit, so nothing is slower.
The full atom simulation keeps the former behaviour.

Two new counters in the log and in the statistics of an execution, both should stay 0:

```
particles not found by unique id = 0   writes refused outside exclusive region = 0
```

## What is still not parallel, honestly

* initiation of transcription or translation whose target lands outside the exclusive region of a super block – it writes nothing and is retried
  in the serial phase (a few events per step instead of 7778 sectors)
* cutting and linking of strands – a thread walking a chain cannot be stopped, so these must not run beside a walk
* far migration of particles and the bookkeeping of the barrier, as before – microseconds

## Tests

`tests/CellEngineVoxelSpaceBlocksTest.cpp`, built with `tests/build_test.sh` against the objects of the project.

* **63 checks, all pass** (46 in v6 – 17 new checks)
* **determinism:** bitwise identical fingerprints for 1, 2, 3 and 4 worker threads, with complexes of linked particles and with the new rule
* **ThreadSanitizer, no suppressions: 0 warnings** in the modes `dnacell`, `dna`, `nucleic`, `reactions`, `diffusion` (32 checks under TSAN)
* **classification:** unit tests of all 15 special reaction functions of DNA and RNA, of a reaction without a special function and of an unknown function
* **back pointer:** unit tests that it is set, read and cleared
* **speed, v6 against v7 alternately on the same machine** (256³, ~129 000 particles, 20 steps, median of 3):

| workers | v6 | v7 |
|---|---|---|
| 1 | 207.7 ms/step | 201.9 ms/step |
| 2 | 115.5 ms/step | 113.2 ms/step |

No slowdown – the differences are below the noise of the machine.

## What to run on your computer

1. Build with the new constant and run your 64-thread configuration. The option "DNA, RNA, linked, special reactions in serial phase" is **off**
   by default now; switch it on to get the old behaviour for a comparison.
2. Look at the two new counters in the log – both should be 0.
3. Set `Seed` to a fixed value (777) and compare the results of 8 and 64 threads: they must be identical.
4. Then measure again with `BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA_` (with the underscore) to see what the back pointer costs.
