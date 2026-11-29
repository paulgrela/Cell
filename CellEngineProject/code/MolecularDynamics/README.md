# CellEngine - local molecular dynamics module

Namespace `CellEngineMDS`, files `mds/CellEngineMolecularDynamicsSimulation*.h/.cpp`, C++23, Standard C++ Threads + MPI.
Written from scratch for CellEngine (no code of GROMACS, CHARMM, AMBER, OpenMM or other packages is used).

## Three simulation classes - which one when

| Class | What moves | Time step | Use it in the cell for |
|---|---|---|---|
| `CellEngineAllAtomMolecularDynamicsSimulation` | every heavy atom | 2 fs | one or a few particles for ps - ns: reacting atoms coming together, relaxation after a reaction, internal motion of one machine |
| `CellEngineCoarseGrainedMolecularDynamicsSimulation` | one bead per amino acid / nucleotide | 10 fs | large machines (ribosome, RNA polymerase, degradosome) for ns - microseconds |
| `CellEngineRigidBodyBrownianDynamicsSimulation` | whole particles as rigid bodies (translation + rotation) | 1 ps | a whole crowded sector for ns - microseconds: diffusion with collisions and rotation, removing overlaps |

Water is never simulated as molecules. It acts through friction and random forces (Langevin / Brownian dynamics) and through
screening of charges (Debye-Hueckel), both computed from the constants of the cell in `...EnvironmentConstants.h`
(JCVI-syn3A, Mycoplasma genitalium, Escherichia coli).

## Files

| File | Content |
|---|---|
| `...Types.h` | units, vectors, quaternions, interaction terms, `MolecularDynamicsSystem` |
| `...EnvironmentConstants.h` | temperature, ionic strength, viscosity, dielectric constant, crowding of the three bacteria |
| `...ForceFieldParameters.h` | elements, charges of chemical groups, parameters of the structure based models, non-bonded switches |
| `...ParticlesProvider.h` | dependency injection of particles: `IParticlesProvider`, adapter for CellEngine `Particle`, in-memory provider |
| `...ParallelExecution.h/.cpp` | thread pool (std::thread), `IProcessGroup`, balanced division of atoms, counter based random numbers |
| `...ParallelExecutionMPI.h/.cpp` | `MPIProcessGroup`, serialization, leader - worker teams (`MolecularDynamicsProcessTeam`) |
| `...NeighborList.h/.cpp` | cell grid and lists of neighbors |
| `...SystemBuilder.h/.cpp` | topology from particles (bonds, angles, dihedrals, native contacts), AMBER prmtop reader, write-back |
| `...ForceEngine.h/.cpp` | all forces and energies |
| `...FlexibleMolecules.h/.cpp` | classes 1 and 2: Langevin BAOAB integrator, minimization |
| `...RigidBodies.h/.cpp` | class 3: Brownian dynamics of rigid bodies |
| `...Examples.h/.cpp` | **examples of use inside CellEngine**: a selected group of particles, a part of the particles of a chosen sector, a whole sector, a machine, MPI |
| `...ExamplesTest.cpp` | program (own `main`) that runs the examples with the real classes `Particle`, `ParticlesContainer`, `CellEngineConfigDataObject` and checks the results |
| `...CellEngineIntegration.h` | ready functions that connect CellEngine particles and sectors with the classes (the only file including CellEngine headers) |
| `...Tests.cpp`, `...TestsMPI.cpp` | test programs (own `main`, not part of the CellEngine target) |

## Build and test

```
./BuildAndRunTests.sh <directory with 117E.pdb dna.pdb dna-rna.pdb> [threads] [MPI processes]
```

The examples with the real CellEngine classes (copy `mds/*` into `CellEngineProject/mds` first):

```
./BuildAndRunExamplesTest.sh <path to CellEngineProject> <path to 117E.pdb> [threads] [MPI processes]
```

`CMakeLinesToAdd.txt` has the lines for `CMakeLists.txt` and `HeliosCMakeLists.txt`. `TestResults.txt` is the output of the tests on the machine where
the module was written (2 cores). `TestData/` holds the AMBER files of a 12 residue peptide and the reference energies and forces computed by OpenMM
(`make_reference.py` creates them again; it needs the Python packages openmm and parmed).

## Minimal use inside CellEngine

```cpp
#include "mds/CellEngineMolecularDynamicsSimulationCellEngineIntegration.h"
using namespace CellEngineMDS;

// once
CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
MolecularDynamicsSystemBuilder Builder(Environment);
auto Parallel = ParallelExecutionContext::Create(NumberOfThreads);

// a crowded sector for 1 ns
SimulateSectorWithRigidBodyBrownianDynamics(Particles[X][Y][Z].Particles, SectorMinimum, SectorMaximum, Builder, Environment, Parallel, 1000);

// two particles before a reaction, all atoms, 10 ps, neighbors frozen
SimulateParticlesWithAllAtomMolecularDynamics({ &Particle1, &Particle2 }, Neighbors, Builder, Environment, Parallel, 5000);
```

With MPI: see the top of `...ParallelExecutionMPI.h` and `...TestsMPI.cpp` (the leader calls `Team.StartFlexibleSimulation(...)`, `Team.RunSteps(...)`;
workers call `Team.ServeAsWorker()`).

## Known limits

- The structure based models keep every molecule near the structure it has in the cell. They do not predict folding or new binding modes.
  A classical force field can be used per particle kind (AMBER prmtop + inpcrd); it runs with 1 fs steps (no bond constraints) and simple implicit water (no Generalized Born).
- Constants marked `[E]` in `...EnvironmentConstants.h` are estimates. Nothing was calibrated against experiments. In the rigid body dynamics the slowdown of
  diffusion comes only from collisions; to match measured diffusion in the cytoplasm calibrate `IntermolecularInteraction = LennardJones` with `IntermolecularEpsilonScale`, or the viscosity.
- No hydrodynamic interactions. No periodic boundaries (not needed for local simulations; a box with soft walls is available).
- MPI: every step all processes of one team receive all positions. This helps up to roughly 100 - 200 cores per system (threads first, MPI between nodes);
  thousands of cores are reached by many teams working at the same time on different sectors or machines. Tested here on 2 cores with up to 7 processes:
  correctness (bit identical results) is proven, speed on a supercomputer is not measured.
- Assemblies of several particles take their current structure as native each time they are built (single particles use the structure remembered for their kind).
- Residues are recognized from the order and names of atoms because `CellEngineAtom` has no residue number.
- One bead per residue is too coarse for short double helices standing alone; use all heavy atoms for them.
