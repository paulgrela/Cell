
#ifndef CONDITIONAL_COMPILATION_CONSTANTS_H
#define CONDITIONAL_COMPILATION_CONSTANTS_H


#define COMPUTE_MOLECULAR_DYNAMICS_

#define CONTAINERS_FOR_SPEED

#define EXTENDED_RAM_MEMORY_

#define USE_OPENGL


#define NEIGHBOR_PARALLEL_TASKS_POSITIONS_

#define SIMULATION_DETAILED_DEBUG_LOG_

#define SIMULATION_DETAILED_DEBUG_LOG_GRAPHICS_


#define SIMULATION_DETAILED_DEBUG_LOG_DIFFUSION_

#define SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION_

#define SIMULATION_DETAILED_DEBUG_LOG_CHEMICAL_REACTION_ONLY_FOR_FULL_ATOM_SIMULATION_


#define SIMULATION_DETAILED_DEBUG_LOG_CHECKING_CORRECTNESS_PARTICLES_POSITION_IN_SECTOR_


#define SHORTER_CODE


// [VOXEL THREADS DNA 2026-12] NEW: back pointer from a DNA or RNA nucleotide to the particle docked to it (polymerase, ribosome, repressor, protein).
// The pointer is read and written through std::atomic_ref, so a thread which does not own the nucleotide may read it without a data race.
// Add the ending underscore to the name (BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA_) to compile without the back pointer and to compare the time of execution.

#define BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA

#endif
