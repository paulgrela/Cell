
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


// [VOXEL THREADS 2026-12] ADDED - when defined, a nucleotide of DNA keeps an atomic back pointer to the particle docked to it, which lets
// a special reaction at a promoter run inside a parallel phase instead of being deferred to the serial phase. Comment it out to measure
// the execution time without the back pointer.
#define BACK_POINTER_FROM_DNA_TO_PARTICLE_DOCKED_TO_DNA

#define SHORTER_CODE

#endif
