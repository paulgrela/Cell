#!/bin/bash
# Builds and runs the tests of the molecular dynamics module outside CellEngine.
# Usage:  ./BuildAndRunTests.sh <directory with 117E.pdb dna.pdb dna-rna.pdb> [number of threads] [number of MPI processes]
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
STRUCTURES="${1:-.}"; THREADS="${2:-4}"; PROCESSES="${3:-4}"
P="$HERE/mds/CellEngineMolecularDynamicsSimulation"
CORE="${P}SystemBuilder.cpp ${P}ForceEngine.cpp ${P}NeighborList.cpp ${P}ParallelExecution.cpp ${P}FlexibleMolecules.cpp ${P}RigidBodies.cpp"
g++ -std=c++23 -O3 -pthread ${P}Tests.cpp $CORE -o "$HERE/MDSTests"
"$HERE/MDSTests" "$STRUCTURES" "$HERE/TestData" "$THREADS"
if command -v mpicxx > /dev/null; then
    mpicxx -std=c++23 -O3 -pthread ${P}TestsMPI.cpp ${P}ParallelExecutionMPI.cpp $CORE -o "$HERE/MDSTestsMPI"
    mpirun --oversubscribe -np "$PROCESSES" "$HERE/MDSTestsMPI" "$STRUCTURES" 1 1
    mpirun --oversubscribe -np "$PROCESSES" "$HERE/MDSTestsMPI" "$STRUCTURES" 2 2
fi
