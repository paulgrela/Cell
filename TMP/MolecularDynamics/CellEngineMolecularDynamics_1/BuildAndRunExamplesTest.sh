#!/bin/bash
# Builds and runs the test of the examples with the real classes of CellEngine.
# First copy the files of the directory mds of this package into CellEngineProject/mds of your repository.
# Usage:  ./BuildAndRunExamplesTest.sh <path to CellEngineProject> <path to 117E.pdb> [number of threads] [number of MPI processes]
set -e
PDB="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
cd "$1"
INC="-I. -Iinclude -Imds $(for d in $(find ../Common -type d); do printf -- '-I%s ' "$d"; done)"
P=mds/CellEngineMolecularDynamicsSimulation
mpicxx -std=c++23 -O3 -pthread $INC ${P}ExamplesTest.cpp ${P}Examples.cpp ${P}ParallelExecutionMPI.cpp ${P}SystemBuilder.cpp ${P}ForceEngine.cpp ${P}NeighborList.cpp ${P}ParallelExecution.cpp ${P}FlexibleMolecules.cpp ${P}RigidBodies.cpp \
       CellEngineColors.cpp srcsb7/sb7color.cpp ../Common/Logger/Logger.cpp ../Common/DateTimeUtils/DateTimeUtils.cpp ../Common/StringUtils/StringUtils.cpp -o MDSExamplesTest
mpirun --oversubscribe -np "${4:-1}" ./MDSExamplesTest "$PDB" "${3:-4}"
