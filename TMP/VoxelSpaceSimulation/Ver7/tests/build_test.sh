#!/bin/bash
# Builds the headless test of the voxel space blocks (and the headless ImGui frame test) against the objects of the project build.
# ImGui core is compiled separately with asserts on (-O1 -g, no NDEBUG) so IM_ASSERT catches wrong ID stack / Begin-End / format use.
set -e
P=/home/claude/repos/Cell/CellEngineProject
B=/home/claude/build-cell
T=/home/claude/work/test
INCLUDES=$(grep '^CXX_INCLUDES' $B/CMakeFiles/CellEngineProject.dir/flags.make | sed 's/^CXX_INCLUDES = //')
for F in imgui imgui_draw imgui_widgets imgui_tables imgui_demo; do
    if [ ! -f $T/imgui_dbg/$F.o ]; then c++ -O1 -g -std=gnu++23 -I$P/extern/imgui -c $P/extern/imgui/$F.cpp -o $T/imgui_dbg/$F.o; fi
done
c++ -fopenmp -O3 -std=gnu++23 $INCLUDES -I$P -c $T/CellEngineVoxelSpaceBlocksTest.cpp -o $T/CellEngineVoxelSpaceBlocksTest.o
OBJECTS=$(find $B/CMakeFiles/CellEngineProject.dir -name '*.o' ! -name 'CellEngineMain.cpp.o' | sort)
LIBS=$(cat $B/CMakeFiles/CellEngineProject.dir/link.txt | tr ' ' '\n' | grep -v '\.o$' | grep -E '^-L|^-Wl|^-l|\.a$|\.so$' | tr '\n' ' ')
c++ -fopenmp -O3 -o $T/CellEngineVoxelSpaceBlocksTest $T/CellEngineVoxelSpaceBlocksTest.o $T/imgui_dbg/*.o $OBJECTS $LIBS
echo BUILD OK
