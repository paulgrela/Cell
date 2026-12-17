#!/bin/bash
# Builds the headless test program of the voxel space blocks against an existing CMake build directory of CellEngineProject (Linux).
# Usage:   tests/build_test.sh /path/to/Cell/CellEngineProject /path/to/build/directory [output directory]
# Then:    <output directory>/CellEngineVoxelSpaceBlocksTest all      (or: imgui diffusion reactions determinism nucleic speed block64 odd determined old big)
# The program uses all objects of the project except CellEngineMain.cpp.o (build the project first).
# ImGui core is compiled once more with asserts on (-O1 -g, NDEBUG not defined) and linked before libimgui.a, so in the mode "imgui"
# IM_ASSERT stops the test on a wrong ID stack, a missing End() or a wrong use of a widget.
set -e
SRC=$(realpath "$1")
BUILD=$(realpath "$2")
TESTS=$(dirname "$(realpath "$0")")
OUT=$(realpath -m "${3:-$TESTS/out}")
mkdir -p "$OUT/imgui_dbg"

INCLUDES=$(sed -n 's/^CXX_INCLUDES = //p' "$BUILD/CMakeFiles/CellEngineProject.dir/flags.make")

for F in imgui imgui_draw imgui_widgets imgui_tables imgui_demo; do
    [ -f "$OUT/imgui_dbg/$F.o" ] || c++ -O1 -g -std=gnu++23 -I"$SRC/extern/imgui" -c "$SRC/extern/imgui/$F.cpp" -o "$OUT/imgui_dbg/$F.o"
done

c++ -fopenmp -O3 -std=gnu++23 $INCLUDES -I"$SRC" -c "$TESTS/CellEngineVoxelSpaceBlocksTest.cpp" -o "$OUT/CellEngineVoxelSpaceBlocksTest.o"

OBJECTS=$(find "$BUILD/CMakeFiles/CellEngineProject.dir" -name '*.o' ! -name 'CellEngineMain.cpp.o' | sort)
LIBS=$(tr ' ' '\n' < "$BUILD/CMakeFiles/CellEngineProject.dir/link.txt" | grep -v '\.o$' | grep -E '^-L|^-Wl|^-l|\.a$|\.so$' | tr '\n' ' ')

# libraries in link.txt may be given relative to the build directory
cd "$BUILD"
c++ -fopenmp -O3 -o "$OUT/CellEngineVoxelSpaceBlocksTest" "$OUT/CellEngineVoxelSpaceBlocksTest.o" "$OUT"/imgui_dbg/*.o $OBJECTS $LIBS
echo "BUILD OK: $OUT/CellEngineVoxelSpaceBlocksTest"
