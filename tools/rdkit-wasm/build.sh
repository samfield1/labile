#!/bin/bash
# RDKit MinimalLib -> WebAssembly, step 2 of 2: configure, patch, build. Runs ON THE BUILD BOX after
# setup.sh. Expects labile_ext.cpp next to this script (launch.sh pushes it to ~/rdkit-wasm/).
#
# Output: ~/out/RDKit_minimal.mjs + RDKit_minimal.wasm (ES6 module, MODULARIZE, env web,worker,node).
# Patch to RDKit: Code/MinimalLib/CMakeLists.txt gets labile_ext.cpp in the RDKit_minimal target
# and DistGeomHelpers, ForceFieldHelpers, DetermineBonds, ChemTransforms in its library list;
# jswrapper.cpp is untouched, so the stock API keeps working next to labile_*.
# Options that differ from RDKit's own docker build: RDK_BUILD_XYZ2MOL_SUPPORT=ON (DetermineBonds),
# ChemDraw (CDXML/CDX) support ON with a wasm expat, no freetype, no InChI, no MCS/MMPA/molzip, ES6 module output, 1 MB stack.
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source ~/env.sh
RD=$HOME/src/rdkit
ML=$RD/Code/MinimalLib
cp "$HERE/labile_ext.cpp" "$ML/labile_ext.cpp"

# idempotent patch
if ! grep -q labile_ext "$ML/CMakeLists.txt"; then
  sed -i 's/add_executable(RDKit_minimal jswrapper.cpp minilib.cpp JSONParsers.cpp)/add_executable(RDKit_minimal jswrapper.cpp minilib.cpp JSONParsers.cpp labile_ext.cpp)/' "$ML/CMakeLists.txt"
  sed -i 's/target_link_libraries(RDKit_minimal ${MINIMAL_LIB_LIBRARIES})/target_link_libraries(RDKit_minimal ${MINIMAL_LIB_LIBRARIES} DistGeomHelpers ForceFieldHelpers DetermineBonds ChemTransforms)/' "$ML/CMakeLists.txt"
fi
grep -n "labile_ext\|DetermineBonds" "$ML/CMakeLists.txt"

BOOST=$HOME/opt/boost
EH="-fwasm-exceptions"
mkdir -p "$RD/build" && cd "$RD/build"
emcmake cmake -DRDK_BUILD_FREETYPE_SUPPORT=OFF -DRDK_BUILD_MINIMAL_LIB=ON \
  -DRDK_BUILD_BOOST_PYTHON_WRAPPERS=OFF -DRDK_BUILD_NANOBIND_WRAPPERS=OFF \
  -DRDK_BUILD_CPP_TESTS=OFF -DRDK_BUILD_INCHI_SUPPORT=OFF \
  -DRDK_USE_BOOST_SERIALIZATION=OFF -DRDK_OPTIMIZE_POPCNT=OFF -DRDK_BUILD_THREADSAFE_SSS=OFF \
  -DRDK_BUILD_DESCRIPTORS3D=OFF -DRDK_TEST_MULTITHREADED=OFF \
  -DRDK_BUILD_CHEMDRAW_SUPPORT=ON -DEXPAT_INCLUDE_DIR=$HOME/opt/expat/include -DEXPAT_LIBRARY=$HOME/opt/expat/lib/libexpat.a -DRDK_BUILD_MAEPARSER_SUPPORT=OFF -DRDK_BUILD_COORDGEN_SUPPORT=ON \
  -DRDK_BUILD_XYZ2MOL_SUPPORT=ON \
  -DRDK_BUILD_MINIMAL_LIB_MCS=OFF -DRDK_BUILD_MINIMAL_LIB_MOLZIP=OFF -DRDK_BUILD_MINIMAL_LIB_MMPA=OFF \
  -DRDK_BUILD_MINIMAL_LIB_RGROUPDECOMP=ON \
  -DBoost_DIR=$BOOST/lib/cmake/Boost-1.87.0 \
  -Dboost_headers_DIR=$BOOST/lib/cmake/boost_headers-1.87.0 \
  -DRDK_BUILD_SLN_SUPPORT=OFF -DRDK_USE_BOOST_IOSTREAMS=OFF \
  -DZLIB_INCLUDE_DIR=$HOME/opt/zlib/include -DZLIB_LIBRARY=$HOME/opt/zlib/lib/libz.a \
  -DCMAKE_CXX_FLAGS="$EH -O3 -DNDEBUG" \
  -DCMAKE_C_FLAGS="$EH -O3 -DNDEBUG -DCOMPILE_ANSI_ONLY" \
  -DCMAKE_EXE_LINKER_FLAGS="$EH -s STACK_OVERFLOW_CHECK=1 -s STACK_SIZE=1048576 -s USE_PTHREADS=0 -s ALLOW_MEMORY_GROWTH=1 -s MAXIMUM_MEMORY=4GB -s MODULARIZE=1 -s EXPORT_ES6=1 -s ENVIRONMENT=web,worker,node -s EXPORT_NAME=initRDKitModule --emit-tsd RDKit_minimal.d.mts" ..

make -j"$(nproc)" RDKit_minimal 2>&1 | tail -40
mkdir -p ~/out
cp Code/MinimalLib/RDKit_minimal.js ~/out/RDKit_minimal.mjs
cp Code/MinimalLib/RDKit_minimal.wasm ~/out/
cp Code/MinimalLib/RDKit_minimal.d.mts ~/out/ 2>/dev/null || true
ls -la ~/out
echo build done
