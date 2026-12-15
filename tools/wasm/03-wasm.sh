#!/bin/bash
# tblite -> wasm32-unknown-emscripten with LLVM Flang (flang-wasm) + reference LAPACK, then the
# C harness linked with emcc and run under node. Needs 01-toolchain.sh and 02-native.sh first.
set -euxo pipefail
source ~/env.sh
export PATH=$HOME/.local/bin:$PATH            # cmake >= 3.24 (pip) knows LLVMFlang
FLANG=$HOME/flang-wasm/host/bin/flang
RT=$HOME/flang-wasm/wasm/lib/libFortranRuntime.a
export EM_LLVM_ROOT=$HOME/flang-wasm/host/llvm/bin   # emscripten LLVM with flang-wasm's patched wasm-ld
P=$HOME/wasm-prefix
mkdir -p $P

# 1. reference LAPACK + BLAS (netlib) for wasm32
[ -d ~/lapack ] || git clone -q --depth 1 -b v3.12.1 https://github.com/Reference-LAPACK/lapack.git ~/lapack
# FortranCInterface cannot detect name mangling from wasm objects and VERIFY then aborts the
# configure; drop VERIFY so LAPACK falls back to its predefined mangling header (lowercase_).
sed -i 's/^  FortranCInterface_VERIFY()/  # FortranCInterface_VERIFY()  (disabled for wasm)/' ~/lapack/LAPACKE/include/CMakeLists.txt
rm -rf ~/lapack/_wasm
emcmake cmake -G Ninja -S ~/lapack -B ~/lapack/_wasm -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_COMPILER=$FLANG -DCMAKE_Fortran_COMPILER_WORKS=ON \
  -DBUILD_SHARED_LIBS=OFF -DCBLAS=OFF -DLAPACKE=OFF -DBUILD_TESTING=OFF \
  -DCMAKE_INSTALL_PREFIX=$P
cmake --build ~/lapack/_wasm
cmake --install ~/lapack/_wasm

# 2. tblite + Fortran deps (fetched by tblite's CMake) for wasm32, no OpenMP
cat > ~/lapack-target.cmake <<CM
if(NOT TARGET LAPACK::LAPACK)
  add_library(LAPACK::LAPACK INTERFACE IMPORTED GLOBAL)
  set_target_properties(LAPACK::LAPACK PROPERTIES INTERFACE_LINK_LIBRARIES "$P/lib/liblapack.a;$P/lib/libblas.a")
  add_library(BLAS::BLAS INTERFACE IMPORTED GLOBAL)
  set_target_properties(BLAS::BLAS PROPERTIES INTERFACE_LINK_LIBRARIES "$P/lib/libblas.a")
  set(LAPACK_FOUND TRUE)
  set(BLAS_FOUND TRUE)
endif()
CM
cd ~/tblite && rm -rf _wasm
emcmake cmake -G Ninja -S . -B _wasm -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_COMPILER=$FLANG -DCMAKE_Fortran_COMPILER_WORKS=ON \
  -DCMAKE_PROJECT_INCLUDE=$HOME/lapack-target.cmake \
  -DWITH_OpenMP=OFF -DWITH_TESTS=OFF -DBUILD_SHARED_LIBS=OFF
cmake --build _wasm --target tblite-lib

# 3. harness: C -> wasm, linked with the Fortran runtime; node reads geometry files via NODERAWFS
emcc -O2 -I include -o ~/harness.js ~/harness.c _wasm/libtblite.a $(find _wasm/_deps -name '*.a') \
  $P/lib/liblapack.a $P/lib/libblas.a $RT \
  -sNODERAWFS=1 -sALLOW_MEMORY_GROWTH=1 -sSTACK_SIZE=8MB -sEXIT_RUNTIME=1 --profiling-funcs
ls -la ~/harness.js ~/harness.wasm
for meth in GFN1 GFN2; do for g in water da_endo_ts strychnine taxol; do
  node ~/harness.js $meth ~/geom/$g.xyz 5 > ~/out_wasm_${meth}_$g.txt
done; done
head -2 ~/out_wasm_*.txt
