#!/bin/bash
# Browser module: tblite C API as an ES6 emscripten module (tblite.mjs + tblite.wasm), no
# filesystem, all tblite_* entry points exported. Run after 03-wasm.sh.
set -euxo pipefail
source ~/env.sh
export EM_LLVM_ROOT=$HOME/flang-wasm/host/llvm/bin
P=$HOME/wasm-prefix
cd ~/tblite
FUNCS=$($EM_LLVM_ROOT/llvm-nm --defined-only _wasm/libtblite.a 2>/dev/null | awk '$2=="T" && $3 ~ /^tblite_/ {print "_"$3}' | sort -u | paste -sd, -)
mkdir -p ~/web
emcc -O2 -o ~/web/tblite.mjs _wasm/libtblite.a $(find _wasm/_deps -name '*.a') \
  $P/lib/liblapack.a $P/lib/libblas.a $HOME/flang-wasm/wasm/lib/libFortranRuntime.a \
  -sMODULARIZE=1 -sEXPORT_ES6=1 -sENVIRONMENT=web,worker,node -sALLOW_MEMORY_GROWTH=1 \
  -sSTACK_SIZE=8MB -sEXPORTED_FUNCTIONS=_malloc,_free,$FUNCS \
  -sEXPORTED_RUNTIME_METHODS=HEAPF64,HEAP32,UTF8ToString,getValue,setValue
ls -la ~/web
node ~/smoke.mjs
