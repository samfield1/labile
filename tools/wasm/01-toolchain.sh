#!/bin/bash
# Toolchain for compiling tblite to wasm32: emsdk + LLVM Flang (r-wasm/flang-wasm, webR's
# patched LLVM with a wasm32-unknown-emscripten Fortran runtime). Run on a Linux build box
# (tested on Amazon Linux 2023, m8azn.6xlarge); never on Samuel's workstation.
set -euxo pipefail
sudo dnf install -y -q git cmake ninja-build gcc gcc-c++ gcc-gfortran make xz bzip2 patch tmux \
  python3.11 python3.11-pip

# emscripten needs Python >= 3.10; AL2023's python3 is 3.9
mkdir -p ~/bin
ln -sf /usr/bin/python3.11 ~/bin/python3
ln -sf /usr/bin/python3.11 ~/bin/python
cat > ~/env.sh <<'ENV'
export PATH=$HOME/bin:$PATH
export EMSDK_PYTHON=python3.11
source $HOME/emsdk/emsdk_env.sh >/dev/null 2>&1
export PATH=$HOME/bin:$PATH
ENV

# Pinned to the versions that built app/src/vendor/tblite (2026-12-14). Emscripten 7.0.5 is the
# `emcc --version` the build box printed (8a4769663e53a3b44b1da03809cb079b45e032a4).
EMSDK_VERSION=7.0.5
FLANG_WASM_REF=2ca3981

[ -d ~/emsdk ] || git clone -q https://github.com/emscripten-core/emsdk.git ~/emsdk
(cd ~/emsdk && EMSDK_PYTHON=python3.11 ./emsdk install $EMSDK_VERSION && EMSDK_PYTHON=python3.11 ./emsdk activate $EMSDK_VERSION)
source ~/env.sh
emcc --version | head -1

[ -d ~/flang-wasm ] || git clone -q https://github.com/r-wasm/flang-wasm.git ~/flang-wasm
cd ~/flang-wasm
git checkout -q $FLANG_WASM_REF   # flang-wasm32-int64.patch was written against this commit
make -j"$(nproc)" all
make install
ls -la host/bin wasm/lib 2>/dev/null | head -40

# flang-wasm as shipped models host `long` as 32-bit (right for size_t) but the host's int64_t is
# also `long`, so every runtime entry point taking or returning std::int64_t/uint64_t was lowered
# with i32 where libFortranRuntime (wasm32) has i64; nint(kind=8) likewise called 32-bit lround.
# tblite hits these (SystemClock, Repeat, Spread, DescriptorAt, I/O inquire, toml-f nint).
# The patch spells those runtime API types `long long` and maps nint->i64 to llvm.llround.
cd ~/flang-wasm/llvm-project
git apply --check ~/flang-wasm32-int64.patch 2>/dev/null && git apply ~/flang-wasm32-int64.patch
cd ~/flang-wasm && ninja -C build flang && make install
