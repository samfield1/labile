#!/bin/bash
# RDKit MinimalLib -> WebAssembly, step 1 of 2: toolchain and dependencies. Runs ON THE BUILD BOX
# (Amazon Linux 2023, tested on m8azn.6xlarge); never on the workstation. See launch.sh for the
# EC2 side and build.sh for step 2.
#
# What gets built (README):
#   RDKit Release_2026_09_3 (same version as the Python reference) MinimalLib, with
#   labile_ext.cpp added to the RDKit_minimal target (JSON-string bindings for ETKDG, MMFF94/UFF
#   with constraints, AddHs with coordinates, DetermineBonds, molblock, parsers incl. CDXML).
#   Deps follow RDKit's Code/MinimalLib/docker/01_deps.Dockerfile: emsdk (pinned below), boost 1.87 (b2,
#   --with-libraries=system), zlib 1.3.2 built for wasm, wasm native exceptions (-fwasm-exceptions).
#   Freetype and InChI are left out (labile draws nothing with RDKit): smaller wasm.
set -euxo pipefail
sudo dnf install -y -q git cmake gcc gcc-c++ make xz bzip2 patch tar wget jq which \
  eigen3-devel python3.11 python3.11-pip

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

[ -d ~/emsdk ] || git clone -q https://github.com/emscripten-core/emsdk.git ~/emsdk
# Emscripten pinned to 7.0.5. The RDKit build ran `emsdk install latest` on 2026-12-14 and did not
# log the version; 7.0.5 is what `latest` gave the tblite build box the same day, so it is the best
# available guess, not a recorded fact. If a rebuild misbehaves, this is the first suspect.
EMSDK_VERSION=7.0.5
(cd ~/emsdk && EMSDK_PYTHON=python3.11 ./emsdk install $EMSDK_VERSION && EMSDK_PYTHON=python3.11 ./emsdk activate $EMSDK_VERSION)
source ~/env.sh
emcc --version | head -1

mkdir -p ~/src && cd ~/src
BOOST_DOT=1.87.0; BOOST_US=1_87_0
[ -d boost_$BOOST_US ] || { wget -q https://archives.boost.io/release/$BOOST_DOT/source/boost_$BOOST_US.tar.gz && tar xzf boost_$BOOST_US.tar.gz; }
(cd boost_$BOOST_US && ./bootstrap.sh --prefix=$HOME/opt/boost --with-libraries=system && ./b2 install >/dev/null)

ZLIB=1.3.2
[ -d zlib-$ZLIB ] || { wget -q https://github.com/madler/zlib/releases/download/v$ZLIB/zlib-$ZLIB.tar.gz && tar xzf zlib-$ZLIB.tar.gz; }
mkdir -p zlib-$ZLIB/build && cd zlib-$ZLIB/build
emcmake cmake -DCMAKE_BUILD_TYPE=Release -DZLIB_BUILD_TESTING=OFF -DZLIB_BUILD_SHARED=OFF \
  -DCMAKE_C_FLAGS="-fwasm-exceptions" -DCMAKE_EXE_LINKER_FLAGS="-fwasm-exceptions" \
  -DCMAKE_INSTALL_PREFIX=$HOME/opt/zlib ..
make -j"$(nproc)" && make install

# expat for the ChemDraw (CDXML/CDX) parser RDKit's Python wheels use (Glysade chemdraw library,
# downloaded by RDKit's cmake at configure time). Without it MinimalLib falls back to the plain
# property_tree CDXML reader, which loses wedge stereo that the wheels keep.
cd ~/src
EXPAT=2.7.1
[ -d expat-$EXPAT ] || { wget -q https://github.com/libexpat/libexpat/releases/download/R_${EXPAT//./_}/expat-$EXPAT.tar.xz && tar xJf expat-$EXPAT.tar.xz; }
mkdir -p expat-$EXPAT/build-wasm && cd expat-$EXPAT/build-wasm
emcmake cmake -DCMAKE_BUILD_TYPE=Release -DEXPAT_BUILD_TOOLS=OFF -DEXPAT_BUILD_EXAMPLES=OFF \
  -DEXPAT_BUILD_TESTS=OFF -DEXPAT_BUILD_DOCS=OFF -DEXPAT_SHARED_LIBS=OFF \
  -DCMAKE_C_FLAGS="-fwasm-exceptions" -DCMAKE_INSTALL_PREFIX=$HOME/opt/expat ../
make -j"$(nproc)" && make install

cd ~/src
TAG=Release_2026_09_3
[ -d rdkit ] || { wget -q https://github.com/rdkit/rdkit/archive/refs/tags/$TAG.tar.gz && tar xzf $TAG.tar.gz && mv rdkit-$TAG rdkit; }
echo setup done
