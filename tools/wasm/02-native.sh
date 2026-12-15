#!/bin/bash
# Native reference: tblite built with gfortran + system LAPACK, same C harness; plus the PyPI
# tblite wheel, on the geometries in tools/wasm/geom.
set -euxo pipefail
export PATH=$HOME/.local/bin:$PATH
sudo dnf install -y -q lapack-devel blas-devel
python3.11 -m pip install -q --user rdkit tblite numpy

# Test geometries live in tools/wasm/geom (copied to ~/geom by the caller): water, the
# cyclopentadiene + maleic anhydride endo TS from labile's default example (20 atoms), and
# RDKit ETKDG(seed 42)/MMFF strychnine (47) and paclitaxel (113) for timing.
mkdir -p ~/geom
printf '3\nwater\nO 0.000000 0.000000 0.117790\nH 0.000000 0.755453 -0.471161\nH 0.000000 -0.755453 -0.471161\n' > ~/geom/water.xyz
GEOMS="water da_endo_ts strychnine taxol"
export OMP_NUM_THREADS=1   # single-thread everywhere: wasm has no threads in this build

# tblite source, pinned to the commit that built app/src/vendor/tblite (v0.8.0-4-g9cc26b0).
# 03-wasm.sh and 04-browser.sh build from this same checkout.
TBLITE_REF=9cc26b0
[ -d ~/tblite ] || git clone -q https://github.com/tblite/tblite.git ~/tblite
cd ~/tblite && git checkout -q $TBLITE_REF
cmake -G Ninja -S . -B _native -DCMAKE_BUILD_TYPE=Release -DWITH_TESTS=OFF -DWITH_OpenMP=OFF \
  -DCMAKE_Fortran_COMPILER=gfortran -DCMAKE_C_COMPILER=gcc
cmake --build _native
gcc -O2 -I include -o ~/harness_native ~/harness.c -Wl,--start-group _native/libtblite.a \
  $(find _native/_deps -name '*.a') -Wl,--end-group -llapack -lblas -lgfortran -lm
for meth in GFN1 GFN2; do for g in $GEOMS; do
  ~/harness_native $meth ~/geom/$g.xyz 5 > ~/out_native_${meth}_$g.txt
done; done
python3.11 - <<'PY'
import time, numpy as np
from tblite.interface import Calculator
def read(p):
    L = open(p).read().split("\n"); n = int(L[0]); Z = {"H": 1, "C": 6, "N": 7, "O": 8}
    at = [l.split() for l in L[2:2 + n]]
    return np.array([Z[a[0]] for a in at]), np.array([[float(x) for x in a[1:4]] for a in at]) / 0.52917721067
for meth in ("GFN1-xTB", "GFN2-xTB"):
    for g in ("water", "da_endo_ts", "strychnine", "taxol"):
        num, pos = read(f"/home/ec2-user/geom/{g}.xyz")
        c = Calculator(meth, num, pos); c.set("verbosity", 0)
        t = time.perf_counter(); [r := c.singlepoint() for _ in range(5)]; dt = (time.perf_counter() - t) / 5
        with open(f"/home/ec2-user/out_pywheel_{meth[:4]}_{g}.txt", "w") as f:
            f.write(f"energy {r.get('energy'):.12f}\n")
            for i, v in enumerate(r.get("gradient")): f.write(f"grad {i} {v[0]:.12e} {v[1]:.12e} {v[2]:.12e}\n")
            f.write(f"seconds_per_call {dt:.6f}\n")
PY
head -2 ~/out_native_*.txt ~/out_pywheel_*.txt | grep -v "^$"
