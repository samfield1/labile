# tblite in WebAssembly (spike, 2026-12-14)

**Result:** tblite 0.8 (`v0.8.0-4-g9cc26b0`) builds for `wasm32-unknown-emscripten` and gives
**energies identical to native to the last printed digit** (|ΔE| < 1e-12 Eh). Gradients agree to
1e-14 Eh/bohr. That holds for GFN1-xTB and GFN2-xTB on 4 molecules, 3 to 113 atoms. WASM is
**about 2x slower than native** on a single thread for molecules of real size.

## Numbers

Hardware: m8azn.6xlarge, single thread (`OMP_NUM_THREADS=1`), idle machine. WASM ran under
node v24.19 (V8, the same engine as Chrome). Both builds use reference (netlib) LAPACK/BLAS, so
the ratio compares compilers, not BLAS libraries. Times are seconds per single point (energy +
gradient), averaged over 5 calls.

| case | atoms | native s | wasm s | wasm/native |
|---|---:|---:|---:|---:|
| GFN1 DA endo TS | 20 | 0.0061 | 0.0172 | 2.8 |
| GFN1 strychnine | 47 | 0.0349 | 0.0681 | 2.0 |
| GFN1 paclitaxel | 113 | 0.346 | 0.610 | 1.8 |
| GFN2 DA endo TS | 20 | 0.0048 | 0.0148 | 3.1 |
| GFN2 strychnine | 47 | 0.0290 | 0.0672 | 2.3 |
| GFN2 paclitaxel | 113 | 0.287 | 0.589 | 2.1 |

Water (3 atoms) takes about 2 ms in WASM against 0.1 ms native. At that size the time is fixed
overhead, not SCF work, so it is not meaningful.

Native and the PyPI `tblite` wheel agree to 1e-12 Eh on all 8 cases, so the C API harness is a
faithful reference.

What this means for labile: a GFN1 restrained relax of the default Diels–Alder TS takes about 100
gradient calls, roughly 2 s in a browser. A 50-atom TS takes about 7 s. A desktop core is slower
than an m8azn core, so expect maybe 1.5x those times. These are estimates, not measurements.

## Artifacts

- `tblite.mjs` + `tblite.wasm`: ES6 module, `MODULARIZE`, exports every defined `tblite_*` C API
  symbol plus `malloc`/`free`. The wasm is 4.7 MB raw and **1.6 MB gzipped**.
- `smoke.mjs` loads that module and computes GFN2 water through the raw C API (-5.070325131251 Eh,
  the same value as native).
- The built artifacts are committed in `app/src/vendor/tblite/` (and RDKit's in
  `app/src/vendor/rdkit/`). The upstream sources are not vendored; the scripts fetch them at the
  pinned versions below.

## How to rebuild (`tools/wasm/`)

Pinned versions: Emscripten 7.0.5, flang-wasm `2ca3981`, tblite `9cc26b0`, LAPACK v3.12.1.
The scripts check out exactly these.

1. `01-toolchain.sh`: emsdk 7.0.5, then r-wasm/flang-wasm (webR's LLVM Flang fork plus a
   wasm32 Fortran runtime) at `2ca3981`. The script then applies `flang-wasm32-int64.patch` and
   rebuilds. The first LLVM build takes about 30 min on 24 cores. AL2023 needs python3.11 for
   emsdk and pip cmake ≥ 3.24.
2. `02-native.sh`: clones tblite at `9cc26b0`, then the native gfortran reference plus the wheel comparison.
3. `03-wasm.sh`: reference LAPACK v3.12.1 and tblite with flang + `emcmake`, then the C harness,
   then the 8 test cases under node. After the toolchain is built this takes about 1 min.
4. `04-browser.sh`: the ES6 module, then the smoke test.
5. `compare.py`: the table above.

## What had to be fixed (the actual findings)

1. **flang-wasm's 64-bit integer ABI is broken for modern Fortran.**
   - The cause: flang-wasm models host `long` as 32 bits, which is correct for `size_t` on
     wasm32. But on the Linux build host, `std::int64_t` is also `long`. As a result, every
     Fortran runtime entry point that takes or returns `int64_t`/`uint64_t` was lowered with i32
     where the wasm32 runtime has i64.
   - Affected entry points: `SystemClockCount*`, `Repeat`, `Spread`, `DescriptorAt`,
     `AllocatableSetBounds`, and the `Inquire*` I/O calls.
   - webR never hits this because R's Fortran is F77-style. tblite uses all of these.
   - The fix: the runtime API headers spell those types `long long`. `reduce.h` is left alone,
     because its callback models are not defined for `long long` and tblite does not use REDUCE.
2. **`nint(x, kind=8)` lowered to `llvm.lround.i64`.** wasm32 turns that into a libcall to
   `lround`, which returns 32 bits there. The fix maps it to `llvm.llround.i64`.

   Both fixes are in `flang-wasm32-int64.patch`. Both are general wasm32 bugs and worth
   reporting upstream to r-wasm/flang-wasm.
3. **Reference LAPACK's configure aborts** in `FortranCInterface_VERIFY`, which cannot detect
   mangling from wasm objects. The fix disables VERIFY so LAPACK falls back to its predefined
   header.
4. **One cosmetic warning remains.** `tblite_get_error`/`tblite_get_context_error` are compiled
   with an extra hidden argument (a Fortran character length) beyond the 3 that `tblite.h`
   declares. Only the error path calls these. Before relying on error messages in the browser,
   call them with a 4th argument (the buffer length) or check what flang emits.

## How far labile is from running entirely in a browser

The engine is solved. What remains is porting the Python layer:

| piece | today | browser path |
|---|---|---|
| GFN1/GFN2 energy, gradient, charges, WBO, MOs | `tblite.interface` (Python) | this module, through the C API, which exposes all of these |
| GFN TS (`tsclean.py`, 988 lines) | numpy optimizer loop around tblite gradients | port to JS (it is a restrained optimizer, not a library dependency) |
| Orbital grids (`basis.py`) | per-element GTO cache from xtb molden | ship the cache as static JSON; the grid code is plain arithmetic |
| FF minimize (`tsff.py`) | RDKit MMFF + distance/angle constraints | RDKit.js MinimalLib does not expose MMFF with custom constraints. Options: build RDKit's ForceField module to wasm ourselves, or run the existing Python under Pyodide (which ships rdkit and numpy) |
| SMILES/mol/CDXML to 3D (`prep.py`) | RDKit | RDKit.js covers SMILES/molblock parsing; ETKDG embedding needs the same custom RDKit build or Pyodide |
| Solvent (ALPB/CPCM) | tblite | in the C API; not exercised in this spike |

The Pyodide route carries the least risk for a first web version: run the existing Python
unchanged, and load this tblite module in place of the wheel. The cost is a payload of roughly
30 MB. A JS port of `tsclean`/`basis` with a custom RDKit-wasm build is leaner but means more
work.

Not tested: threads (no `-pthread`/OpenMP build), wasm SIMD (`-msimd128`), and Safari.
