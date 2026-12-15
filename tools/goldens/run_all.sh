#!/bin/bash
# Regenerate every golden fixture under tests/goldens from the Python reference implementation.
#
# The reference is the parked desktop version (branch `desktop`, tag desktop-2026-12-14); main has
# no Python package. Point DESKTOP at a checkout of that branch with its uv env synced:
#
#   git worktree add ../labile-desktop desktop && (cd ../labile-desktop && uv sync)
#   DESKTOP=../labile-desktop tools/goldens/run_all.sh
#
# Needs xtb on PATH only for basis_json.py. Everything runs serially and takes a few minutes.
# cases.json is NOT regenerated (frozen coordinates); run cases.py explicitly to rebuild it.
# Transition metals: overlap.py uses a corrected AO permutation, see docs/TS-REWRITE.md.
set -euo pipefail
: "${DESKTOP:?set DESKTOP to a checkout of the desktop branch}"
cd "$(dirname "$0")/../.."
run() { echo "== $1"; uv run --project "$DESKTOP" python "tools/goldens/$1"; }
for g in basis_json.py numeric.py tb.py basis.py overlap.py ibo.py rdkit_goldens.py prep_goldens.py endpoints.py; do
  run "$g"
done
git status --short tests/goldens app/src/data
