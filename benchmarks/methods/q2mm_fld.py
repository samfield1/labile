"""Build a full MM3* force field for MacroModel 2025: Schrödinger's mm3.fld with a Q2MM substructure
(TSFF) spliced in at the top of the 'Special Substructures' section, as the Q2MM .fld headers instruct.

    python q2mm_fld.py base_mm3.fld substructure.fld out.fld
"""
import sys

base, sub, out = sys.argv[1:4]
lines = open(base).read().splitlines()
k = next(i for i, ln in enumerate(lines) if "Special Substructures" in ln)
k = next(i for i in range(k, len(lines)) if lines[i].strip() == "-3")  # section opener
block = [ln for ln in open(sub).read().splitlines() if not ln.startswith("#") and ln.strip()]
if block[-1].strip() != "-3":
    block.append("-3")
open(out, "w").write("\n".join(lines[: k + 1] + block + lines[k + 1:]) + "\n")
print(f"spliced {len(block)} lines after line {k + 1}")
