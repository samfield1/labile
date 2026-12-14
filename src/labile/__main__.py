"""labile CLI: the group meeting path from a structure to a number.

    labile energy "CC(=O)OC"              # SMILES in, optimized GFN2 energy out
    labile energy mol.sdf --charge -1
    labile energy drawn.cdxml --solvent thf
    labile bonds ts.xyz                   # partial bonds, highlighted
    labile compare before.xyz after.xyz   # which bonds are forming and breaking
    labile orbitals ts.xyz                # frontier orbital table
    labile serve                          # the 3D editor, in a browser
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from labile import prep
from labile.bonds import BondTable
from labile.engines import xtb
from labile.orbitals import OrbitalSet


def _to_xyz(target: str, scratch: Path, charge: int | None) -> tuple[Path, int, int]:
    """Accept a SMILES, an xyz, a mol/sdf, or a cdxml. Return geometry, charge, uhf."""
    path = Path(target)
    if path.suffix.lower() == ".xyz" and path.exists():
        return path, charge or 0, 0

    out = scratch / "prepared.xyz"
    if path.exists() and path.suffix.lower() in (".mol", ".sdf"):
        p = prep.from_molfile(path, out=out)
    elif path.exists() and path.suffix.lower() == ".cdxml":
        p = prep.from_cdxml(path, out=out)
    elif path.exists():
        raise SystemExit(f"don't know how to read {path.suffix} files")
    else:
        p = prep.from_smiles(target, out=out)

    print(f"prepared : {p}", file=sys.stderr)
    return p.xyz, charge if charge is not None else p.charge, p.uhf


def cmd_energy(args) -> int:
    scratch = Path(args.root) / "prep"
    scratch.mkdir(parents=True, exist_ok=True)
    xyz, charge, uhf = _to_xyz(args.target, scratch, args.charge)

    result = xtb.run(
        xyz,
        charge=charge,
        uhf=uhf,
        optimize=not args.single_point,
        solvent=args.solvent,
        root=args.root,
    )
    print(f"energy   : {result.energy_hartree:.6f} Eh")
    if result.gap_ev is not None:
        print(f"gap      : {result.gap_ev:.2f} eV")
    partial = result.bonds.partial()
    print(f"bonds    : {len(result.bonds)} above the noise floor, {len(partial)} partial")
    for bond in partial:
        print(f"           {bond}")
    print(f"workdir  : {result.workdir}")
    return 0


def cmd_bonds(args) -> int:
    if args.target.endswith(".wbo") or Path(args.target).name == "wbo":
        table = BondTable.from_wbo(args.target)
    else:
        scratch = Path(args.root) / "prep"
        scratch.mkdir(parents=True, exist_ok=True)
        xyz, charge, uhf = _to_xyz(args.target, scratch, args.charge)
        table = xtb.run(
            xyz, charge=charge, uhf=uhf, optimize=False, molden=False, root=args.root
        ).bonds

    for bond in table:
        marker = "  <-- partial" if bond.is_partial else ""
        print(f"{bond}{marker}")
    return 0


def cmd_compare(args) -> int:
    a = BondTable.from_wbo(args.a) if args.a.endswith("wbo") else None
    b = BondTable.from_wbo(args.b) if args.b.endswith("wbo") else None
    if a is None or b is None:
        scratch = Path(args.root) / "prep"
        scratch.mkdir(parents=True, exist_ok=True)
        xa, ca, ua = _to_xyz(args.a, scratch / "a", args.charge)
        xb, cb, ub = _to_xyz(args.b, scratch / "b", args.charge)
        a = xtb.run(xa, charge=ca, uhf=ua, optimize=False, molden=False, root=args.root).bonds
        b = xtb.run(xb, charge=cb, uhf=ub, optimize=False, molden=False, root=args.root).bonds

    moved = a.changing(b, threshold=args.threshold)
    if not moved:
        print(f"no bond order changed by more than {args.threshold}")
        return 0
    print("the reaction coordinate, read off the electrons:")
    for i, j, delta in moved:
        verb = "forming" if delta > 0 else "breaking"
        print(f"  {i:>3}-{j:<3} {a.get(i, j):5.2f} -> {b.get(i, j):5.2f}  {delta:+5.2f}  {verb}")
    return 0


def cmd_orbitals(args) -> int:
    if args.target.endswith(".input") or args.target.endswith(".molden"):
        orbs = OrbitalSet.from_molden(args.target)
    else:
        scratch = Path(args.root) / "prep"
        scratch.mkdir(parents=True, exist_ok=True)
        xyz, charge, uhf = _to_xyz(args.target, scratch, args.charge)
        result = xtb.run(xyz, charge=charge, uhf=uhf, optimize=not args.single_point,
                         root=args.root)
        if result.molden is None:
            raise SystemExit("xtb produced no molden file")
        orbs = OrbitalSet.from_molden(result.molden)

    print(f"{len(orbs)} orbitals, gap {orbs.gap_ev:.2f} eV")
    for label, orb in orbs.frontier(depth=args.depth).items():
        print(f"  {label:<8} #{orb.index:<4} {orb.energy_ev:9.3f} eV  occ {orb.occupancy:.1f}")
    return 0


def cmd_serve(args) -> int:
    from labile.server import serve

    serve(host=args.host, port=args.port, open_browser=not args.no_browser, reload=args.reload)
    return 0


def main() -> None:
    parser = argparse.ArgumentParser(prog="labile", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default="runs", help="where calculation directories go")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("energy", help="prepare, optimize, report energy and partial bonds")
    p.add_argument("target", help="SMILES, .xyz, .mol, .sdf or .cdxml")
    p.add_argument("--charge", type=int, default=None)
    p.add_argument("--solvent", default=None, help="ALPB solvent, e.g. thf")
    p.add_argument("--single-point", action="store_true")
    p.set_defaults(func=cmd_energy)

    p = sub.add_parser("bonds", help="partial bond table")
    p.add_argument("target")
    p.add_argument("--charge", type=int, default=None)
    p.set_defaults(func=cmd_bonds)

    p = sub.add_parser("compare", help="which bonds move between two geometries")
    p.add_argument("a")
    p.add_argument("b")
    p.add_argument("--charge", type=int, default=None)
    p.add_argument("--threshold", type=float, default=0.1)
    p.set_defaults(func=cmd_compare)

    p = sub.add_parser("orbitals", help="frontier orbital table")
    p.add_argument("target")
    p.add_argument("--charge", type=int, default=None)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--single-point", action="store_true")
    p.set_defaults(func=cmd_orbitals)

    p = sub.add_parser("serve", help="open the 3D editor in a browser")
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=8771)
    p.add_argument("--no-browser", action="store_true")
    p.add_argument("--reload", action="store_true", help="dev: restart on Python source changes")
    p.set_defaults(func=cmd_serve)

    args = parser.parse_args()
    raise SystemExit(args.func(args))


if __name__ == "__main__":
    main()
