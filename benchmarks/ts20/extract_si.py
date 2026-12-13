"""Coordinate blocks out of SI text (cached by pdf_text.py) and xyz/ZIP files.

Writes data/ts20/blocks/<paper>.json: every block with its label guess (the nearest text above),
atom count, page, and the text context, so pairing and charge can be checked by reading.
No geometry is typed by hand: a block either parses or is reported missing.

    python extract_si.py            # all papers
"""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "data" / "ts20"
EL = ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi"]
Z2EL = {i + 1: e for i, e in enumerate(EL)}
F = r"(-?\d+\.\d+|-?\d+)"
# optional leading index, element symbol or Z, optional integer column (Gaussian), x y z
LINE = re.compile(rf"^\s*(?:\d+\s+)?([A-Z][a-z]?|\d{{1,3}})\s+(?:-?\d\s+)?{F}\s+{F}\s+{F}\s*$")


def parse_line(s):
    m = LINE.match(s)
    if not m:
        return None
    e = m.group(1)
    if e.isdigit():
        e = Z2EL.get(int(e))
    if e not in EL or not any("." in m.group(k) for k in (2, 3, 4)):
        return None
    return e, float(m.group(2)), float(m.group(3)), float(m.group(4))


JUNK = re.compile(r"^(\d+ of \d+|\d+\.\s+DFT Calculations?|S\s*-?\s*I?\s*\d+|SI\s+\d+|\d{1,3}|Downloaded.*|.*article-supplement.*|)$")


def blocks_from_pages(pages, src):
    """Blocks of >=4 coordinate lines. A block continues across any break whose text is only page
    furniture (page numbers, 'Downloaded from', blank lines), i.e. a table split by a page break."""
    out, cur, ctx, gap = [], None, [], []
    for pno, text in enumerate(pages, 1):
        for ln in text.splitlines():
            a = parse_line(ln)
            s = ln.strip()
            if a:
                if cur is not None and all(JUNK.match(g) for g in gap):
                    cur["atoms"].append(a)
                    cur["page_end"] = pno
                else:
                    if cur is not None and len(cur["atoms"]) >= 4:
                        out.append(cur)
                    cur = {"atoms": [a], "page": pno, "context": "\n".join(ctx[-14:]), "source": src}
                gap = []
                continue
            gap.append(s)
            if s and not JUNK.match(s):
                ctx.append(s)
    if cur is not None and len(cur["atoms"]) >= 4:
        out.append(cur)
    return out


def blocks_from_xyz(path):
    """Plain or multi-structure xyz (count line, title, atoms)*."""
    lines = path.read_text(errors="replace").splitlines()
    out, i = [], 0
    while i < len(lines):
        s = lines[i].strip()
        if s.isdigit():
            n = int(s)
            title = lines[i + 1].strip() if i + 1 < len(lines) else ""
            atoms = [parse_line(x) for x in lines[i + 2: i + 2 + n]]
            if n >= 4 and all(atoms):
                rel = str(path.relative_to(ROOT))
                lab = title if title and "ORCA-job" not in title else "/".join(path.parts[-3:-1] + (path.stem,))
                out.append({"atoms": atoms, "page": None, "context": title, "source": rel, "label": lab})
                i += 2 + n
                continue
        i += 1
    return out


def label_of(context):
    """Last line of the context that looks like a structure name."""
    for s in reversed(context.splitlines()):
        s = s.strip(" :")
        if not s or re.fullmatch(r"[-\d.\s]+", s):
            continue
        if re.search(r"(?i)\bTS|transition|INT|IM\d|complex|energ|freq|SCF|E\(|G\(|Table|Figure", s) or len(s) < 40:
            return s[:80]
    return ""


def charge_hint(context):
    m = re.search(r"(?i)charge\s*[=:]?\s*(-?\d)\b.*?multiplicity\s*[=:]?\s*(\d)", context)
    if m:
        return int(m.group(1)), int(m.group(2)), m.group(0)
    m = re.search(r"(?m)^\s*(-?\d)\s+([123])\s*$", context)
    if m:
        return int(m.group(1)), int(m.group(2)), m.group(0).strip()
    return None


def imag_hint(context):
    m = re.search(r"(?i)(imag\w*[^\n]{0,40}?)(-?\d+\.?\d*)\s*(?:i\s*)?cm", context)
    if m:
        return float(m.group(2))
    m = re.search(r"(-\d{2,4}\.\d+)\s*(?:i\s*)?cm", context)
    return float(m.group(1)) if m else None


def main():
    papers = sorted(p.name for p in (ROOT / "raw").iterdir() if p.is_dir())
    summary = {}
    for paper in papers:
        blocks = []
        for tj in sorted((ROOT / "text" / paper).glob("*.json")) if (ROOT / "text" / paper).exists() else []:
            d = json.loads(tj.read_text())
            blocks += blocks_from_pages(d["pages"], d["pdf"])
        for x in sorted((ROOT / "raw" / paper).rglob("*.xyz")):
            if "__MACOSX" in str(x) or "/.git/" in str(x):
                continue
            blocks += blocks_from_xyz(x)
        for b in blocks:
            b.setdefault("label", label_of(b["context"]))
        for k, b in enumerate(blocks):
            b["id"] = k
            b["natoms"] = len(b["atoms"])
            b["charge_hint"] = charge_hint(b["context"])
            b["imag_hint"] = imag_hint(b["context"])
            b["elements"] = sorted({a[0] for a in b["atoms"]})
        out = ROOT / "blocks" / f"{paper}.json"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(blocks))
        summary[paper] = len(blocks)
        print(f"{paper:28s} {len(blocks):4d} blocks")
    (ROOT / "blocks" / "_summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
