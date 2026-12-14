"""Render CDXML through the real ChemDraw (Windows COM) from WSL, without writing to the Windows disk.

ChemDraw cannot open \\\\wsl.localhost paths, but it can take the CDXML as data (Objects.Data) and SaveAs
to one, so nothing is staged under /mnt/c. talk/src/chemdraw_render.ps1 does the COM part.
"""
from __future__ import annotations

import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
PS1 = HERE / "src" / "chemdraw_render.ps1"


def winpath(p: Path) -> str:
    return subprocess.run(["wslpath", "-w", str(p)], capture_output=True, text=True, check=True).stdout.strip()


def render(cdxml: Path, out: Path) -> Path:
    """cdxml -> out (.png/.svg/.emf, by extension) via ChemDraw."""
    r = subprocess.run(["powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", winpath(PS1),
                        winpath(cdxml.resolve()), winpath(out.resolve())], check=False, capture_output=True, text=True, timeout=180)
    if "saved" not in r.stdout or not out.exists():
        raise RuntimeError(f"ChemDraw render failed for {cdxml}: {r.stdout} {r.stderr}")
    return out


def split(cdxml: Path, keep: dict[str, list[str]], outdir: Path) -> dict[str, Path]:
    """One CDXML per entry of `keep` (name -> ids of top-level page objects to keep), so each structure can be
    placed on its own. Everything else on the page is dropped; document settings are kept."""
    out = {}
    for name, ids in keep.items():
        tree = ET.parse(cdxml)
        page = tree.getroot().find("page")
        for el in list(page):
            if el.tag in ("fragment", "t", "graphic", "arrow") and el.get("id") not in ids:
                page.remove(el)
        p = outdir / f"{cdxml.stem}_{name}.cdxml"
        p.write_text('<?xml version="1.0" encoding="UTF-8" ?>\n'
                     '<!DOCTYPE CDXML SYSTEM "https://static.chemistry.revvitycloud.com/cdxml/CDXML.dtd" >\n'
                     + ET.tostring(tree.getroot(), encoding="unicode"))
        out[name] = p
    return out


def split_canvas(cdxml: Path, groups: dict[str, list[str]], outdir: Path) -> dict[str, Path]:
    """Like split(), but every piece keeps the whole drawing's canvas, so the rendered PNGs stack back into the
    original exactly (for hover layers). Group "rest" takes every top-level object not named elsewhere.
    Two tiny white marks at the page corners pin ChemDraw's crop box."""
    root0 = ET.parse(cdxml).getroot()
    x0, y0, x1, y1 = (float(v) for v in root0.get("BoundingBox").split())
    named = {i for k, ids in groups.items() if k != "rest" for i in ids}
    out = {}
    for name, ids in groups.items():
        tree = ET.parse(cdxml)
        page = tree.getroot().find("page")
        for el in list(page):
            if el.tag not in ("fragment", "t", "graphic", "arrow", "scheme"):
                continue
            keep = (el.get("id") not in named) if name == "rest" else (el.get("id") in ids)
            if not keep:
                page.remove(el)
        for k, (x, y) in enumerate(((x0 - 8, y0 - 8), (x1 + 8, y1 + 8))):
            ET.SubElement(page, "graphic", {"id": f"99999{k}", "BoundingBox": f"{x:.2f} {y:.2f} {x + 0.3:.2f} {y:.2f}",
                                            "GraphicType": "Line", "color": "1", "Z": "1"})
        p = outdir / f"{cdxml.stem}_{name}.cdxml"
        p.write_text('<?xml version="1.0" encoding="UTF-8" ?>\n'
                     '<!DOCTYPE CDXML SYSTEM "https://static.chemistry.revvitycloud.com/cdxml/CDXML.dtd" >\n'
                     + ET.tostring(tree.getroot(), encoding="unicode"))
        out[name] = p
    return out


def crop_to_marks(png: Path) -> None:
    """Crop a split_canvas() render to its two white corner marks, then erase them, so every layer of one drawing
    has the same size and origin (ChemDraw's own margins vary with content, e.g. arrows)."""
    import numpy as np
    from PIL import Image
    im = np.array(Image.open(png).convert("RGBA"))
    white = (im[..., 3] > 0) & (im[..., :3].min(-1) > 235)
    ys, xs = np.nonzero(white)
    h, w = white.shape
    tl = (xs + ys).argmin()
    br = (xs + ys).argmax()
    x0, y0, x1, y1 = xs[tl], ys[tl], xs[br], ys[br]
    near = ((np.abs(xs - x0) < 12) & (np.abs(ys - y0) < 12)) | ((np.abs(xs - x1) < 12) & (np.abs(ys - y1) < 12))
    im[ys[near], xs[near], 3] = 0
    Image.fromarray(im[y0:y1 + 1, x0:x1 + 1]).save(png)
