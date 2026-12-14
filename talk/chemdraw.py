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
