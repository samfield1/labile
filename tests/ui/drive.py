"""Drive the labile editor headless: load, check console, screenshot. Usage: drive.py OUTDIR"""
import sys
import time
from pathlib import Path

from playwright.sync_api import sync_playwright

URL = "http://127.0.0.1:8771/"
out = Path(sys.argv[1] if len(sys.argv) > 1 else "runs/ui"); out.mkdir(parents=True, exist_ok=True)
errors = []
with sync_playwright() as p:
    b = p.chromium.launch(args=["--use-gl=swiftshader", "--enable-unsafe-swiftshader"])
    pg = b.new_page(viewport={"width": 1600, "height": 950})
    pg.on("console", lambda m: errors.append(f"{m.type}: {m.text}") if m.type in ("error", "warning") else None)
    pg.on("pageerror", lambda e: errors.append(f"pageerror: {e}"))
    pg.goto(URL)
    pg.wait_for_function("window.labile && window.labile.core.mol.atoms.length > 0", timeout=20000)
    time.sleep(1)
    pg.screenshot(path=str(out / "01-boot.png"))
    print("atoms", pg.evaluate("window.labile.core.mol.atoms.length"))
    print("\n".join(errors) or "no console errors")
    b.close()
