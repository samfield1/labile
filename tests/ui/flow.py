"""UI: Auto TS (guided) -> IRC-lite -> IBO electron-flow arrows -> IBO surface."""
import sys
import time
from pathlib import Path

from playwright.sync_api import sync_playwright

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
errs = []
with sync_playwright() as p:
    br = p.chromium.launch(args=["--use-gl=swiftshader", "--enable-unsafe-swiftshader"])
    pg = br.new_page(viewport={"width": 1600, "height": 950})
    pg.on("pageerror", lambda e: errs.append(f"pageerror: {e}"))
    pg.on("console", lambda m: errs.append(m.text) if m.type == "error" else None)
    pg.goto("http://127.0.0.1:8771/")
    pg.wait_for_function("window.lobile && window.lobile.core.mol.atoms.length == 16", timeout=20000)
    pg.evaluate("window.lobile.core.setOrder(0,4,0.5); window.lobile.core.setOrder(3,5,0.5)")
    t = time.time()
    pg.get_by_role("button", name="Auto TS").click()
    pg.wait_for_function("!window.lobile.core.streaming && window.lobile.core.energy && !window.lobile.core.energy.stale", timeout=180000)
    print("guided TS", round(time.time() - t, 1), "s")
    print(pg.evaluate("window.lobile.ui.logs.slice(-2).join('\\n')")[-700:])
    pg.evaluate("document.querySelector('details[data-tool=path]').open = true")
    pg.get_by_role("button", name="IRC-lite from TS").click()
    pg.wait_for_function("document.querySelector('details[data-tool=path] input[type=range]').max > 3", timeout=180000)
    time.sleep(0.5)
    pg.get_by_role("button", name="TS frame").click()
    pg.get_by_role("button", name="Electron flow (IBO arrows)").click()
    pg.wait_for_function("window.lobile.viewer.arrowGroup && window.lobile.viewer.arrowGroup.children.length > 0", timeout=60000)
    time.sleep(0.5)
    print(pg.evaluate("[...document.querySelectorAll('details[data-tool=path] .mono')].map(e=>e.innerText).join(' || ')"))
    pg.screenshot(path=str(out / "08-flow.png"))
    pg.evaluate("window.lobile.core.clearSelection()")
    pg.get_by_role("button", name="Bond orbitals").click()
    pg.get_by_role("button", name="List all IBOs").click()
    pg.wait_for_selector("tr[data-label='IBO:0']", timeout=30000)
    lab = pg.evaluate("[...document.querySelectorAll('tr[data-label^=IBO]')].map(r=>r.innerText.replace(/\\t/g,' ')).join(' | ')")
    print("IBOs:", lab[:400])
    # show the pi bond being consumed
    k = pg.evaluate("[...document.querySelectorAll('tr[data-label^=IBO]')].findIndex(r=>/C5.C6|C6.C5/.test(r.innerText))")
    pg.click(f"tr[data-label='IBO:{max(k,0)}']")
    time.sleep(2.5)
    pg.screenshot(path=str(out / "09-ibo.png"))
    print("\n".join(errs) or "no page errors")
    br.close()
