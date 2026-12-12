"""UI: GaussView modify dialog, fragment attach, IRC-lite path + tracked orbital, all schemes load."""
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
    for s in ["gaussview", "iqmol", "avogadro", "lobile"]:
        pg.select_option("#scheme", s); time.sleep(0.2)
    # fragment: attach CO2Me to H index 6 (on C0)
    n0 = pg.evaluate("window.lobile.core.mol.atoms.length")
    pg.evaluate("window.lobile.core.select([6])")
    pg.select_option("details[data-tool=builder] select >> nth=1", label="CO2Me")
    pg.get_by_role("button", name="Attach").click()
    pg.wait_for_function(f"window.lobile.core.mol.atoms.length > {n0}", timeout=10000)
    print("atoms after attach", pg.evaluate("window.lobile.core.mol.atoms.length"), "(was", n0, ")")
    pg.screenshot(path=str(out / "05-attach.png"))
    pg.evaluate("window.lobile.core.undo()")
    # GaussView modify dihedral of butadiene 0-1-2-3 to 0
    pg.select_option("#scheme", "gaussview")
    pg.evaluate("window.lobile.ui.openModify([0,1,2,3])")
    pg.fill("#modal input[type=number] >> nth=0", "0"); pg.press("#modal input[type=number] >> nth=0", "Enter")
    time.sleep(0.2)
    print("dihedral now", pg.evaluate("window.lobile.core.measure([0,1,2,3]).value"))
    pg.screenshot(path=str(out / "06-modify.png"))
    pg.click("#modal >> text=Close")
    pg.select_option("#scheme", "lobile")
    # TS + IRC path
    pg.evaluate("window.lobile.core.setOrder(0,4,0.3); window.lobile.core.setOrder(3,5,0.3)")
    pg.evaluate("window.lobile.run('autots', {}, 'auto TS')")
    pg.wait_for_function("!window.lobile.core.streaming && window.lobile.core.energy && !window.lobile.core.energy.stale", timeout=180000)
    pg.get_by_role("button", name="HOMO", exact=True).click()
    pg.wait_for_function("window.lobile.viewer.surfaceGroup.children.length > 0", timeout=60000)
    pg.evaluate("document.querySelector('details[data-tool=path]').open = true")
    pg.get_by_role("button", name="IRC-lite from TS").click()
    pg.wait_for_function("document.querySelector('details[data-tool=path] input[type=range]').max > 3", timeout=180000)
    nfr = int(pg.evaluate("document.querySelector('details[data-tool=path] input[type=range]').max")) + 1
    print("IRC frames", nfr)
    sl = "details[data-tool=path] input[type=range]"
    for k in [0, nfr // 4, nfr // 2, 3 * nfr // 4, nfr - 1]:
        pg.evaluate(f"(() => {{ const s = document.querySelector('{sl}'); s.value = {k}; s.dispatchEvent(new Event('input')); }})()")
        time.sleep(1.5)
        info = pg.evaluate("document.querySelector('details[data-tool=orbitals] .mono').innerText")
        print(k, info.replace("\n", " | ")[:160])
        pg.screenshot(path=str(out / f"07-path-{k:02d}.png"))
    print("\n".join(errs) or "no page errors")
    br.close()
