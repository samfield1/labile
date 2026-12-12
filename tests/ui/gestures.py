"""Exercise the lobile mouse scheme end to end and screenshot each stage. Usage: gestures.py OUTDIR"""
import sys
import time
from pathlib import Path

from playwright.sync_api import sync_playwright

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
errs = []
def scr(pg, i):  # screen coords (page) of atom i
    return pg.evaluate(f"""(() => {{ const L = window.lobile; const r = L.viewer.canvas.getBoundingClientRect();
      const s = L.viewer.screenOf(L.core.pos({i})); return [s[0] + r.left, s[1] + r.top]; }})()""")
def order(pg, i, j): return pg.evaluate(f"window.lobile.core.order({i},{j})")
def drag(pg, a, b, button="left"):
    pg.mouse.move(*a); pg.mouse.down(button=button)
    for k in range(1, 11): pg.mouse.move(a[0] + (b[0]-a[0])*k/10, a[1] + (b[1]-a[1])*k/10)
    pg.mouse.up(button=button)
with sync_playwright() as p:
    br = p.chromium.launch(args=["--use-gl=swiftshader", "--enable-unsafe-swiftshader"])
    pg = br.new_page(viewport={"width": 1600, "height": 950})
    pg.on("pageerror", lambda e: errs.append(f"pageerror: {e}"))
    pg.on("console", lambda m: errs.append(m.text) if m.type == "error" else None)
    pg.goto("http://127.0.0.1:8771/")
    pg.wait_for_function("window.lobile && window.lobile.core.mol.atoms.length == 16", timeout=20000)
    time.sleep(0.5)
    # butadiene C0..C3, ethylene C4,C5
    drag(pg, scr(pg, 0), scr(pg, 4)); r1 = order(pg, 0, 4)
    drag(pg, scr(pg, 0), scr(pg, 4), "right"); r2 = order(pg, 0, 4)
    drag(pg, scr(pg, 3), scr(pg, 5)); drag(pg, scr(pg, 3), scr(pg, 5), "right"); r3 = order(pg, 3, 5)
    # wheel down over midpoint of bond 3-5 twice -> -0.10
    a, b = scr(pg, 3), scr(pg, 5); mid = ((a[0]+b[0])/2, (a[1]+b[1])/2)
    pg.mouse.move(*mid); pg.mouse.wheel(0, 100); time.sleep(0.1); pg.mouse.wheel(0, 100); r4 = order(pg, 3, 5)
    # rotate view: drag on empty space
    drag(pg, (800, 800), (900, 760))
    print(f"orders: +1 -> {r1}, -0.5 -> {r2}, other bond -> {r3}, wheel x2 -> {r4}")
    pg.screenshot(path=str(out / "02-partial-bonds.png"))
    # make both 0.3 and run auto TS
    pg.evaluate("window.lobile.core.setOrder(0,4,0.3); window.lobile.core.setOrder(3,5,0.3)")
    t = time.time()
    pg.evaluate("window.lobile.run('autots', {}, 'auto TS')")
    pg.wait_for_function("!window.lobile.core.streaming && window.lobile.core.energy && !window.lobile.core.energy.stale", timeout=180000)
    time.sleep(1.0)
    print("autoTS seconds", round(time.time()-t, 1))
    print("log:", pg.evaluate("window.lobile.ui.logs.join('\\n')")[-900:])
    pg.evaluate("document.querySelector('details[data-tool=freq]').open = true")
    pg.screenshot(path=str(out / "03-autots.png"))
    # orbital
    pg.get_by_role("button", name="HOMO", exact=True).click()
    pg.wait_for_function("window.lobile.viewer.surfaceGroup.children.length > 0", timeout=60000)
    time.sleep(0.5)
    pg.screenshot(path=str(out / "04-homo.png"))
    print("\n".join(errs) or "no page errors")
    br.close()
