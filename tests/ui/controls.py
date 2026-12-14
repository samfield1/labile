"""Assert the default (labile) control scheme and the edit-by-number panel. Usage: controls.py [OUTDIR]

Needs `labile serve` on 127.0.0.1:8771. Exits non-zero on the first failed check.
Boot molecule: s-cis butadiene C0..C3 + ethylene C4,C5, then hydrogens.
"""
import math
import sys
import time
from pathlib import Path

from playwright.sync_api import sync_playwright

out = Path(sys.argv[1] if len(sys.argv) > 1 else "/tmp/labile-ui"); out.mkdir(parents=True, exist_ok=True)
errs, fails = [], []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        fails.append(msg)


def js(pg, expr):
    return pg.evaluate(expr)


def scr(pg, i):
    return js(pg, f"""(() => {{ const L = window.labile; const r = L.viewer.canvas.getBoundingClientRect();
      const s = L.viewer.screenOf(L.core.pos({i})); return [s[0] + r.left, s[1] + r.top]; }})()""")


def drag(pg, a, b, button="left", mods=()):
    for m in mods:
        pg.keyboard.down(m)
    pg.mouse.move(*a)
    pg.mouse.down(button=button)
    for k in range(1, 11):
        pg.mouse.move(a[0] + (b[0] - a[0]) * k / 10, a[1] + (b[1] - a[1]) * k / 10)
    pg.mouse.up(button=button)
    for m in reversed(mods):
        pg.keyboard.up(m)


def coords(pg):
    return js(pg, "window.labile.core.mol.atoms.map(a => [a.x, a.y, a.z])")


def measure(pg, ids):
    return js(pg, f"window.labile.core.measure({list(ids)}).value")


def cam(pg):
    return js(pg, """(() => { const v = window.labile.viewer; return {
      up: v.camera.up.toArray(), dist: v.camera.position.distanceTo(v.target), target: v.target.toArray() }; })()""")


def moved(before, after, tol=1e-6):
    return [i for i, (p, q) in enumerate(zip(before, after, strict=True)) if math.dist(p, q) > tol]


EMPTY = (1250, 880)  # a spot of the viewport with no atoms

with sync_playwright() as p:
    br = p.chromium.launch(args=["--use-gl=swiftshader", "--enable-unsafe-swiftshader"])
    pg = br.new_page(viewport={"width": 1600, "height": 950})
    pg.on("pageerror", lambda e: errs.append(f"pageerror: {e}"))
    pg.on("console", lambda m: errs.append(m.text) if m.type == "error" else None)
    pg.goto("http://127.0.0.1:8771/")
    pg.evaluate("localStorage.removeItem('labile.scheme')")
    pg.reload()
    pg.wait_for_function("window.labile && window.labile.core.mol.atoms.length == 16", timeout=20000)
    time.sleep(0.5)
    check(js(pg, "window.labile.scheme.constructor.id") == "labile", "default scheme is labile")

    # --- select mode: left-drag from an atom box-selects and never makes a bond (the regression)
    js(pg, "window.labile.scheme.setTool('select')")
    o0 = js(pg, "window.labile.core.order(0,4)")
    a0, a4 = scr(pg, 0), scr(pg, 4)
    drag(pg, a0, (a4[0] + 30, a4[1] + 30))
    check(js(pg, "window.labile.core.order(0,4)") == o0, "select mode: drag atom->atom leaves bond order unchanged")
    check(js(pg, "window.labile.core.selection.size") >= 2, "select mode: drag from an atom box-selects")
    js(pg, "window.labile.core.clearSelection()")
    pg.mouse.click(*scr(pg, 1))
    pg.mouse.click(*scr(pg, 2))
    check(sorted(js(pg, "[...window.labile.core.selection]")) == [1, 2], "select mode: click adds")
    pg.mouse.click(*scr(pg, 2), button="right")
    check(js(pg, "[...window.labile.core.selection]") == [1], "select mode: right-click removes")
    js(pg, "window.labile.core.clearSelection()")

    # --- build mode bond gestures still work
    js(pg, "window.labile.scheme.setTool('build')")
    drag(pg, scr(pg, 0), scr(pg, 4))
    check(js(pg, "window.labile.core.order(0,4)") == 1, "build: left-drag atom->atom gives order 1")
    drag(pg, scr(pg, 0), scr(pg, 4), "right")
    check(js(pg, "window.labile.core.order(0,4)") == 0.5, "build: right-drag atom->atom gives 0.5")
    js(pg, "window.labile.core.setOrder(0,4,0)")

    # --- camera: right-drag pans, middle-drag rolls (sideways) / zooms (up-down), shift+left rotates
    c0 = cam(pg)
    drag(pg, EMPTY, (EMPTY[0] - 100, EMPTY[1] - 50), "right")
    c1 = cam(pg)
    check(math.dist(c1["target"], c0["target"]) > 0.1, "right-drag pans")
    drag(pg, EMPTY, (EMPTY[0] + 120, EMPTY[1]), "middle")
    c2 = cam(pg)
    check(math.dist(c1["up"], c2["up"]) > 0.1 and abs(c2["dist"] - c1["dist"]) < 1e-3, "middle-drag sideways rolls (no zoom)")
    drag(pg, EMPTY, (EMPTY[0], EMPTY[1] - 80), "middle")
    c3 = cam(pg)
    check(abs(c3["dist"] - c2["dist"]) > 0.1, "middle-drag up/down zooms")
    for tool in ("build", "select"):
        js(pg, f"window.labile.scheme.setTool('{tool}')")
        before = js(pg, "window.labile.viewer.camera.position.toArray()")
        drag(pg, EMPTY, (EMPTY[0] - 100, EMPTY[1] - 50), mods=("Shift",))
        after = js(pg, "window.labile.viewer.camera.position.toArray()")
        tgt = cam(pg)["target"]
        check(math.dist(before, after) > 0.1 and math.dist(tgt, c3["target"]) < 1e-6, f"{tool}: shift+left-drag rotates")
    js(pg, "window.labile.scheme.setTool('build')")
    js(pg, "window.labile.viewer.viewAlong('z'); window.labile.viewer.fit()")
    time.sleep(0.2)

    # --- IQmol bond twist / stretch on a selected bond (C1-C2, the butadiene central bond)
    js(pg, "window.labile.core.select([1, 2])")
    d0, t0 = measure(pg, [1, 2]), measure(pg, [0, 1, 2, 3])
    b1, b2 = scr(pg, 1), scr(pg, 2)
    mid = ((b1[0] + b2[0]) / 2, (b1[1] + b2[1]) / 2)
    drag(pg, b1, (b1[0] + 90, b1[1]), mods=("Control",))
    d1, t1 = measure(pg, [1, 2]), measure(pg, [0, 1, 2, 3])
    check(abs(d1 - d0) < 1e-6 and abs(t1 - t0) > 10, f"ctrl+left-drag twists the bond ({t0:.1f} -> {t1:.1f} deg, length kept)")
    drag(pg, scr(pg, 1), (scr(pg, 1)[0] + 60, scr(pg, 1)[1] - 60), "right", mods=("Control",))
    d2 = measure(pg, [1, 2])
    check(abs(d2 - d1) > 0.1, f"ctrl+right-drag stretches the bond ({d1:.3f} -> {d2:.3f} A)")
    js(pg, "window.labile.core.undo(); window.labile.core.undo(); window.labile.core.clearSelection()")

    geometry_on = js(pg, "!!document.querySelector('details[data-tool=geometry]')")
    if not geometry_on:
        print("skip edit-by-number checks: Geometry panel is disabled in features.json")
    if geometry_on:
        # --- edit by number: dihedral
        js(pg, "window.labile.core.select([0]); window.labile.core.select([1],{add:true}); window.labile.core.select([2],{add:true}); window.labile.core.select([3],{add:true})")
        pg.mouse.move(*EMPTY)
        undo0 = js(pg, "window.labile.core.undoStack.length")
        before = coords(pg)
        pg.keyboard.type("60")
        pg.keyboard.press("Enter")
        check(abs(measure(pg, [0, 1, 2, 3]) - 60) < 0.1, f"type 60 + Enter sets dihedral ({measure(pg, [0, 1, 2, 3]):.2f})")
        check(js(pg, "window.labile.core.undoStack.length") == undo0 + 1, "one undo step per edit")
        pg.screenshot(path=str(out / "geometry-dihedral.png"))
        js(pg, "window.labile.core.undo()")
        check(not moved(before, coords(pg)), "undo restores the geometry")
        # Esc reverts an uncommitted value
        pg.keyboard.type("120")
        pg.keyboard.press("Escape")
        check(not moved(before, coords(pg)), "Esc leaves the geometry untouched")
        check(abs(float(js(pg, "document.querySelector('.geo-value').value")) - measure(pg, [0, 1, 2, 3])) < 0.06, "Esc restores the shown value")
        js(pg, "window.labile.core.clearSelection()")

        # --- edit by number: distance with per-end settings (C0 fixed, C4 translate atom)
        js(pg, "window.labile.core.select([0]); window.labile.core.select([4],{add:true})")
        pg.mouse.move(*EMPTY)
        js(pg, """(() => { const s = document.querySelectorAll('details[data-tool=geometry] select');
          s[0].value = 'fixed'; s[0].dispatchEvent(new Event('change'));
          s[1].value = 'atom'; s[1].dispatchEvent(new Event('change')); })()""")
        before = coords(pg)
        pg.keyboard.type("2.2")
        pg.keyboard.press("Enter")
        check(abs(measure(pg, [0, 4]) - 2.2) < 1e-3, f"distance set to 2.2 ({measure(pg, [0, 4]):.4f})")
        check(moved(before, coords(pg)) == [4], f"only C5 (index 4) moved: {moved(before, coords(pg))}")
        # bond order field is independent of length
        d_before = measure(pg, [0, 4])
        js(pg, """(() => { const o = document.querySelector('.geo-order'); o.value = '0.45'; o.dispatchEvent(new Event('change')); })()""")
        check(js(pg, "window.labile.core.order(0,4)") == 0.45, "order field sets 0.45")
        check(abs(measure(pg, [0, 4]) - d_before) < 1e-9, "order change does not move atoms")
        ends = js(pg, "[...document.querySelectorAll('details[data-tool=geometry] select')].map(s => s.value)")
        check(ends == ["fixed", "atom"], f"end settings survive the re-render: {ends}")
        pg.screenshot(path=str(out / "geometry-distance.png"))

    print("\n".join(errs) or "no page errors")
    br.close()

if errs:
    fails.append("page errors")
sys.exit(1 if fails else 0)
