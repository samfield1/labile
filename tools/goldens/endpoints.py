"""Endpoint goldens: the Python server's JSON responses (server.py + live.py, desktop reference)
that app/src/engine/handlers.ts must reproduce.

Calls the endpoint functions in labile.server directly, one fresh session (and a cleared AO-matrix
cache) per scenario, and records every request body and the full response. Mesh arrays are
reduced to vertex/face counts and surface area (the TS test recomputes those from its own mesh).

Scenarios (tests/goldens/endpoints/<name>.json):
  formamide_gfn2   singlepoint, orbital HOMO/LUMO, ibos, bond_orbitals (C=O, O), donor_acceptor, export
  track_butadiene  GFN1 twist of the central dihedral through the HOMO/HOMO-1 swap; tracked vectors
  track_ibo_da     IBO:k and ANTI:k tracked over small steps of da_endo_ts (GFN2)
  da_water         da_endo_ts GFN2 + ALPB(water) singlepoint
  allyl_gfn2       open shell singlepoint + HOMO
  ipea1_water      IPEA1 singlepoint works, orbital raises
  job_gfnts        server._run_job('gfnts') result shape on a perturbed molecule

    uv run python tools/goldens/endpoints.py
"""
import base64
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
# this directory holds modules named like libraries (rdkit.py): keep it off sys.path
sys.path = [p for p in sys.path if Path(p or ".").resolve() != HERE]
from labile import basis  # noqa: E402

basis.CACHE_DIR = Path(tempfile.mkdtemp(prefix="labile-endpoints-basis-"))  # never touch ~/.cache/labile
for lv in (1, 2):
    doc = json.loads((ROOT / "app" / "src" / "data" / f"gfn{lv}-basis.json").read_text())
    (basis.CACHE_DIR / f"gfn{lv}-basis.json").write_text(json.dumps(doc["shells"]))

import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location("golden_cases", HERE / "cases.py")
_cases = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_cases)
load = _cases.load

from labile import live, server  # noqa: E402

OUT = ROOT / "tests" / "goldens" / "endpoints"
server.RUNS = Path(tempfile.mkdtemp(prefix="labile-endpoints-runs-"))
CASES = load()

ROUTES = {
    "/api/singlepoint": server.singlepoint, "/api/orbital": server.orbital,
    "/api/bond_orbitals": server.api_bond_orbitals, "/api/donor_acceptor": server.api_donor_acceptor,
    "/api/ibos": server.api_ibos, "/api/untrack": server.untrack, "/api/export": server.export,
}


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def mesh_summary(m):
    if m is None:
        return None
    v = np.frombuffer(base64.b64decode(m["vertices"]), "<f4").reshape(-1, 3).astype(float)
    f = np.frombuffer(base64.b64decode(m["faces"]), "<u4").reshape(-1, 3)
    area = 0.5 * np.linalg.norm(np.cross(v[f[:, 1]] - v[f[:, 0]], v[f[:, 2]] - v[f[:, 0]]), axis=1).sum()
    return {"n_vertices": int(len(v)), "n_faces": int(len(f)), "area": float(area)}


def call(steps, path, body):
    """Run one endpoint, record the step."""
    step = {"path": path, "body": clean(body)}
    try:
        res = ROUTES[path](body)
    except Exception as exc:  # noqa: BLE001
        detail = getattr(exc, "detail", None)
        step["error"] = {"type": type(exc).__name__, "message": str(detail if detail is not None else exc)}
        steps.append(step)
        return None
    if hasattr(res, "body"):  # PlainTextResponse
        res = res.body.decode()
    elif path == "/api/orbital":
        res = dict(res)
        res["positive"] = mesh_summary(res.get("positive"))
        res["negative"] = mesh_summary(res.get("negative"))
    step["response"] = clean(res)
    steps.append(step)
    return res


def fresh():
    server.SESSIONS = {}
    live._AO.clear()


def write(name, doc):
    p = OUT / f"{name}.json"
    p.write_text(json.dumps(clean(doc)))
    print(f"wrote {p.name} ({p.stat().st_size / 1e3:.0f} kB)")


def with_coords(mol, X):
    d = json.loads(json.dumps(mol))
    for a, x in zip(d["atoms"], X):
        a["x"], a["y"], a["z"] = float(x[0]), float(x[1]), float(x[2])
    return d


def coords(mol):
    return np.array([[a["x"], a["y"], a["z"]] for a in mol["atoms"]])


def tracked_state(cid, label):
    t = server.SESSIONS[cid].tracked.get(label)
    return None if t is None else {"index": t.index, "overlap": float(t.overlap), "coeffs": t.coeffs.tolist(),
                                   "kind": server.SESSIONS[cid].overlap_kind}


# -- 1. formamide ---------------------------------------------------------------------------------
def formamide():
    fresh()
    mol, steps, cid, M = CASES["formamide"], [], "c1", "GFN2-xTB"
    base = {"molecule": mol, "method": M, "client": cid}
    call(steps, "/api/singlepoint", {**base, "window": 8})
    call(steps, "/api/orbital", {**base, "label": "HOMO"})
    call(steps, "/api/orbital", {**base, "label": "LUMO"})
    call(steps, "/api/ibos", base)
    els = [a["el"] for a in mol["atoms"]]
    c, o = els.index("C"), els.index("O")
    bo_co = call(steps, "/api/bond_orbitals", {**base, "atoms": [c, o]})
    bo_o = call(steps, "/api/bond_orbitals", {**base, "atoms": [o]})
    bo_n = call(steps, "/api/bond_orbitals", {**base, "atoms": [els.index("N")]})
    lone = [x["label"] for x in bo_o["orbitals"] if x["kind"] == "n"]
    anti = [x["label"] for x in bo_co["orbitals"] if x["kind"] == "pi*"]
    for d in lone + [x["label"] for x in bo_n["orbitals"] if x["kind"] == "n"]:
        for a in [x["label"] for x in bo_co["orbitals"] if x["kind"].endswith("*")]:
            call(steps, "/api/donor_acceptor", {"client": cid, "donor": d, "acceptor": a})
    call(steps, "/api/orbital", {**base, "label": lone[0], "recompute": False})
    call(steps, "/api/orbital", {**base, "label": anti[0], "recompute": False})
    call(steps, "/api/export", {"molecule": mol, "fmt": "xyz"})
    call(steps, "/api/export", {"molecule": mol, "fmt": "molden", "method": M})
    call(steps, "/api/untrack", {"client": cid, "label": "HOMO"})
    write("formamide_gfn2", {"case": "formamide", "steps": steps})


# -- 2. tracking through a HOMO / HOMO-1 swap ------------------------------------------------------
def rotate(X, a, b, idx, ang):
    k = X[b] - X[a]
    k = k / np.linalg.norm(k)
    out = X.copy()
    cs, sn = np.cos(ang), np.sin(ang)
    for i in idx:
        v = X[i] - X[a]
        out[i] = X[a] + v * cs + np.cross(k, v) * sn + k * (k @ v) * (1 - cs)
    return out


def track_butadiene():
    fresh()
    mol, steps, cid = CASES["butadiene"], [], "c2"
    X = coords(mol)
    # twist C0=C1-C2=C3 about C1-C2: rotate C3 and the H's on C2 and C3. HOMO and HOMO-1 swap between
    # 90 and 100 degrees (checked below), the avoided crossing commitment 2 is about.
    angles = [60, 70, 80, 90, 100, 110, 120, 130]
    frames = []
    for ang in angles:
        m = with_coords(mol, rotate(X, 1, 2, [3, 7, 8, 9], np.radians(ang)))
        fr = {"angle": ang, "molecule": m, "steps": []}
        for label in ("HOMO", "LUMO"):
            body = {"molecule": m, "method": "GFN1-xTB", "client": cid, "label": label}
            call(fr["steps"], "/api/orbital", body)
            fr["steps"][-1]["tracked"] = tracked_state(cid, label)
        frames.append(fr)
    called = [f["steps"][0]["response"]["now_called"] for f in frames]
    assert "HOMO-1" in called, called  # an index change really happened
    write("track_butadiene_gfn1", {"case": "butadiene", "method": "GFN1-xTB", "frames": frames})


def track_ibo_da():
    fresh()
    mol, cid, M = CASES["da_endo_ts"], "c3", "GFN2-xTB"
    rng = np.random.default_rng(12345)
    D = rng.normal(size=(len(mol["atoms"]), 3))
    X = coords(mol)
    pre = []
    # choose the labels at the first geometry: a sigma IBO of a C-C bond and a pi* of a C=C
    els = [a["el"] for a in mol["atoms"]]
    pairs = [(b["i"], b["j"]) for b in mol["bonds"] if els[b["i"]] == "C" and els[b["j"]] == "C" and b["order"] >= 0.99]
    ibo_label, anti_label = None, None
    for i, j in pairs:
        r = call(pre, "/api/bond_orbitals", {"molecule": mol, "method": M, "client": "probe", "atoms": [i, j]})
        for x in r["orbitals"]:
            if ibo_label is None and x["kind"] == "sigma":
                ibo_label = x["label"]
            if anti_label is None and x["kind"] == "pi*":
                anti_label = x["label"]
    assert ibo_label and anti_label, (ibo_label, anti_label)
    fresh()
    frames = []
    for k in range(4):
        m = with_coords(mol, X + 0.02 * k * D)
        fr = {"scale": 0.02 * k, "molecule": m, "steps": []}
        for label in (ibo_label, anti_label, "HOMO"):
            call(fr["steps"], "/api/orbital", {"molecule": m, "method": M, "client": cid, "label": label})
            fr["steps"][-1]["tracked"] = tracked_state(cid, label)
        frames.append(fr)
    write("track_ibo_da_gfn2", {"case": "da_endo_ts", "method": M, "labels": [ibo_label, anti_label, "HOMO"],
                                "displacement_seed": 12345, "frames": frames})


# -- 3-5. small scenarios ----------------------------------------------------------------------------
def da_water():
    fresh()
    steps = []
    call(steps, "/api/singlepoint", {"molecule": CASES["da_endo_ts"], "method": "GFN2-xTB", "solvent": "water",
                                     "client": "c4"})
    call(steps, "/api/orbital", {"molecule": CASES["da_endo_ts"], "method": "GFN2-xTB", "solvent": "water",
                                 "client": "c4", "label": "LUMO"})
    write("da_water_gfn2", {"case": "da_endo_ts", "steps": steps})


def allyl():
    fresh()
    steps = []
    base = {"molecule": CASES["allyl"], "method": "GFN2-xTB", "client": "c5"}
    call(steps, "/api/singlepoint", base)
    call(steps, "/api/orbital", {**base, "label": "HOMO"})
    write("allyl_gfn2", {"case": "allyl", "steps": steps})


def ipea1():
    fresh()
    steps = []
    base = {"molecule": CASES["water"], "method": "IPEA1-xTB", "client": "c6"}
    call(steps, "/api/singlepoint", base)
    call(steps, "/api/orbital", {**base, "label": "HOMO"})
    call(steps, "/api/export", {"molecule": CASES["water"], "fmt": "molden", "method": "IPEA1-xTB"})
    write("ipea1_water", {"case": "water", "steps": steps})


# -- 6. the gfnts job ---------------------------------------------------------------------------------
def job_gfnts():
    g = json.loads((ROOT / "tests/goldens/tb/gfnts_da_endo_ts_pert.json").read_text())
    frames = []
    msg = {"molecule": g["molecule"], "solvent": None, "restraints": [], "params": {"stream_every": 3}}
    res = server._run_job("gfnts", msg, frames.append)
    write("job_gfnts", {"case": "da_endo_ts_pert", "message": msg, "n_frames": len(frames),
                        "first_step": frames[0]["step"], "frame_steps": [f["step"] for f in frames],
                        "result": res})
    bad = None
    try:
        server._run_job("nonsense", msg, frames.append)
    except Exception as exc:  # noqa: BLE001
        bad = f"{type(exc).__name__}: {exc}"
    print("unknown op ->", bad)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for fn in (formamide, track_butadiene, track_ibo_da, da_water, allyl, ipea1, job_gfnts):
        fn()
