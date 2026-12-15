"""Compare harness outputs: wasm vs native (energy Eh, gradient Eh/bohr, seconds per call)."""
import sys

def rd(p):
    e, g, t = None, [], None
    for line in open(p):
        w = line.split()
        if w[0] == "energy":
            e = float(w[1])
        elif w[0] == "grad":
            g += [float(x) for x in w[-3:]]
        elif w[0] == "seconds_per_call":
            t = float(w[1])
    return e, g, t

home = sys.argv[1] if len(sys.argv) > 1 else "/home/ec2-user"
print(f"{'case':24s} {'|dE| Eh':>9s} {'max|dG|':>9s} {'native s':>9s} {'wasm s':>9s} {'wasm/nat':>8s}")
for m in ("GFN1", "GFN2"):
    for g in ("water", "da_endo_ts", "strychnine", "taxol"):
        a, b = rd(f"{home}/out_native_{m}_{g}.txt"), rd(f"{home}/out_wasm_{m}_{g}.txt")
        dg = max(abs(x - y) for x, y in zip(a[1], b[1]))
        print(f"{m + ' ' + g:24s} {abs(a[0] - b[0]):9.1e} {dg:9.1e} {a[2]:9.4f} {b[2]:9.4f} {b[2] / a[2]:8.2f}")
