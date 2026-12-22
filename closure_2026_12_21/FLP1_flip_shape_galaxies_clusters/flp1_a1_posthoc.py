#!/usr/bin/env python3
"""FLP1, after the numbers were seen (sets no word): how fast do rotation-curve galaxies go while still on the law? Law shortfall in total mass at the last
measured point against law speed, all SPARC galaxies with x >= 1 there. -> flp1_a1_posthoc.json / .out. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, io, json, math, contextlib
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); import numpy as np
s = open(os.path.join(HERE, "flp1.py")).read(); F = {"__file__": os.path.join(HERE, "flp1.py"), "__name__": "flp1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('RES = dict(lane="FLP1"')], "flp1.py", "exec"), F)
OUT = []; R = {}
def P(t): print(t); OUT.append(t)
for ft, a0 in F["A0"].items():
    q = []
    for n, d in F["sparc"]().items():
        x = math.sqrt(a0 / d["gb"][-1]); v = (a0 * d["gb"][-1] * (d["r"][-1] * F["KPC"]) ** 2) ** .25 / 1e3
        if x >= 1: q.append((v, math.log10(d["D"][-1] / (1 + F["XL"](x))), x, d["r"][-1], n))
    v, E = np.array([a[0] for a in q]), np.array([a[1] for a in q]); R[ft] = [dict(name=a[4], v=a[0], E=a[1], x=a[2], r_kpc=float(a[3])) for a in sorted(q, reverse=True)]
    P(f"[{ft}] shortfall of the law at the last point (dex in total mass): " + "; ".join(f"{lo}-{hi} km/s {np.median(E[k]):+.3f} +- {1.2533 * np.std(E[k]) / math.sqrt(k.sum()):.3f} (n {k.sum()})" for lo, hi in ((50, 100), (100, 150), (150, 200), (200, 240), (240, 400)) for k in [(v >= lo) & (v < hi)] if k.sum() > 1))
    P(f"[{ft}] fastest: " + "; ".join(f"{a[4]} {a[0]:.0f} km/s {a[1]:+.2f} (x {a[2]:.1f}, {a[3]:.0f} kpc)" for a in sorted(q, reverse=True)[:8]))
json.dump(R, open(os.path.join(HERE, "flp1_a1_posthoc.json"), "w"), indent=1); open(os.path.join(HERE, "flp1_a1_posthoc.out"), "w").write("\n".join(OUT) + "\nPost hoc; sets no word. Adopts nothing. kappa = 1/2 FITTED.\n")
