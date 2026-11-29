#!/usr/bin/env python3
"""SHK2 AMENDMENTS A2 (POST HOC, reported only): the cluster-like cell log M_b 11.5 with (i) C1 canonical re-run at a
900 s cap (runs_cap900/) and (ii) A1's core arm (no cooling for zones with centre < b) at c_psi 0.3, 1, 3, n 3, 5.
Same cell rules; STANDS ON THE LAW if both k cells pass all five. -> shk2_grade_a2.out/.json. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import shk2_grade as G                                                     # noqa: E402
OUT = []; RES = {}
def P(s): print(s, flush=True); OUT.append(s)
P("SHK2 A2 (POST HOC): log M_b 11.5, reported only. kappa = 1/2 FITTED; not theory closed.")
rows = [("C1 canonical, 900 s cap", "canonical", "nocool", "runs_cap900", None)]
for fo in G.FOOT:
    for c, n in ((0.3, 3), (0.3, 5), (1.0, 3), (1.0, 5), (3.0, 3), (3.0, 5)):
        rows.append((f"MAIN core c_psi {c:g} n {n}", fo, G.ctag(c, n) + "_core0.3", "runs", c))
for lab, fo, tg, rd, c in rows:
    cs = G.cells_of("main", fo, (11.5,), tg, rundir=rd)
    if any(x.get("missing") for x in cs):
        P(f"  [{fo}] {lab}: missing"); continue
    stands = all(x["evaluable"] and all(x[t] for t in G.TESTS) for x in cs)
    fails = sorted({t for x in cs for t in G.TESTS if not x[t]})
    wd = "STANDS ON THE LAW" if stands else ("NOT EVALUABLE" if not all(x["evaluable"] for x in cs) else "DOES NOT STAND (fails " + ", ".join(fails) + ")")
    RES[f"{fo}|{lab}"] = dict(word=wd, cells=cs)
    P(f"  [{fo}] {lab}: {wd}" + (f" (c_psi = {c * G.vf_kms(fo, 11.5):.0f} km/s)" if c else ""))
    for x in cs: P(G.fmt(x, fo, 11.5, c))
P("Reported only; never changes a frozen word. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(x) for x in o]
    if isinstance(o, (np.floating, float)): return float(o)
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
json.dump(clean(RES), open(os.path.join(HERE, "shk2_grade_a2.json"), "w"), indent=1)
open(os.path.join(HERE, "shk2_grade_a2.out"), "w").write("\n".join(OUT) + "\n")
