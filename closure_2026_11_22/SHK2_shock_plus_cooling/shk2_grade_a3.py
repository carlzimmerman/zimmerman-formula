#!/usr/bin/env python3
"""SHK2 AMENDMENTS A3 (copy of shk2_grade_a1.py for the pp arm; POST HOC, reported, never graded into a frozen word): the core diagnostic. Same cell rules as
shk2_grade.py on runs with SHK2_COOLRMIN = 0.3 (= b, the baryons' and the central point's softening length: zones with
centre inside b are not cooled). Usage: python3 -I -B shk2_grade_a3.py C:N[,C:N...] [RUNDIR] -> shk2_grade_a3.out/.json.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import shk2_grade as G                                                     # noqa: E402
pts = [tuple(float(x) for x in p.split(":")) for p in sys.argv[1].split(",")]
rundir = sys.argv[2] if len(sys.argv) > 2 else "runs"
OUT = []; RES = {}
def P(s): print(s, flush=True); OUT.append(s)
P("SHK2 A3 (POST HOC: SHK1 pooled-payment arm pp + cooling + A1 core). Reported only. kappa = 1/2 FITTED; not theory closed.")
for fo in G.FOOT:
    for c, n in pts:
        tg = G.ctag(c, n) + "_core0.3"
        for lab, arm in (("PP", "pp"),):
            cs = G.cells_of(arm, fo, G.MASSES, tg, rundir=rundir)
            w = G.point_word(cs); dw = G.point_word([x for x in cs if x.get("logMb") == 9.4])
            RES[f"{lab}|{fo}|{c:g}|{int(n)}"] = dict(word=w, dwarf=dw, cells=cs)
            P(f"  [{fo}] {lab} core c_psi {c:g} n {int(n)}: {w} (dwarf end {dw}); passes {sum(x.get('passes', 0) for x in cs)}/20")
            for x in cs: P(G.fmt(x, fo, x.get("logMb"), c))
P("Reported only; never changes a frozen word. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(x) for x in o]
    if isinstance(o, (np.floating, float)): return float(o)
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
json.dump(clean(RES), open(os.path.join(HERE, "shk2_grade_a3.json"), "w"), indent=1)
open(os.path.join(HERE, "shk2_grade_a3.out"), "w").write("\n".join(OUT) + "\n")
