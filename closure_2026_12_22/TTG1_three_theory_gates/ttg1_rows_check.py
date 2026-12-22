#!/usr/bin/env python3
"""TTG1, known answers for the rows: OVL1's own row program (another road to the same data; its definitions are read, nothing is written there) must return (a) its record for "law plus halo, added", with the published halo response,
and (b) with that response switched off, this lane's rows for the counted halos.    NWT33_DIR=<scratch mirror> python3 -B ttg1_rows_check.py  -> ttg1_rows_check.out ; exit 1 on a miss.
G13a is left out here (its harness writes files). Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REC = os.path.join(HERE, "../OVL1_count_once"); src = open(os.path.join(REC, "ovl1_rows.py")).read(); g = {"__name__": "rec", "__file__": os.path.abspath(os.path.join(REC, "ovl1_rows.py"))}; sys.argv = ["x"]; exec(compile(src[:src.index('P(f"OVL1 rows')], "ovl1_rows.py", "exec"), g)
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
P("TTG1 rows, known answers through OVL1's program. Information only; footings never pooled; kappa = 1/2 FITTED"); J = json.load(open(os.path.join(REC, "ovl1_rows.json")))["rows"]; g["MODE"] = "sum"; std = g["std"]
def row(f): k, r = g["lens"](f); m = g["milky"](f); v = [float(np.median([q[i] for q in m["V"]])) for i in (0, 1)]; return dict(G10a=g["g10a"](f), KRR=k, XCOP=float(g["xcop"](f).mean()), groups=g["groups"](f)[0], V8=v[0], V20=v[1], MW=m["word"])
for f in ("canonical", "alt"):
    g["std"] = std; a = row(f); q = J[f"{f}|law plus halo, added"]; w = dict(G10a=q["G10a"], KRR=q["KRR"], XCOP=q["XCOP"], groups=q["groups2500"][0], V8=q["V"][0], V20=q["V"][1]); check(f"record_{f}", all(abs(a[k] - w[k]) <= 1e-3 * max(1, abs(w[k])) for k in w) and a["MW"] == q["MW"], "OVL1's row returned: " + ", ".join(f"{k} {v:.4g}" if not isinstance(v, str) else f"{k} {v}" for k, v in a.items()))
    g["std"] = lambda b, c: np.ones(np.broadcast(b, c).shape); b = row(f); m = json.load(open(os.path.join(HERE, f"ttg1_rows_{f}_counted.json")))["rows"]; w = dict(G10a=m["G10a"]["value"], KRR=m["G11a"]["value"], XCOP=m["XCOP"]["value"], groups=m["groups_R2500"]["median"], V8=float(np.median([v[0] for v in m["MW"]["V"]])), V20=float(np.median([v[1] for v in m["MW"]["V"]]))); check(f"mine_{f}", all(abs(b[k] - w[k]) <= (0.02 if k == "KRR" else 5e-3) * max(1, abs(w[k])) for k in w), "without the response, its program against this lane's counted halos: " + ", ".join(f"{k} {b[k]:.4g} / {w[k]:.4g}" for k in w))
P(f"checks failed: {BAD}"); open(os.path.join(HERE, "ttg1_rows_check.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
