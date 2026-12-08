#!/usr/bin/env python3
"""RGT1 G10a: SGS1's grader (PD1 P2 exec'd from its pinned source, via sgs1.py's own text up to its 'main' marker) at form
B-T's point n 0.7, T* = 10^(-25.375), both footings; readings T_A (graded, Upsilon held, no refit), T_P, T_x3, T_x10.
    nice -n 15 python3 -I -B rgt1_sparc.py   -> rgt1_sparc.out / .json
kappa = 1/2 and 5.41 FITTED; n and T* FITTED. Adopts nothing."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
SG = os.path.join(REPO, "closure_2026_12_08/SGS1_sparc_grader_under_soft_screen/sgs1.py")
src = open(SG).read(); mk = "# ------------------------------------------------------------------ main"; assert src.count(mk) == 1
sys.argv = [SG, "dry"]; g = dict(__file__=SG, __name__="sgs1_rgt1"); exec(compile(src[:src.index(mk)], "sgs1.py (to main)", "exec"), g)
assert g["PIN_OK"], "SGS1 pins do not match"
N, TS = 0.7, 10 ** (-203 / 8); out = []; RES = dict(n=N, Tstar=TS, line=g["LINE"], footings={})
def P(s): print(s, flush=True); out.append(s)
g["setup"]()
for f in g["FOOT"]:
    u = g["run"](f, None, None); fixk = {r["name"]: r["k"] for r in u["rows"]}; base = u["all"]["rms"]; R = dict(unscreened=base, readings={})
    for rd in g["READINGS"]:
        a = g["run"](f, (N, TS, rd), fixk); b = g["run"](f, (N, TS, rd), None)
        smin = min(x["S_min"] for x in a["rows"]); umax = 1 / smin - 1
        R["readings"][rd] = dict(rms=a["all"]["rms"], refit=b["all"]["rms"], holds=bool(a["all"]["rms"] <= g["LINE"]), min_S=smin, u_max=umax)
        P(f"[{f}] {rd}: rms {a['all']['rms']:.5f} (unscreened {base:.5f}; refit {b['all']['rms']:.5f}) {'HOLDS' if a['all']['rms'] <= g['LINE'] else 'FAILS'} line {g['LINE']}; min S {smin:.4f}")
    A = R["readings"]["T_A"]; bound = 3 * N * A["u_max"] / (1 + A["u_max"]); margin = (g["LINE"] - A["rms"]) / A["rms"]
    R.update(sp_bound=bound, margin=margin, word="PASSES" if (A["holds"] and bound <= margin) else ("FAILS" if not A["holds"] else "NOT GRADED FOR THIS COMPLETION"))
    P(f"[{f}] S' bound 3 n u/(1+u) at the most-screened point {bound:.4f} vs margin (line - rms)/rms {margin:.4f} -> G10a {R['word']}")
    RES["footings"][f] = R
# D1 (departure, stated after the frozen rule's word): pointwise worst case, each point's extra field multiplied by
# S (1 + sgn 3 n u/(1+u)) instead of S, for sgn = +1 and -1 (T_A, Upsilon held). Beside the frozen word only.
import numpy as _np
S0 = g["Sfun"]
for sgn in (1, -1):
    g["Sfun"] = lambda T, n, Ts, _s=sgn: S0(T, n, Ts) * (1 + _s * 3 * n * (_np.power(_np.maximum(T, 0) / Ts, n) / (1 + _np.power(_np.maximum(T, 0) / Ts, n))))
    for f in g["FOOT"]:
        u = g["run"](f, None, None); fixk = {r["name"]: r["k"] for r in u["rows"]}; a = g["run"](f, (N, TS, "T_A"), fixk)
        RES["footings"][f][f"D1_{'plus' if sgn > 0 else 'minus'}"] = a["all"]["rms"]
        P(f"[{f}] D1 pointwise S' worst case sgn {sgn:+d}: rms {a['all']['rms']:.5f} ({'HOLDS' if a['all']['rms'] <= g['LINE'] else 'FAILS'} line {g['LINE']})")
g["Sfun"] = S0
json.dump(RES, open(os.path.join(HERE, "rgt1_sparc.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "rgt1_sparc.out"), "w").write("\n".join(out) + "\n")
