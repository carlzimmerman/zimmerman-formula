#!/usr/bin/env python3
"""Reviewer, stage 3 (after the comparison): does C1 / A1 still meet G11a if the law's extra pull is cut at large distance, as the action that passes the growth lines needs (SYN11A: 98 per cent kept at 0.5 Mpc,
90 per cent at 1 Mpc around 1e11 Msun at z 0.2)? Same linear lens matrix as the lane (it agrees with the gate's harness to 0.01 in chi2). Two ways to carry SYN11A's printed shares past 1 Mpc:
a = 1/(1 + 0.111 r^2.32), b = exp(-0.105 r^2.32), r in Mpc, the same for every lens mass. An estimate, not a run of the action.   nice -n 10 python3 -B rv_reach.py -> rv_reach.out"""
import os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); MINE = HERE; sys.path[:0] = [os.path.dirname(HERE), HERE]
from all17_lib import *
import rv_cand as Q
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
cnt = json.load(open(os.path.join(Q.REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT33_wanted_share", "nwt33_count.json"))); gb, gl = np.array(cnt["gal_lgMb"]), np.array(cnt["gal_lgM200"]); MB = 10 ** np.interp(np.log10(L.LL), gl, gb)
r = np.maximum(L.RG, 1e-9); SH = {"a": 1 / (1 + 0.111 * r ** 2.32), "b": np.exp(-0.105 * r ** 2.32), "MUTATE: law removed beyond 0.3 Mpc": (r < 0.3) * 1.0}
P("share of the law's extra pull kept at 0.3 / 0.5 / 1 / 2 / 2.7 Mpc: " + "; ".join(f"{k} " + " / ".join(f"{np.interp(x, r, v):.2f}" for x in (0.3, 0.5, 1, 2, 2.7)) for k, v in SH.items()))
for name in ("law_can", "C1", "C2", "law_alt", "A1"):
    foot, q = Q.CURVES[name]; keep = (lambda M, r_, k: 0.0) if q is None else keep_of(foot, q); cold = L.ev(keep, L.LL[:, None], r[None] * 1e3, "lens") * L.COLDF * L.LUMPL if q else np.zeros((len(L.LL), len(r)))
    ext = np.array([Q.M_law(r * 1e3, m, foot) - m for m in MB]); g = g11a(L.lens_vec(cold, foot)); P(f"{name:8s} [{foot}] full law: chi2 {g['chi2']:.2f}, {show_g(g['groups'])}, worst {g['worst']:.2f}, {'PASS' if g['ok'] else 'FAIL'}")
    for k, v in SH.items(): g = g11a(L.lens_vec(cold - (1 - v)[None] * ext, foot)); P(f"         law cut {k}: chi2 {g['chi2']:.2f}, {show_g(g['groups'])}, worst {g['worst']:.2f}, {'PASS' if g['ok'] else 'FAIL'}")
open(os.path.join(MINE, "rv_reach.out"), "w").write("\n".join(OUT) + "\n")
