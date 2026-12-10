#!/usr/bin/env python3
"""ORI1 post hoc (information only, not in any word; written after the T1 / T3 numbers were seen).
Mixture: a fraction f of HUD HI discs share the optical body's tilt (the optical surface-brightness selection acts on
their HI tilt); 1 - f are independent (flux weight only). For f in 0..1: (a) the orientation-free deficit Delta_T1 with
the mixture model; (b) simulated rho(u, q) for law-obeying catalogues at that f, with intrinsic V scatter 0 and 0.05 dex
(0.10 dex in g) about the fitted level. Observed rho(u, q) = -0.33 picks the f range.
python3 -B ori1_mix_posthoc.py -> ori1_mix_posthoc.out"""
import os, io, math, contextlib, numpy as np
from scipy import stats
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ori1.py")).read(); cut = src.index('P("\\nK1 planted')
g = {"__file__": os.path.abspath("ori1.py"), "__name__": "mix"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "ori1.py", "exec"), g)
HUD, A0, CIG, LOGS = g["HUD"], g["A0"], g["CIG"], g["LOGS"]; mu = g["model_u"]; zval = g["zval"]; vlaw = g["vlaw"]
sg = g["sig_raw"](6.0); SEED = g["SEED"]
def wmix(r, V, f):
    ua, wa = mu(r, V, sg(r), None, 1.0, dict(optical=True)); _, wi = mu(r, V, sg(r), None, 1.0, dict(optical=False))
    return ua, f * wa + (1 - f) * wi, wa, wi
def delta_t1(f, foot):
    Z = np.empty((len(HUD), len(LOGS)))
    for j, r in enumerate(HUD):
        V0 = vlaw(r, A0[foot])
        for k, ls in enumerate(LOGS):
            V = V0 * 10 ** ls; ug, w, _, _ = wmix(r, V, f); Z[j, k] = zval(r["W"] / (2 * V), ug, w, r["eW"])
    d = g["solve_s"](Z); rng = np.random.default_rng(SEED)
    bs = [g["solve_s"](Z[rng.integers(0, len(HUD), len(HUD))]) for _ in range(400)]
    return d, np.percentile(bs, [2.5, 97.5])
qv = np.array([r["q"] for r in HUD])
def sim_rho(f, foot, s, sv, nsim=150):
    rng = np.random.default_rng(SEED + 7); Vl = np.array([vlaw(r, A0[foot]) for r in HUD]); out = []
    for _ in range(nsim):
        uu = []; qq = []
        for r, V0 in zip(HUD, Vl):
            V = V0 * s * 10 ** (sv * rng.standard_normal())
            ug, _, wa, wi = wmix(r, V, f)
            wf = np.maximum(ug, 1e-3) ** -0.75; wf /= wf.sum(); wo = wa / wf; wo /= wo.sum()   # optical selection alone
            if rng.random() < f:
                j = rng.choice(len(CIG), p=wa); ci_opt = CIG[j]
            else:
                j = rng.choice(len(CIG), p=wi); ci_opt = CIG[rng.choice(len(CIG), p=wo)]
            uu.append(2 * V * ug[j] * (1 + r["eW"] * rng.standard_normal()) / (2 * V0))
            qq.append(np.clip(g["qof"](ci_opt) + r["sq"] * rng.standard_normal(), 0.05, 1.0))
        out.append(stats.spearmanr(uu, qq)[0])
    return np.percentile(out, [2.5, 50, 97.5])
L = []
for foot in ("canonical", "alt"):
    for f in (0.0, 0.25, 0.5, 0.75, 1.0):
        d, ci = delta_t1(f, foot); s = 10 ** (d / 2)
        r0 = sim_rho(f, foot, s, 0.0); r1 = sim_rho(f, foot, s, 0.05)
        L.append(f"[{foot}] f_aligned {f:.2f}: Delta_T1 {d:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}]; sim rho(u,q) no scatter {r0[1]:+.2f} [{r0[0]:+.2f}, {r0[2]:+.2f}], 0.05 dex V scatter {r1[1]:+.2f} [{r1[0]:+.2f}, {r1[2]:+.2f}]  (observed -0.33)")
        print(L[-1], flush=True)
open("ori1_mix_posthoc.out", "w").write("\n".join(L) + "\n")
