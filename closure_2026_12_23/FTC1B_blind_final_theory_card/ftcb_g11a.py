#!/usr/bin/env python3
"""FTC1B: blind fit of G11a with the star-mass errors as priors, from the tables of ftcb_lens.py. Information only; kappa = 1/2, 5.41, L* FITTED; footings never pooled."""
import os, sys, json, math
os.environ["OMP_NUM_THREADS"] = "1"; H = os.path.dirname(os.path.abspath(__file__))
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from scipy.stats import chi2 as X2
OUT = []; bad = 0
def P(s=""): print(s, flush=True); OUT.append(s)
D = {a: json.load(open(os.path.join(H, f"ftcb_lens_{a}.json"))) for a in ("B", "law", "L") if os.path.exists(os.path.join(H, f"ftcb_lens_{a}.json"))}
R = np.array(D["B"]["R"]); d = np.array(D["B"]["d"]); C = np.array(D["B"]["C"]); RR = np.tile(R, 4)
GI = {k: np.where((RR >= a) & (RR <= b))[0] for k, (a, b) in dict(G100=(.08, .13), G200=(.15, .25), G300=(.28, .45), G1M=(.5, 1.1), G3M=(1.3, 2.7)).items()}
IN = np.where((RR >= .08) & (RR < .3))[0]; ALL = np.sort(np.concatenate(list(GI.values()))) ; ALL = np.where((RR >= .08) & (RR <= 2.7))[0] if len(ALL) != 48 else ALL
P(f"points inside 0.3 Mpc {len(IN)} at {np.unique(RR[IN]).round(3).tolist()}; all {len(ALL)}")
class M:
    def __init__(s, arm, f):
        m = {k: np.array(v) for k, v in D[arm]["m"][f].items() if k != "stored"}; z = m["0.0:0.0"]; s.z = z
        xs = sorted(float(k.split(":")[0]) for k in m if k.endswith(":0.0")); s.r = CubicSpline(xs, [m[f"{x:.1f}:0.0"] for x in xs])
        ys = sorted(float(k.split(":")[1]) for k in m if k.startswith("0.0:")); s.b = CubicSpline(ys, [m[f"0.0:{y:.1f}"] for y in ys])
        s.mix = max(float(np.max(np.abs(s(a, b) / m[f"{a:.1f}:{b:.1f}"] - 1)[ALL])) for a, b in ((.3, .1), (.5, -.2)))
    def __call__(s, a, b): return s.r(a) + s.b(b) - s.z
def fit(mod, y, idx, Cov, f=1., par="A", amp=1., s1=.20, s2=.14):
    Ci = np.linalg.inv(Cov[np.ix_(idx, idx)])
    rb = (lambda t, u: (t + u, t)) if par == "A" else (lambda t, u: (t + u / 2, t - u / 2))   # A: blue = t, red = t + u ; B: split evenly
    def q(p): r = (y - amp * mod(*np.clip(rb(*p), -.8, 1.)))[idx]; return float(r @ Ci @ r) + (p[0] / (s1 * f))**2 + (p[1] / (s2 * f))**2
    o = min((minimize(q, x0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-4)) for x0 in ((0., 0.), (.2 * f, .1 * f))), key=lambda o: o.fun); m = amp * mod(*np.clip(rb(*o.x), -.8, 1.))
    return o.fun, o.x, m
def grp(m, y, g, Cov=C): i = GI[g]; Ci = np.linalg.inv(Cov[np.ix_(i, i)]); w = m[i] @ Ci @ m[i]; return float(m[i] @ Ci @ y[i] / w), float(w**-.5)
def judge(c, n, gs):
    p = X2.sf(c, n); w = max(abs(a - 1) / e for a, e in gs); return p, w, ("PASSES" if p >= .01 and w <= 2 else "FAILS EVEN SO" if p < .0027 or w >= 3 else "STRAINED")
far = np.where(RR >= .3)[0]
def cov30(m, k=.3): v = np.zeros(60); v[far] = k * m[far]; return v
RES = {}
for arm in D:
    for f in ("canonical", "alt"):
        s0 = np.array(D[arm]["m"][f]["stored"]); r = lambda m, i: float((d - m)[i] @ np.linalg.solve(C[np.ix_(i, i)], (d - m)[i])); mod = M(arm, f)
        P(f"\n{arm} {f}: stored 48 pts {r(s0, ALL):.2f}, 16 pts {r(s0, IN):.1f}; published 16 pts {r(mod.z, IN):.1f}, 48 pts {r(mod.z, ALL):.1f}; mixed shift = sum of singles to {100 * mod.mix:.3f} per cent")
        for par in "AB":
            c, x, m = fit(mod, d, IN, C, par=par); gs = [grp(m, d, g) for g in ("G100", "G200")]; p, w, wd = judge(c, 16, gs); RES[arm, f, par] = wd
            P(f"  16 pts, reading {par}: chi2+cost {c:.1f}, p {p:.4f} (14 dof without cost: {X2.sf(c - (x[0] / .2)**2 - (x[1] / .14)**2, 14):.4f}); all {x[0]:+.3f}, red-blue {x[1]:+.3f}; groups " + ", ".join(f"{a:.3f}+-{e:.3f} ({(a - 1) / e:+.1f})" for a, e in gs) + f" -> {wd}")
        c, x, m = fit(mod, d, IN, C)
        fs = []
        for k in np.arange(.05, 1.51, .05):
            c1, x1, m1 = fit(mod, d, IN, C, f=k); fs.append((round(float(k), 2), judge(c1, 16, [grp(m1, d, g) for g in ("G100", "G200")])[2] == "PASSES"))
        ok = [k for k, v in fs if v]; P(f"  f: passes at {ok[0] if ok else 'none'} to {ok[-1] if ok else ''} (grid 0.05, to 1.5)")
        # 48 points: 30 per cent for far points. (a) independent errors, (b) one common error, model amplitude
        for nm in ("each far point apart", "one common far error"):
            Cv = C.copy(); mm = mod.z
            for _ in range(6):
                v = cov30(mm); Cv = C + (np.diag(v**2) if nm[0] == "e" else np.outer(v, v)); c, x, mm = fit(mod, d, ALL, Cv)
            gs = [grp(mm, d, g, Cv) for g in GI]; p, w, wd = judge(c, 48, gs); P(f"  48 pts, 30 per cent, {nm}: {c:.1f}, p {p:.2g}; all {x[0]:+.2f}, red-blue {x[1]:+.2f}; groups " + " ".join(f"{a:.2f}({(a - 1) / e:+.1f})" for a, e in gs) + f" -> {wd}")
        c, x, m = fit(mod, d, ALL, C); gs = [grp(m, d, g) for g in GI]; P(f"  48 pts, masses free, no far error: {c:.1f}, p {X2.sf(c, 48):.1g}; groups " + " ".join(f"{a:.2f}({(a - 1) / e:+.1f})" for a, e in gs))
        # ETM1's weighing, held
        a = {"canonical": .391, "alt": .375}[f]; m = mod(a, 0.); P(f"  red +{a} (ETM1), blue as published: 16 pts {r(m, IN):.1f} p {X2.sf(r(m, IN), 16):.3g}, groups " + ", ".join("%.2f(%+.1f)" % (q[0], (q[0] - 1) / q[1]) for q in (grp(m, d, g) for g in ("G100", "G200"))))
        if arm == "B":
            rng = np.random.default_rng(5); Lc = np.linalg.cholesky(C); n = 200; ps = {1: 0, 2: 0}; f2w = 0
            for amp in (1, 2):
                for _ in range(n):
                    y = amp * mod.z + Lc @ rng.standard_normal(60); c1, _, m1 = fit(mod, y, IN, C); ps[amp] += judge(c1, 16, [grp(m1, y, g) for g in ("G100", "G200")])[2] == "PASSES"
            y = 2 * mod.z; c2, x2, m2 = fit(mod, y, IN, C)
            P(f"  planted: own light passes {ps[1]} of {n}; twice the light fails {n - ps[2]} of {n} (noise-free twice: {c2:.1f}, shifts {x2[0]:+.2f}, {x2[1]:+.2f})")
            c, x, m = fit(mod, d, IN, C, amp=1 / 3); wd = judge(c, 16, [grp(m, d, g) for g in ("G100", "G200")])[2]; P(f"  sabotage, light / 3: {c:.1f} -> {wd}"); bad |= wd == "PASSES"
open(os.path.join(H, "ftcb_g11a.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(int(bad))
