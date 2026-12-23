"""OPR11 blind, step 5: what the threshold costs in SPARC's rotation curves. python3 b_price.py"""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DA = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(HERE))), "real_research", "data"); KPC = 3.0856776e19; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); YV = (.03, .05, .08, .10, .13, .16, .185); L = []
def P(s): print(s, flush=True); L.append(s)
T = {}
for s in open(DA + "/SPARC_Lelli2016c.mrt"):
    w = s.split()
    if len(w) >= 18 and os.path.exists(f"{DA}/sparc_data/{w[0]}_rotmod.dat"): T[w[0]] = (float(w[5]), int(w[17]))
g = {n: np.atleast_2d(np.loadtxt(f"{DA}/sparc_data/{n}_rotmod.dat")) for n, (inc, q) in T.items() if inc >= 30 and q <= 2}; P(f"galaxies in the table with a curve {len(T)}; quality 1 or 2 and 30 degrees or more: {len(g)}")
def pulls(a, d=.5, b=.7): r, v, gas, dk, bu = a[:, 0], a[:, 1], a[:, 3], a[:, 4], a[:, 5]; k = 1e6 / (r * KPC); return (gas * abs(gas) + d * dk * abs(dk) + b * bu * abs(bu)) * k, v * v * k
last = np.array([[x[-1] for x in pulls(a)] for a in g.values()]); al = [pulls(a) for a in g.values()]; al = np.array([np.concatenate([x[i] for x in al]) for i in (0, 1)]).T; law = lambda n: n / 2 + np.sqrt(n * n / 4 + n); O = {}
for f, a0 in A0.items():
    n, o = last.T / a0; n = np.maximum(n, 1e-9); l = law(n); P(f"{f}: at the last points the law alone is off by {np.median(np.log10(o / l)):+.3f} dex (median)")
    for y in YV:
        D0 = y / (1 + y); k = l < y; off = np.log10(o[k] / (n[k] + D0)); offl = np.log10(o[k] / l[k]); kb = o < y; m = np.median(off) if k.any() else 0.; O[f"{f}|{y:g}"] = (k.mean(), m)
        P(f"   y0 {y:g}: beyond the rim {k.sum()} of {len(k)} = {100 * k.mean():.1f} per cent (line 5: {'met' if k.mean() <= .05 else 'MISSED'}); measured over g_N + D0 a0 there {m:+.3f} dex (line 0.05: {'met' if abs(m) <= .05 else 'MISSED'}), +- {1.2533 * off.std() / max(k.sum(), 1) ** .5 if k.any() else 0:.3f}; measured over the law there {np.median(offl) if k.any() else 0:+.3f}; if the measured pull picks the points: {100 * kb.mean():.1f} per cent, {np.median(np.log10(o[kb] / (n[kb] + D0))) if kb.any() else 0:+.3f}")
json.dump(O, open(HERE + "/b_price.json", "w"), indent=0); open(HERE + "/b_price.out", "w").write("\n".join(L) + "\n")
