#!/usr/bin/env python3
"""TOR1, part C, on paper, no vote: could the torn-off piece become a halo of its own for nearly nothing?   python3 -B third.py [s=3,5,8,12] [which=orig|place|all]
All calm bits of the galaxy that the galaxy does not hold (RULES.md's count) go together from kind g to a kind t with a field of its own. By energy.py, for one unit of the mass moved:
  free: F[g without them] - F[g], RULES.md's way (they become broken);   cost: F[g without them] + F[t] - F[g].
Beside: what a touch has to pay with, w^2/4, own (16 nearest cold bits) and with the cluster's charge; push and wall of the torn-off part on the held calm bits (gone once it is a kind of its own)."""
import os, sys, json
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import energy as N, tor1 as T
L = os.path.join(HERE, "..", "..", "_external_data", "lbl1"); opt = dict(a.split("=") for a in sys.argv[1:] if "=" in a); SM = [float(q) for q in opt.get("s", "3,5,8,12").split(",")]; which = opt.get("which", "all")
F_ = [("orig", "runs/P_%s_%s_d1_orig", g, o) for g, o in (("3e10", "round500"), ("1e11", "o1000_150"), ("1e11", "round500"), ("3e10", "o1000_150"))]+[("place l=2", "runs/P_%s_%s_d1_place_t", g, o) for g, o in (("3e10", "round500"), ("1e11", "o1000_150"))]+[("place l=6", "runs_l6/L6_%s_%s_d1_place_t", g, o) for g, o in (("3e10", "round500"), ("1e11", "o1000_150"))]
lR, tb = T.cluster(T.lib(6, 256, 16), "P"); OUT = []
print("run, billion years | torn-off calm bits, held calm bits | where: 10, 50, 90 % kpc | s | free: to broken | cost: to a kind of its own | F[t] alone | w^2/4: own touches 50, 90 %; with the cluster's charge 10, 50 % | pull of the torn-off part's push and wall on held calm bits at 10-30, 30-60, 60-100 kpc, size (their own halo's)", flush=True)
for lab, pat, gal, orb in F_:
    if which != "all" and not lab.startswith(which): continue
    for t in range(1, 6):
        f = os.path.join(L, pat % (gal, orb)+f"_t{t}.npz")
        if not os.path.exists(f): continue
        z = np.load(f); ns = len(z["st"])-len(z["hg"]); x, v, st, held, m = z["x"][ns:], z["v"][ns:], z["st"][ns:], z["held"][ns:] > 0, float(z["m"][-1]); g = st == 1; tail = g & ~held; r = np.linalg.norm(x, axis=1)
        if tail.sum() < 5: print(f"{lab} {gal} {orb} {t} | {tail.sum()} torn off, {(g & held).sum()} held: nothing to read"); continue
        j = cKDTree(x).query(x[tail], 17)[1][:, 1:]; w4 = ((v[tail][:, None]-v[j])**2).sum(2).ravel()/4; R = np.linalg.norm(x[tail]+z["cen"], axis=1); sg = np.interp(np.log(R), lR, tb[6]); rng = np.random.default_rng(1); c4 = ((v[tail]+z["vc"]-sg[:, None]*rng.normal(size=(tail.sum(), 3)))**2).sum(1)/4
        main = (gal, orb) in (("3e10", "round500"), ("1e11", "o1000_150")) and t in (2, 3)   # all smoothing lengths there, 5 and 8 kpc elsewhere
        for s in SM if main else [q for q in SM if q in (5, 8)]:
            h = max(3. if gal == "3e10" else 4., s*.8); A = h*round((192 if gal == "3e10" else 224)/h/2)*2; G_ = N.Grid(A, h, 4*A, z["cen"].astype(float), "P", off=(.37, -.21, .13)); D, Dt = G_.D(x[g], m, s), G_.D(x[tail], m, s); k = m*tail.sum(); Fg, Fr, Ft = [sum(G_.F(q)) for q in (D, D-Dt, Dt)]; free, cost = (Fr-Fg)/k, (Fr+Ft-Fg)/k; txt = []
            for lo, hi in ((10, 30), (30, 60), (60, 100)):
                i = np.flatnonzero(g & held & (r >= lo) & (r < hi))[:400]
                if len(i) < 20: txt.append("-"); continue
                a, b = G_.slope(D, x[i], s)[1], G_.slope(D-Dt, x[i], s)[1]; txt.append(f"{np.median(np.linalg.norm(a-b, axis=1)):.0f} ({np.median(np.linalg.norm(b, axis=1)):.0f})")
            OUT.append(dict(run=lab, gal=gal, orb=orb, t=t, s=s, n=int(tail.sum()), held=int((g & held).sum()), free=free, cost=cost, Ft=Ft/k)); print(f"{lab} {gal} {orb} {t} | {tail.sum()}, {(g & held).sum()} | {np.percentile(r[tail], [10, 50, 90]).round().astype(int)} | {s:g} | {free:8.0f} | {cost:8.0f} | {Ft/k:8.0f} | {np.median(w4):.0f}, {np.percentile(w4, 90):.0f}; {np.percentile(c4, 10):.0f}, {np.median(c4):.0f} | {', '.join(txt)}", flush=True)
json.dump(OUT, open(os.path.join(HERE, "..", "..", "_external_data", "tor1", f"third_{which}.json"), "w"))
