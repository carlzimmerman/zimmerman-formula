"""WDS1, beside the grade: does the answer "leads down to the stars" hang on the three numbers of the program (radius of the foot, neighbours looked at, softening of the calm charge)? Finished states of LBL1's runs without the rule (shapes to l = 6, torn-off tails still there) and of the runs with it. python3 -B wds1_knobs.py"""
import glob, os, sys
sys.argv = ["x"]; import numpy as np, wds1 as W
from scipy.spatial import cKDTree
def foot(xs, ms, X, m, calm, near=24, soft=3.):
    cen = np.median(xs, axis=0); Q = np.vstack([X, cen]); p = W.phi(xs, ms, Q, .3)+W.phi(X[calm], m[calm], Q, soft, 1); n = len(Q)
    d, j = cKDTree(Q).query(Q, k=near+1); s = (p[j]-p[:, None])/np.maximum(d, 1e-3); s[j == np.arange(n)[:, None]] = 0; nxt = j[np.arange(n), s.argmin(1)]
    while True:
        two = nxt[nxt]
        if (two == nxt).all(): return np.linalg.norm(Q[nxt[:-1]]-cen, axis=1)
        nxt = two
RAD = (.5, 4/3, 3.)
print("Share of the calm bits from which no way leads to the stars. Foot within 1/2, 4/3, 3 Re, 10, 30 kpc (24 neighbours, softening 3) | share of feet between 1/2 Re and 30 kpc | foot 4/3 Re, neighbours 12, 48 | softening 1.5, 6 kpc. Alt, set P. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED")
for gal, orb in W.GAL+(("3e10", "alone"), ("1e11", "alone")):
    for name, pat in (("without the rule", f"lbl1/runs_l6/L6_{gal}_{orb}_d1_place_t_t%d.npz"), ("with it", f"wds1/runs/P_{gal}_{orb}_d1_way_t%d.npz")):
        for t in (2, 3, 4, 5):
            f = os.path.join(W.DATA, pat % t)
            if not os.path.exists(f): continue
            z = np.load(f); st = z["st"]; s = st == 0; c = ~s; X, m, calm = z["x"][c], z["m"][c], st[c] == 1; a = (z["x"][s], z["m"][s], X, m, calm); Re = W.RE[gal]
            if calm.sum() < 50: continue
            r = foot(*a)[calm]; o = lambda q, R=4/3*Re: np.mean(q >= R)
            print(f"  {gal} {orb:9s} {name:16s} t {t} calm {calm.sum():5d} | "+" ".join(f"{o(r, k*Re):.3f}" for k in RAD)+f" {o(r, 10):.3f} {o(r, 30):.3f} | {np.mean((r >= .5*Re) & (r < 30)):.4f} | {o(foot(*a, near=12)[calm]):.3f} {o(foot(*a, near=48)[calm]):.3f} | {o(foot(*a, soft=1.5)[calm]):.3f} {o(foot(*a, soft=6.)[calm]):.3f}", flush=True)
