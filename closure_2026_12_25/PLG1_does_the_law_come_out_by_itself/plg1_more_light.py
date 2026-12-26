"""PLG1 A1: sums of WLS1's stored light (read only) for lone star-forming galaxies, per survey, class, ring and 20 patches: old (LSP1's list), new (145,540 others), both. No fit, no speed.
python3 -B -W ignore plg1_more_light.py -> plg1_light_old.npz, plg1_light_new.npz, plg1_light_both.npz      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, numpy as np; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(H, "..", "..", "closure_2026_12_23", "WLS1_where_light_stops"); sys.path.insert(0, L); os.chdir(L)
import wls1_lib as W
F = W.Field(reps=(("main", range(4), True),), forecasts=False); lone = F.d.lone.values; old = F.d.old.values
def make(name, use):
    o = {k: np.zeros((2, 6, W.NR, 20)) for k in ("S0", "S1", "S2", "R0", "R2")}
    for n, sk in enumerate(W.SKY):
        I, s, r = F.Q["main", sk]; k = use[I]; I, s, r = I[k], s[k], r[k]; c = F.cl[I]; ra = F.ra[I] if sk == "kids" else W.N.con(F.ra[I]); p = np.clip(np.searchsorted(np.quantile(ra, np.linspace(0, 1, 21)[1:-1]), ra), 0, 19); g = c * 20 + p
        for key, y in (("S0", s[:, 0]), ("S1", s[:, 1]), ("S2", s[:, 2]), ("R0", r[:, 0]), ("R2", r[:, 2])): o[key][n] = np.stack([np.bincount(g, y[:, q], 120).reshape(6, 20) for q in range(W.NR)], 1)
    v = [np.array([f(F.cl[use] == i) for i in range(6)]) for f in (np.sum, lambda q: F.lm[use][q].mean(), lambda q: F.z[use][q].mean())]; np.savez(os.path.join(H, f"plg1_light_{name}.npz"), ED=W.ED, RM=W.RM, EF=W.EF, n=v[0], lm=v[1], z=v[2], **o); print(name, "lenses per class", v[0], v[0].sum(), "mean log star mass", v[1].round(3), "mean redshift", v[2].round(3), flush=True)
make("old", lone & old); make("new", lone & ~old); make("both", lone)
