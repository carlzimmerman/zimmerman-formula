#!/usr/bin/env python3
"""NWT31R step 3b: what lies round isolated galaxies in the simulated universe. For each stellar mass bin: the lens's own halo masses, and the mass of all OTHER host halos
(above 1e10 Msun/h) seen in projection, mean density taken off; the same again for the light hosts alone (1e10 to 1e11 Msun/h), as a tracer of the matter the
simulation does not resolve into halos. Selections: all centrals; Li et al.'s rule (nobody above half the lens's stars within 1 Mpc and 1000 km/s);
the KiDS rule as the record applies it (nobody above a tenth within 3 Mpc across and 10 Mpc along the sight line, photometric distances off by 0.018(1+z); a mock lens gets the redshift of a real
isolated lens of its mass, and the pool ends where the real one thins out at that redshift).
nice -n 10 python3 -B mock_env.py AXIS (0, 1, 2)  -> cache/env_AXIS.npz.     Information only; adopts nothing."""
import os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ax = int(sys.argv[1]); t0 = time.time()
BOX = 250.; h = .678; a = .842842; z = 1 / a - 1; EZ = np.sqrt(.307 * (1 + z) ** 3 + .693); VH = 100 * EZ * a
H = np.load(os.path.join(HERE, "cache", "um_host.npz"))["H"]; H = H[H[:, 3] > 1e10]
g = np.load(os.path.join(HERE, "cache", "um_gal.npz"))["G"].astype(float); T = [i for i in range(3) if i != ax]
w = lambda q: np.mod(q.astype(float), BOX) * (1 - 1e-7)
gx = w(g[:, T]); gs = g[:, ax] + g[:, 3 + ax] / VH; lm = g[:, 6]; cen = g[:, 8] > 0; mh = g[:, 7]
rng = np.random.default_rng(100 + ax); sig = .018 * (1 + z) * 2997.9 / EZ; gp = gs + rng.normal(0, sig, len(gs))
def veto(cand, s, rp, ds, dm, floor):
    """True = kept: no other galaxy with lm > lm_i + dm (and above floor) inside the cylinder"""
    sc = rp / ds; L = BOX * sc; P = np.c_[gx, np.mod(s * sc, L) * (1 - 1e-7)]; ok = lm > np.min(floor); idx = np.where(ok)[0]
    tr = cKDTree(P[ok], boxsize=[BOX, BOX, L]); keep = np.ones(len(cand), bool)
    for i in range(0, len(cand), 10000):
        c = cand[i:i + 10000]; l = tr.query_ball_point(P[c], rp * np.sqrt(2)); n = np.array([len(q) for q in l])
        if n.sum() == 0: continue
        j = idx[np.concatenate([np.asarray(q, int) for q in l if len(q)])]; k = np.repeat(np.arange(len(c)), n); d = P[j] - P[c][k]
        d[:, :2] -= BOX * np.round(d[:, :2] / BOX); d[:, 2] -= L * np.round(d[:, 2] / L)
        fl = floor if np.isscalar(floor) else floor[i:i + 10000][k]
        bad = (j != c[k]) & (lm[j] > fl) & (d[:, 0] ** 2 + d[:, 1] ** 2 < rp * rp) & (abs(d[:, 2]) < rp) & (lm[j] > lm[c][k] + dm); keep[i + np.unique(k[bad])] = False
    return keep
EB = np.arange(9.4, 12.01, .2); NB = len(EB) - 1; cand = np.where(cen & (lm >= EB[0]) & (lm < EB[-1]))[0]
kli = veto(cand, gs, 1. * h / a, 1000 / VH, np.log10(.5), 0.); 
KL = np.load(os.path.join(HERE, "..", "..", "..", "real_research", "data", "lensing_rar", "lr_lenses.npz")); o = np.argsort(KL["logM"]); kz = KL["z"][o]; kl = KL["logM"][o]
j = np.clip(np.searchsorted(kl, lm[cand]) + rng.integers(-300, 300, len(cand)), 0, len(kl) - 1); zl = kz[j]; FL = np.interp(zl, [.125, .175, .225, .275, .325, .375, .425, .475], [9.02, 9.35, 9.68, 10.04, 10.3, 10.52, 10.59, 10.59])
kki = veto(cand, gp, 3. * h / a, 10. * h, -1., FL)
for x, y in zip(EB[:-1], EB[1:]): q = (lm[cand] >= x) & (lm[cand] < y); print(f"   lg M* {x:.1f}-{y:.1f}: n {q.sum()}, kept Li {kli[q].mean():.2f}, KiDS {kki[q].mean():.2f}")
print(f"axis {ax}: {len(cand)} centrals, kept Li {kli.mean():.3f} KiDS {kki.mean():.3f} [{time.time() - t0:.0f} s]", flush=True)
SEL = {"all": np.ones(len(cand), bool), "li": kli, "kids": kki}; RC = np.geomspace(.03, 7.5, 29); S = 25.; ns = int(BOX / S)
Hx = w(H[:, T]); Hs = (np.mod(H[:, ax], BOX) / S).astype(int) % ns; Hm = H[:, 3].astype(float) / h; LO = H[:, 3] < 1e11; ls = (np.mod(g[cand, ax], BOX) / S).astype(int) % ns
sb = Hm.sum() / BOX ** 3 * 3 * S; sbl = Hm[LO].sum() / BOX ** 3 * 3 * S                                              # Msun per (Mpc/h)^2 in the window
O = dict(EB=EB, RC=RC); use = {}
for s in SEL:
    for b in range(NB):
        q = np.where(SEL[s] & (lm[cand] >= EB[b]) & (lm[cand] < EB[b + 1]))[0]; O[f"n_{s}_{b}"] = len(q); O[f"mh_{s}_{b}"] = np.log10(mh[cand[q]] / h)
        use[s, b] = np.sort(rng.permutation(q)[:8000]); O[f"M2h_{s}_{b}"] = np.zeros((2, len(RC))); O[f"M2l_{s}_{b}"] = np.zeros((2, len(RC))); O[f"nh_{s}_{b}"] = np.zeros(2)
if sys.argv[2:3] == ["3d"]:                                                   # excess mass of the other halos inside spheres (for a rule that needs the mass inside r)
    P3 = w(H[:, :3]); L3 = w(g[:, :3]); TT = [(nm, cKDTree(P3[k_], boxsize=BOX), Hm[k_]) for nm, k_ in (("M3_", ~LO), ("M3l_", LO))]
    for (s, b), q in use.items():
        c = cand[q][:6000]
        for nm, tr, wm in TT:
            own = (mh[c] >= 1e11) if nm == "M3_" else (mh[c] < 1e11)
            if len(c): O[f"{nm}{s}_{b}"] = (cKDTree(L3[c], boxsize=BOX).count_neighbors(tr, RC, weights=(np.ones(len(c)), wm)) - (mh[c][own] / h).sum()) / len(c) - wm.sum() / BOX ** 3 * 4 * np.pi / 3 * RC ** 3
    np.savez(os.path.join(HERE, "cache", f"env3_{ax}.npz"), **{k: v for k, v in O.items() if k[:2] in ("M3", "RC", "EB")}); print(f"3d done [{time.time() - t0:.0f} s]"); sys.exit(0)
for k in range(ns):
    r = np.isin(Hs, [(k - 1) % ns, k, (k + 1) % ns]); TT = [(nm, cKDTree(Hx[r & k_], boxsize=BOX), Hm[r & k_]) for nm, k_ in (("M2h", ~LO), ("M2l", LO))]
    for (s, b), q in use.items():
        q = q[ls[q] == k]
        for hf in (0, 1):
            c = cand[q]; c = c[(gx[c, 0] < BOX / 2) == (hf == 0)]
            O[f"nh_{s}_{b}"][hf] += len(c)
            for nm, tr, wm in TT:
                own = (mh[c] >= 1e11) if nm == "M2h" else (mh[c] < 1e11)
                if len(c): O[f"{nm}_{s}_{b}"][hf] += cKDTree(gx[c], boxsize=BOX).count_neighbors(tr, RC, weights=(np.ones(len(c)), wm)) - (mh[c][own] / h).sum()
    print(f"  slab {k} [{time.time() - t0:.0f} s]", flush=True)
O["sb"] = sb - sbl; O["sbl"] = sbl; np.savez(os.path.join(HERE, "cache", f"env_{ax}.npz"), **O)
