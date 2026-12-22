#!/usr/bin/env python3
"""CLD05 step 5: end-to-end mock of the real sample with a planted level and trend. Every real cluster (its predicted mass, redshift quality, gas error, depth and completeness; never its
velocities) is replaced by a simulated halo of the planted mass (UniverseMachine, Bolshoi-Planck, one of three axes), the gas mass is given its catalogue error again, and the
estimator is run unchanged. Output: the level and trend it returns. What it returns for nothing planted is subtracted from the data.
    python3 -I cld05_e2e.py SCRATCHDIR LEVEL SLOPE NREAL SEED [nonoise] [cut=0.15] [rin=0.1] [rap=1] [kw=5] [set=eRASS1]     -> e2e/<tag>.json"""
import json, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cld05_lib as E, cld05_um as U
LIMS = np.arange(9.0, 11.01, 0.2)
class Cones:
    def __init__(s, sc): s.u, s.h = U.load(sc); s.T = {}; s.lm = np.log10(s.h["M"]); s.o = np.argsort(s.lm); s.sm = np.log10(s.u["sm"]); s.pos = s.u["pos"].astype(float); s.pos[:, :3] = np.mod(s.pos[:, :3], U.BOX)
    def tree(s, l, ax):
        if (l, ax) not in s.T: g = s.sm > LIMS[l]; a, b = [k for k in range(3) if k != ax]; p = s.pos[g]; s.T[(l, ax)] = (p[:, ax], p[:, 3 + ax], p[:, [a, b]], cKDTree(p[:, [a, b]], boxsize=U.BOX))
        return s.T[(l, ax)]
    def pick(s, lgM, rng, n=40): i = int(np.searchsorted(s.lm[s.o], lgM)); i = min(max(i, n // 2), len(s.o) - n // 2); return int(s.o[rng.integers(i - n // 2, i + n // 2)])
    def cone(s, k, l, ax, off, keep, ez, photo, rng, rin=0.1, rap=1.0, kw=E.KW):
        """off: lg(true halo mass / predicted mass)"""
        px, vx, P2, t = s.tree(l, ax); h = s.h; a, b = [q for q in range(3) if q != ax]; sp = float(E.sig_E08(h["M"][k] * 10 ** -off, U.HZ)); Rp = h["R"][k] * 10 ** (-off / 3) * rap; c = np.mod(h["pos"][k][[a, b]].astype(float), U.BOX); j = np.array(t.query_ball_point(c, 3 * Rp / U.PHYS), int); j = j[rng.random(len(j)) < keep]
        dd = U.wrap(P2[j] - c); r = np.hypot(dd[:, 0], dd[:, 1]) * U.PHYS / Rp; v = U.wrap(px[j] - h["pos"][k][ax]) * U.VPM + vx[j] - h["vel"][k][ax] - ez * rng.standard_normal(); return E.window(v, r, sp, ez, rin / rap, kw, photo, vlo=-11500.0, vhi=11500.0)
def sample(sc, cut=0.15, which="eRASS1"):
    """the real list: selection uses the catalogue, sky coverage and depth only"""
    import cld05_data as K; d = K.Data(sc, 0.2976016); p = d.p; cov = d.cover(); z = p["z"]
    if which == "eRASS1": w = (p["set"] == "eRASS1") & (z > 0.03) & (z < 0.25) & (p["pc"] < 0.5) & (p["elg"] < cut) & (cov["n"] >= 10)
    else: w = np.isin(p["set"], which.split("+")) & (z < 0.30) & (cov["n"] >= 10)
    s = np.where(w)[0]; s = s[~d.neighbours("canonical|0.672", s)[s]]
    if which != "eRASS1":          # one entry per cluster: X-COP first, then LoCuSS, then CCCP
        rk = {"X-COP": 0, "LoCuSS": 1, "CCCP": 2}; s = np.array(sorted(s, key=lambda i: rk[str(p["set"][i])])); k = []
        for i in s:
            if all(np.linalg.norm(d.X[i] - d.X[j]) > 0.003 for j in k): k.append(i)
        s = np.array(k)
    T = np.load(os.path.join(sc, "gal.npz")); m, lm, gz = T["mag"], T["lm"], T["z"]; zz = np.arange(0.03, 0.31, 0.02); L = {}
    for n, a, b in (("desi", 19.3, 19.5), ("sdss", 17.5, 17.77)): q = (m > a) & (m < b) & (lm > 7); L[n] = np.array([np.median(lm[q & (np.abs(gz - x) < 0.01)]) for x in zz])
    de = cov["f"][s] > 0.3; lim = np.where(de, np.interp(z[s], zz, L["desi"]), np.interp(z[s], zz, L["sdss"])); keep = np.where(de, np.clip(cov["f"][s], 0.3, 1), 0.9); return d, cov, s, lim, keep
if __name__ == "__main__":
    sc, LEV, B, NR, SEED = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); kv = dict(a.split("=") for a in sys.argv[6:] if "=" in a); nn = "nonoise" in sys.argv; T0 = time.time(); which = kv.get("set", "eRASS1")
    d, cov, s, lim, keep = sample(sc, float(kv.get("cut", 0.15)), which); p = d.p; mc = kv.get("cell", "canonical|0.672"); x = np.log10(p[mc][s, 0]); lM = np.log10(p[mc][s, 1]); kap = np.polyfit(x, lM, 1)[0]; ez = p["ez"][s] * E.CKMS / (1 + p["z"][s]); ph = d.photo[s]; e = p["elg"][s]; li = np.clip(np.round((lim - LIMS[0]) / 0.2).astype(int), 0, len(LIMS) - 1); C = Cones(sc); R = []; NN = []
    for r in range(NR):
        rng = np.random.default_rng(1000 * SEED + r); lt = lM + LEV + B * (x - 13.7) + 0.08 * rng.standard_normal(len(s)); dx = np.zeros(len(s)) if nn else e * rng.standard_normal(len(s)); it = []
        for i in range(len(s)): k = C.pick(lt[i], rng); it.append(C.cone(k, li[i], rng.integers(3), lt[i] - (lM[i] + kap * dx[i]), keep[i], min(ez[i], 3000), bool(ph[i]), rng, float(kv.get("rin", 0.1)), float(kv.get("rap", 1)), float(kv.get("kw", 5))))
        S = E.Set(it, float(kv.get("kw", 5))); xo = (x + dx)[S.i] - 13.7; f = E.fit(S, xo); R.append([f["lev"], f["b"], f["tau"], f["kap"]]); NN.append([0 if t is None else len(t[0]) for t in it])
        g = [];
        for a, b in ((-2, -.9), (-.9, -.6), (-.6, -.3), (-.3, 0), (0, 1)): q = np.where((xo > a) & (xo <= b))[0]; Z = E.Set.__new__(E.Set); Z.C = S.C[:, q]; Z.i = S.i[q]; g.append(E.fit(Z, np.zeros(len(q)), slope=False, kap=f["kap"], tau=f["tau"])["lev"] if len(q) > 5 else np.nan)
        R[-1] += g; R[-1] += list(E.route2(it, x + dx - 13.7))[:2]
        if time.time() - T0 > 100 and r + 1 < NR: break
    R = np.array(R); n = len(R); m, sd = np.nanmean(R, 0), np.nanstd(R, 0, ddof=1) if n > 1 else np.zeros(11); tag = f"L{LEV:+.2f}_b{B:+.2f}_s{SEED}" + "".join("_" + a.replace("=", "") for a in sys.argv[6:]); os.makedirs(os.path.join(HERE, "e2e"), exist_ok=True)
    json.dump(dict(planted=[LEV, B], n=n, clusters=len(s), R=R.tolist(), kappa=float(kap), medN=float(np.median(NN))), open(os.path.join(HERE, "e2e", tag.replace("|", "_").replace("+", "p") + ".json"), "w"))
    print(f"{tag}: {len(s)} clusters, {n} runs: level {m[0]:+.3f} +- {sd[0] / math.sqrt(n):.3f} (one run {sd[0]:.3f}), slope {m[1]:+.3f} +- {sd[1] / math.sqrt(n):.3f} (one run {sd[1]:.3f}), tau {m[2]:.3f}, kap {E.KAPS[int(round(m[3]))]:.2f}; bins {np.round(m[4:9], 3)}; second route {m[9]:+.3f} {m[10]:+.3f}; median N {np.median(NN):.0f}, slope of lg M200c on lg M_b {kap:.3f} [{time.time() - T0:.0f} s]")
