#!/usr/bin/env python3
"""CLD05 step 3: the same estimator on a simulation, where the true M200c is known: UniverseMachine DR1 galaxies in Bolshoi-Planck, z 0.1865, seen along three axes with every
galaxy in the 250 Mpc/h box (so real interlopers). Gives (1) the galaxies' own 1D dispersion inside r200c over the Evrard relation (velocity bias of this simulation),
(2) what the estimator returns, (3) their ratio: the aperture / interloper / estimator factor used on the data.
    python3 -I cld05_um.py SCRATCHDIR lgMstar_limit[,..] [share of galaxies kept]   (needs um.npz there)   -> cld05_um_<limit>[_<kept>].json, .out"""
import json, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cld05_lib as E
HU, OM, A = 0.678, 0.307, 0.842842; ZM = 1 / A - 1; EZ = math.sqrt(OM * (1 + ZM) ** 3 + 1 - OM); HZ = HU * EZ; VPM = 100 * EZ * A; BOX = 250.0; PHYS = A / HU          # km/s per comoving Mpc/h; Mpc per comoving Mpc/h
RHOC = 2.77536627e11 * HU ** 2 * EZ ** 2          # M_sun / Mpc^3
def load(sc):
    u = np.load(os.path.join(sc, "um.npz")); c = (u["upid"] == -1) & (u["m"] / HU > 1.5e13); mv = u["m"][c] / HU; rv = u["r"][c] / 1e3 * PHYS; vm = u["v"][c]; vv = np.sqrt(4.30091e-9 * mv / rv)
    cg = np.logspace(0.3, 1.6, 200); q = np.sqrt(0.2162 * cg / (np.log(1 + cg) - cg / (1 + cg))); cv = np.interp(np.clip(vm / vv, q[0], q[-1]), q, cg); f = lambda y: np.log(1 + y) - y / (1 + y); rs = rv / cv; r = rv * 0.8
    for _ in range(60): r = (3 * mv * f(r / rs) / f(cv) / (800 * math.pi * RHOC)) ** (1 / 3)
    return u, dict(id=u["id"][c], pos=u["pos"][c][:, :3], vel=u["pos"][c][:, 3:], M=mv * f(r / rs) / f(cv), R=r, c=r / rs)
def wrap(d): return d - BOX * np.round(d / BOX)
def sphere(u, h, lim):
    """1D dispersion of all galaxies above 10^lim inside the sphere r200c, about their mean, over sig_E08"""
    g = u["sm"] > 10 ** lim; p = np.mod(u["pos"][g][:, :3].astype(float), BOX); v = u["pos"][g][:, 3:]; ids = u["id"][g]; t = cKDTree(p, boxsize=BOX); o = np.full((len(h["M"]), 2), np.nan)
    for i, j in enumerate(t.query_ball_point(np.mod(h["pos"].astype(float), BOX), h["R"] / PHYS)):
        j = np.array(j, int); j = j[ids[j] != h["id"][i]]          # satellites only: the central galaxy sits at rest
        if len(j) >= 2: w = v[j]; o[i] = ((w - w.mean(0)) ** 2).sum() / 3 / E.sig_E08(h["M"][i], HZ) ** 2, len(j) - 1
    return o                                                              # variance sum over the Evrard variance, degrees of freedom
def cones(u, h, lim, sel, ax, off=0.0, rap=1.0, rin=0.1, keep=1.0, seed=1, red=False, kw=E.KW, ezv=240.0, photo=False):
    """per halo of sel: (velocities in the window, predicted sigma, centre error, expected background in the window). off: planted lg(true / predicted) mass; ezv: redshift error of the 'catalogue'"""
    g = (u["sm"] > 10 ** lim) & ((u["sfr"] / u["sm"] < 1e-11) if red else True); rng = np.random.default_rng(seed); p = u["pos"][g].astype(float); p[:, :3] = np.mod(p[:, :3], BOX); a, b = [k for k in range(3) if k != ax]; t = cKDTree(p[:, [a, b]], boxsize=BOX); o = []; off = np.broadcast_to(off, len(sel)); keep = np.broadcast_to(keep, len(sel)); ezv = np.broadcast_to(ezv, len(sel))
    for n, i in enumerate(sel):
        Mp = h["M"][i] * 10 ** -off[n]; Rp = h["R"][i] * 10 ** (-off[n] / 3) * rap; sp = float(E.sig_E08(Mp, HZ)); j = np.array(t.query_ball_point(np.mod(h["pos"][i][[a, b]].astype(float), BOX), 3 * Rp / PHYS), int)
        if keep[n] < 1: j = j[rng.random(len(j)) < keep[n]]
        dd = wrap(p[j][:, [a, b]] - h["pos"][i][[a, b]]); rr = np.hypot(dd[:, 0], dd[:, 1]) * PHYS / Rp; v = wrap(p[j, ax] - h["pos"][i][ax]) * VPM + p[j, 3 + ax] - h["vel"][i][ax] - ezv[n] * rng.standard_normal(); o.append(E.window(v, rr, sp, ezv[n], rin / rap, kw, photo, vlo=-11500.0, vhi=11500.0))
    return o
if __name__ == "__main__":
    LIMS = [float(x) for x in sys.argv[2].split(",")]; KEEP = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0; TAG = "_".join(sys.argv[2:]).replace(",", "_"); T0 = time.time(); u, h = load(sys.argv[1]); LOG = []; OUT = {}
    def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
    lm = np.log10(h["M"]); rng = np.random.default_rng(3); P(f"hosts {len(lm)}; above 1e14 {int((lm > 14).sum())}, above 4e14 {int((lm > 14.6).sum())}; median c200c above 1e14 {np.median(h['c'][lm > 14]):.2f}; share of galaxies kept {KEEP}")
    BN = ((13.3, 13.5, 170), (13.7, 13.9, 170), (14.0, 14.2, 170), (14.2, 14.5, 170), (14.5, 15.2, 60))
    for lim in LIMS:
        s = sphere(u, h, lim)
        for a, b, n in BN:
            q = np.where((lm > a) & (lm < b))[0]; q = q if len(q) <= n else rng.choice(q, n, False); w = s[q]; w = w[np.isfinite(w[:, 0])]; bv = math.sqrt(w[:, 0].sum() / w[:, 1].sum()); eb = bv / math.sqrt(2 * 3 * w[:, 1].sum())
            it = sum([cones(u, h, lim, q, ax, seed=ax, keep=KEEP) for ax in range(3)], []); S = E.Set(it); hid = np.tile(q, 3)[S.i]; f, bs = E.boot(S, np.zeros(len(S.i)), n=40, grp=hid, slope=False)
            sr = 10 ** (E.ALPHA * f["lev"]); es = sr * E.ALPHA * 2.3026 * float(np.std(bs[:, 0])); OUT[f"{lim}|{a}"] = dict(lgM=float(np.mean(lm[q])), n=len(q), bv=bv, est=sr, est_e=es, tau=f["tau"], A=sr / bv, nmed=float(np.median(S.n)))
            P(f"M* > 10^{lim}, lg M200c {np.mean(lm[q]):.2f} ({len(q)} halos x 3, median {np.median(S.n):.0f} galaxies): satellites' own dispersion / Evrard {bv:.3f} +- {eb:.3f}; estimator / Evrard {sr:.3f} +- {es:.3f}, scatter {f['tau']:.3f}, background factor {E.KAPS[f['kap']]:.2f}; A = {sr / bv:.3f}  [{time.time() - T0:.0f} s]")
    json.dump(OUT, open(os.path.join(HERE, f"cld05_um_{TAG}.json"), "w"), indent=1); open(os.path.join(HERE, f"cld05_um_{TAG}.out"), "w").write("\n".join(LOG) + "\n")
