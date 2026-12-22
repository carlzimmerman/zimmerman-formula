#!/usr/bin/env python3
"""XCS1 (FROZEN_CRITERIA.md): X-ray light against central speed at equal starlight. python3 -W ignore -B xcs1.py checks | real -> xcs1_<mode>.out, .json. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys, json; import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree; from scipy.optimize import minimize; from scipy.stats import norm
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "..", "_external_data"); LINE = np.log10(4) / np.log10(216 / 150); WIDE = 1.2; O = []     # WIDE: DEPARTURES D1
def P(s): print(s, flush=True); O.append(s)
U = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
def data():
    r = [l.rstrip("\n").split("\t") for l in open(os.path.join(EXT, "osullivan2001_lx", "osullivan2001_table3.tsv")) if l.strip() and not l.startswith("#")][3:]; r = [x for x in r if len(x) >= 13 and x[11].strip() and x[6].strip() and x[3].strip()]; f = lambda k: np.array([float(x[k]) if x[k].strip() else np.nan for x in r]); d = dict(name=np.array([x[1].strip() for x in r]), D=f(2), LB=f(3), LX=f(6), lim=np.array([x[5].strip() == "<" for x in r]), T=f(8), ra=f(11), de=f(12)); _, u = np.unique(np.round(np.c_[d["ra"], d["de"]], 3), axis=0, return_index=True); d = {k: v[np.sort(u)] for k, v in d.items()}
    w = fits.open(os.path.join(EXT, "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz"))[1].data; z = np.array(w["Z"], float); k = (z < .08) & (np.array(w["WARNING"]) == 0) & (np.array(w["VDISP_MEDIAN"]) > 0); e, i = cKDTree(U(np.array(w["RA"], float)[k], np.array(w["DEC"], float)[k])).query(U(d["ra"], d["de"])); a = (e * 206265 < 5) & (np.abs(299792.458 * z[k][i] / 70 - d["D"]) < .35 * d["D"] + 5); v = np.where(a, np.array(w["VDISP_MEDIAN"], float)[k][i], np.nan)
    j = fits.open(os.path.join(REPO, "_external_data", "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits"))[1].data; e, i = cKDTree(U(np.array(j["obj_ra"], float), np.array(j["obj_dec"], float))).query(U(d["ra"], d["de"])); s = np.array(j["Sigma_Re"], float)[i]; b = (e * 206265 < 8) & (s > 30); d["v"] = np.where(a, v, np.where(b, s, np.nan)); d["sdss"] = a; return d
def fit(X, y, lim):
    """censored Gaussian regression, returns coefficients and scatter"""
    det = ~lim; b0 = np.linalg.lstsq(X[det], y[det], rcond=None)[0]; s0 = max(np.std(y[det] - X[det] @ b0), .1)
    def nll(p): s = np.exp(np.clip(p[-1], -4, 2)); t = (y - X @ p[:-1]) / s; return -(norm.logpdf(t[det]) - np.log(s)).sum() - norm.logcdf(t[lim]).sum()
    o = minimize(nll, np.r_[b0, np.log(s0)], method="BFGS"); return np.r_[o.x[:-1], np.exp(o.x[-1])]
def design(LB, v=None, extra=None): return np.c_[tuple([np.ones(len(LB)), LB - 10.5] + ([np.log10(v) - 2.3] if v is not None else []) + ([extra] if extra is not None else []))]
def run(X, y, lim, nb, rng):
    """c (column 2), its 1 sigma error from draws, and the draws' 2.5 to 97.5 range"""
    c = fit(X, y, lim); B = []
    while len(B) < nb:
        i = rng.integers(0, len(y), len(y))
        if (~lim[i]).sum() > X.shape[1] + 2: B.append(fit(X[i], y[i], lim[i])[2])
    q = np.percentile(B, [2.5, 16, 84, 97.5]); return c, WIDE * float((q[2] - q[1]) / 2), (float(q[0]), float(q[3]))
def word(c, e): a, b = c - 2 * e > 0, c + 2 * e > LINE; return "CLIMBS AS NEEDED" if a and b else "CLIMBS TOO LITTLE" if a else "CANNOT TELL" if b else "DOES NOT CLIMB"
if __name__ == "__main__":
    mode = sys.argv[1]; d = data(); rng = np.random.default_rng(1); g = np.isfinite(d["v"]); LB, v, y, lim = d["LB"][g], d["v"][g], d["LX"][g], d["lim"][g]; X = design(LB, v); R = {}; P(f"XCS1 {mode}. Galaxies with both numbers {g.sum()}, X-ray detections {(~lim).sum()}, upper limits {lim.sum()}; line c = {LINE:.2f}. kappa = 1/2, 5.41 and L* FITTED")
    if mode == "checks":
        ok = True; P(f"log L_B {LB.min():.2f} to {LB.max():.2f}, scatter of log v {np.log10(v).std():.2f}, correlation of log v with log L_B {np.corrcoef(LB, np.log10(v))[0, 1]:.2f}"); b = design(d["LB"]); w = fit(b, d["LX"], d["lim"]); k2 = abs(w[1] - 2.2) < .4; P(f"KA2 whole table ({len(b)} galaxies): steepness with starlight {w[1]:.2f}, scatter {w[-1]:.2f}: {'PASS' if k2 else 'FAIL'}")
        for c in (0., LINE, 6.6):
            C, E, W = [], [], []
            for m in range(100):
                t = 40.4 + 2.0 * X[:, 1] + c * X[:, 2] + rng.normal(0, .5, len(y)); floor = np.where(lim, y, np.minimum(y, t)); l = t < floor; r = run(X, np.where(l, floor, t), l, 40, rng) if (~l).sum() > 6 else None
                if r is not None: C.append(r[0][2]); E.append(r[1]); W.append(word(r[0][2], r[1]))
            C, E = np.array(C), np.array(E); cv = np.mean(np.abs(C - c) < E); a = abs(C.mean() - c) < .5 and .55 <= cv <= .8; ok &= a; s = {x: round(W.count(x) / len(W), 2) for x in set(W)}; R[f"twin {c:.1f}"] = s; P(f"KA1 planted c {c:.1f}: back {C.mean():.2f}, scatter {C.std():.2f}, error {E.mean():.2f}, covers {cv:.2f}: {'PASS' if a else 'FAIL'}; words {s}")
        th = np.searchsorted(np.percentile(LB, [100 / 3, 200 / 3]), LB); c = []
        for m in range(200):
            q = np.arange(len(y))
            for t in range(3): k = np.flatnonzero(th == t); q[k] = rng.permutation(k)
            c.append(fit(design(LB, v[q]), y, lim)[2])
        lv = np.log10(v); pf = np.polyfit(LB, lv, 1); rs = lv - np.polyval(pf, LB); c3 = [fit(design(LB, 10 ** (np.polyval(pf, LB) + rng.permutation(rs))), y, lim)[2] for _ in range(200)]; m0, s0 = np.mean(c), np.std(c) / 200 ** .5; m3, s3 = np.mean(c3), np.std(c3) / 200 ** .5; P(f"KA3 as worded, v shuffled inside thirds of starlight: mean c {m0:+.3f} +- {s0:.3f}: {'PASS' if abs(m0) < 3 * s0 else 'FAIL'} (check at fault, DEPARTURES D2)")
        k3 = abs(m3) < 3 * s3; P(f"KA3 corrected, only the part of v beyond its trend with starlight shuffled: mean c {m3:+.3f} +- {s3:.3f} (one shuffle scatters by {np.std(c3):.2f}): {'PASS' if k3 else 'FAIL'}"); weak = R["twin 6.6"].get("CLIMBS AS NEEDED", 0) < .7; P(f"test {'WEAK' if weak else 'strong enough'}"); R.update(KA1=bool(ok), KA2=bool(k2), KA3=bool(k3), weak=bool(weak))
    if mode == "real":
        c, e, q = run(X, y, lim, 1000, rng); w = word(c[2], e); P(f"c = {c[2]:.2f} +- {e:.2f} (95 per cent of draws {q[0]:.2f} to {q[1]:.2f}); with starlight b = {c[1]:.2f}; scatter {c[3]:.2f} dex -> WORD: {w}"); R = dict(word=w, c=float(c[2]), e=e, b=float(c[1]), n=int(g.sum())); fr = []; Z = d["D"][g]; T = d["T"][g]; sd = d["sdss"][g]; al = np.ones(len(y), bool); gas = 10 ** y - 10 ** (29.5 + LB); lg = lim | (gas < .1 * 10 ** y); yg = np.where(lim, y, np.log10(np.maximum(gas, .1 * 10 ** y))); lo = [abs(fit(X[np.arange(len(y)) != k], y[np.arange(len(y)) != k], lim[np.arange(len(y)) != k])[2] - c[2]) for k in range(len(y))]; k0 = int(np.argmax(lo))
        for nm, s, Xr, yr, lr in (("detections only", ~lim, X, y, lim), ("ordinary X-ray stars taken off", al, X, yg, lg), ("a term in log distance", al, design(LB, v, np.log10(Z) - 1.5), y, lim), ("log L_X above 42.5 left out", y < 42.5, X, y, lim), ("type -3 and earlier", T <= -3, X, y, lim), ("log L_B above 10.0", LB > 10., X, y, lim), ("SDSS speeds only", sd, X, y, lim), (f"without {d['name'][g][k0]}, which moves c most", np.arange(len(y)) != k0, X, y, lim)): a, b, _ = run(Xr[s], yr[s], lr[s], 300, rng); x = word(a[2], b); fr += [nm] if x != w else []; R.setdefault("rows", {})[nm] = [float(a[2]), b, x]; P(f"    {nm}: n {s.sum()} ({(~lr[s]).sum()} detected), c {a[2]:.2f} +- {b:.2f} -> {x}")
        R["fragile"] = fr; P(f"FRAGILE: {fr or 'no'}")
    json.dump(R, open(os.path.join(HERE, f"xcs1_{mode}.json"), "w"), indent=1); open(os.path.join(HERE, f"xcs1_{mode}.out"), "w").write("\n".join(O) + "\n")
