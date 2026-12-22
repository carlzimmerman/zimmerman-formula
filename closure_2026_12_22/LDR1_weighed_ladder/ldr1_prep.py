#!/usr/bin/env python3
"""LDR1 step 1 (FROZEN_CRITERIA.md, d5b80bedbf; AMENDMENT_A1.md): hosts of log star mass 10.3 to 11.8, their pairs, central speeds, star-mass scale. Prints counts only; no companion speed, no weighed mass. python3 -W ignore -B ldr1_prep.py pairs | shift | hosts -> _external_data/ldr1/ (outside git), ldr1_prep.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); X1 = os.path.join(REPO, "_external_data", "ldr1"); os.makedirs(X1, exist_ok=True); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "KND1_what_kind"))
from knd1_prep import *; HERE = os.path.dirname(os.path.abspath(__file__)); BINS = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8]); OUT = []
def P(s): print(s, flush=True); OUT.append(s)
if __name__ == "__main__":
    what = sys.argv[1]; c = rc.catalogue() if what != "hosts" else rc.load()
    if what in ("pairs", "shift"):
        p = rc.pairs(c, 0. if what == "pairs" else 6000., 10.3, 12.0); k = p["R"] < 1000; [p.__setitem__(n, p[n][k].astype(np.float32 if n not in "ij" else np.int64)) for n in ("i", "j", "R", "dv", "dm", "dl")]; np.savez(os.path.join(X1, what + ".npz"), **p); P(f"{what}: hosts {len(p['h']):,}, pairs {len(p['i']):,}"); sys.exit()
    w = wisc(); T = cKDTree(U(w["RA"], w["DEC"])); lv = np.log10(w["VDISP_MEDIAN"]); D = fits.open(os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ra, de = np.array(D["RA"], float), np.array(D["DEC"], float); z, lm, q = c["z"], c["lm"], c["q"] == 1
    def match(r, d, zz): e, i = T.query(U(r, d)); return i, (e * 206265 < 1.5) & (np.abs(w["Z"][i] - zz) < .002)
    fl = np.array(D["Z_ASSIGNED_FLAG"]).astype(int); u = np.flatnonzero((z > .02) & (z < .16) & (lm > 9.) & c["meas"]); i, m = match(ra[u], de[u], z[u]); i, u = i[m], u[m]; lw = w["MSTELLAR_MEDIAN"][i]; raw = lm; lm = lm.copy(); t = (fl == -1); dz = lambda x, y: np.c_[np.ones(len(x)), x - 11., y - .1]
    for nm, c_ in (("red", True), ("blue", False)):                 # amendment A1: flag -1 galaxies carry Wisconsin's masses; put them on DESI's scale
        k = (fl[u] == 0) & (q[u] == c_) & (lm[u] > 10) & (lw > 9); A, y = dz(lw[k], z[u[k]]), raw[u[k]] - lw[k]; ok = np.ones(len(y), bool)
        for _ in range(5): f = np.linalg.lstsq(A[ok], y[ok], rcond=None)[0]; e = y - A @ f; ok = np.abs(e) < 4 * e[ok].std()
        a = t & (q == c_); lm[a] += dz(raw[a], z[a]) @ f; P(f"A1 {nm}: DESI less Wisconsin = {f[0]:+.3f} {f[1]:+.3f} (log M - 11) {f[2]:+.3f} (z - 0.1), scatter {e[ok].std():.3f}, from {ok.sum():,}; {a.sum():,} galaxies moved, median {np.median((lm - raw)[a]):+.3f}")
    J = fits.open(os.path.join(X, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); j = J[1].data; jr, jd, jz, sg = (np.array(j[n], float) for n in ("obj_ra", "obj_dec", "z", "Sigma_Re")); e, i2 = cKDTree(U(ra, de)).query(U(jr, jd)); md = (e * 206265 < 2) & (np.abs(z[i2] - jz) < .002) & (np.array(j["Qual"]) >= 1) & (sg > 30); i1, mw = match(jr, jd, jz)
    g = np.flatnonzero(md & (lm[i2] >= 10.2) & (lm[i2] < 11.9)); mr = q[i2[g]]; ml = lm[i2[g]]; mS = np.log10(sg[g]); mlw = np.where(mw, w["MSTELLAR_MEDIAN"][i1], np.nan)[g]; mlv = np.where(mw, lv[i1], np.nan)[g]
    h = np.load(os.path.join(X1, "pairs.npz"))["h"]; i, m = match(ra[h], de[h], z[h]); nan = lambda x: np.where(m, x, np.nan); C = {}; rng = np.random.default_rng(1); des = lambda a, b: np.c_[np.ones(len(a)), a - 2.25, b - 11.1, (b - 11.1) ** 2]
    for nm, c_ in (("red", True), ("blue", False)):
        k = (mr == c_) & np.isfinite(mlv); A, y = des(mlv[k], ml[k]), mS[k]; f = np.linalg.lstsq(A, y, rcond=None)[0]; r = y - A @ f; ok = np.abs(r) < 4 * r.std(); f = np.linalg.lstsq(A[ok], y[ok], rcond=None)[0]; C[nm] = f; P(f"central speed to Sigma_Re, {nm}: n {ok.sum()} of {k.sum()}, scatter {(y[ok] - A[ok] @ f).std():.3f} dex, coefficients {np.round(f, 3).tolist()}")
    S = np.where(q[h], des(lv[i], lm[h]) @ C["red"], des(lv[i], lm[h]) @ C["blue"]); P("KA4 star-mass scale, median DESI less Wisconsin, dex"); off = np.zeros((2, 6))
    for a, (nm, c_) in enumerate((("red", True), ("blue", False))):
        for b in range(6):
            u = (mr == c_) & (ml >= BINS[b]) & (ml < BINS[b + 1]) & np.isfinite(mlw); v = m & (q[h] == c_) & (lm[h] >= BINS[b]) & (lm[h] < BINS[b + 1]); x, y = np.median((ml - mlw)[u]) if u.sum() > 4 else np.nan, np.median(lm[h[v]] - w["MSTELLAR_MEDIAN"][i[v]]); off[a, b] = y - x; P(f"  {nm} {BINS[b]:.1f}-{BINS[b + 1]:.1f}: MaNGA galaxies {u.sum():3d} {x:+.3f}, hosts {v.sum():6,d} {y:+.3f}, hosts less MaNGA {y - x:+.3f}: {'PASS' if abs(y - x) < .10 else 'FAIL' if c_ else 'over 0.10 (blue, no word)'}")
    np.savez(os.path.join(X1, "hosts.npz"), lmD=lm, f0=fl[h] == 0, mf0=fl[i2[g]] == 0, S=nan(S), lv=nan(lv[i]), lmw=nan(w["MSTELLAR_MEDIAN"][i]), off=off, mi=g, mred=mr, mlm=ml, mlw=mlw, mS=mS); open(os.path.join(HERE, "ldr1_prep.out"), "w").write("\n".join(OUT) + "\n")
