#!/usr/bin/env python3
"""LDR3 (post hoc) does a star-mass scale that drifts with redshift cause the trend with distance? Differences of three catalogues for the same red galaxies against redshift at equal star mass; central speed and size of companions' floor beside it. python3 -W ignore -B ldr3_drift.py -> ldr3_drift.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing"""
import ldr3_noise as N; from ldr3_noise import *
if __name__ == "__main__":
    P(__doc__.split("python3")[0]); X3 = os.path.join(X, "ldr3")
    with fits.open(os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")) as h: d = h[1].data; k = (d["Z_ASSIGNED_FLAG"] == 0) & (d["Z"] > .02) & (d["Z"] < .17) & (d["LOGMSTAR"] > 10.3) & (d["LOGMSTAR"] < 11.8) & (d["QUIESCENT"] == 1); T = {c: np.array(d[c][k]).astype(float) for c in ("RA", "DEC", "Z", "LOGMSTAR")}
    with fits.open(os.path.join(Y, "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz")) as h: w = h[1].data; m = w["MSTELLAR_MEDIAN"].astype(float); ok = m > 5; W = match(T, w["RA"], w["DEC"], w["Z"], np.where(ok, m, np.nan), 2.); SG = match(T, w["RA"], w["DEC"], w["Z"], np.where((w["VDISP_MEDIAN"] > 80) & (w["VDISP_MEDIAN"] < 420), np.log10(np.maximum(w["VDISP_MEDIAN"].astype(float), 1)), np.nan), 2.)
    q = list(csv.DictReader(open(os.path.join(Y, "gama_dr4_gkv", "gkv_stellarmass_g09.csv")))); f = lambda n: np.array([float(r[n] or "nan") for r in q]); m = f("logmstar"); G = match(T, f("RA"), f("DEC"), f("redshift"), np.where(m > 5, m, np.nan), 1.5, .004)
    def slope(y, ref, lab, u="dex"):
        g = np.isfinite(y) & np.isfinite(ref); x, z, y = ref[g] - 11, (T["Z"][g] - .1) / .05, y[g]; A = np.c_[np.ones(len(x)), x, x * x, z]; r = np.ones(len(x), bool)
        for _ in range(4): c = np.linalg.lstsq(A[r], y[r], rcond=None)[0]; e = y - A @ c; r = np.abs(e) < 3 * 1.4826 * np.median(np.abs(e[r]))
        rng = np.random.default_rng(2); I = np.flatnonzero(r); b = [np.linalg.lstsq(A[j], y[j], rcond=None)[0][3] for j in (rng.choice(I, len(I)) for _ in range(60))]; P(f"  {lab:46s} n {r.sum():6,}: {c[3]:+.3f} +- {np.std(b):.3f} {u} per 0.05 in redshift")
    D = T["LOGMSTAR"]; mean = lambda a, b: (a + b) / 2; P("catalogue differences at equal mean star mass:"); slope(D - W, mean(D, W), "DESI less Wisconsin"); slope(D - G, mean(D, G), "DESI less GAMA"); slope(W - G, mean(W, G), "Wisconsin less GAMA"); P("central speed at equal star mass (log):"); slope(SG, D, "SDSS central speed at equal DESI star mass"); slope(SG, W, "SDSS central speed at equal Wisconsin star mass")
    for nm in "AB":
        S = np.load(os.path.join(X3, nm + ".npz")); T["Z"] = S["z"].astype(float); lm = S["lm"].astype(float)
        if nm == "A": slope(np.where(S["ok"], S["S"], np.nan).astype(float), lm, "central speed of A's lonely hosts, equal star mass")
    P("the trend to explain: +0.33 +- 0.08 in ln(need / held) per 0.05, that is 0.14 dex of star mass if the mass scale alone did it"); open(os.path.join(H3, "ldr3_drift.out"), "w").write("\n".join(O) + "\n")
