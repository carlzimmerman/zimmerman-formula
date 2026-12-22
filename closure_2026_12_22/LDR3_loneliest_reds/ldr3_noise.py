#!/usr/bin/env python3
"""LDR3 how noisy are the star masses? Three or more catalogues of the same red galaxies; the noise of each from the variances of all differences. No companion speed is read. python3 -W ignore -B ldr3_noise.py -> ldr3_noise.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing"""
import os, csv, itertools, numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
H3 = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(os.path.dirname(H3)); X = os.path.join(R, "_external_data"); Y = os.path.join(os.path.dirname(R), "_external_data"); O = []; P = lambda s="": (print(s), O.append(s))
def xyz(ra, de): a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(de, float)); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
def match(T, ra, de, z, m, sep=1.5, dz=.0015):
    d, i = cKDTree(xyz(ra, de)).query(xyz(T["RA"], T["DEC"]), distance_upper_bound=np.radians(sep / 3600)); ok = np.isfinite(d); o = np.full(len(ok), np.nan); j = i[ok]; g = np.abs(np.asarray(z)[j] - T["Z"][ok]) < dz; o[np.where(ok)[0][g]] = np.asarray(m, float)[j][g]; return o
if __name__ == "__main__":
    P(__doc__.split("python3")[0])
    with fits.open(os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")) as h: d = h[1].data; k = (d["Z_ASSIGNED_FLAG"] == 0) & (d["Z"] > .02) & (d["Z"] < .2) & (d["LOGMSTAR"] > 10.2) & (d["QUIESCENT"] == 1); T = {c: np.array(d[c][k]).astype(float if c != "TARGETID" else np.int64) for c in ("TARGETID", "RA", "DEC", "Z", "LOGMSTAR")}
    M = {"DESI group": T["LOGMSTAR"]}
    F = np.concatenate([np.load(os.path.join(X, "fjd1_fastspec", f))[["TARGETID", "LOGMSTAR"]] for f in ("bright400_v4.0.npy", "extra300_v4.0.npy")]); u, i = np.unique(F["TARGETID"], return_index=True); j = np.clip(np.searchsorted(u, T["TARGETID"]), 0, len(u) - 1); M["FastSpecFit"] = np.where(u[j] == T["TARGETID"], F["LOGMSTAR"][i][j], np.nan)
    with fits.open(os.path.join(Y, "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz")) as h: w = h[1].data; c = {x.upper(): x for x in w.columns.names}; m = w[c["MSTELLAR_MEDIAN"]] if "MSTELLAR_MEDIAN" in c else w[c["LOGMASS"]]; M["Wisconsin SDSS"] = match(T, w[c.get("RA", "PLUG_RA") if "RA" in c else c["PLUG_RA"]] if "RA" in c or "PLUG_RA" in c else w[c["PLUGRA"]], w[c["DEC"]] if "DEC" in c else w[c["PLUG_DEC"]], w[c["Z"]], np.where(m > 5, m, np.nan), 2.)
    q = list(csv.DictReader(open(os.path.join(Y, "gama_dr4_gkv", "gkv_stellarmass_g09.csv")))); f = lambda n: np.array([float(r[n] or "nan") for r in q]); m = f("logmstar"); M["GAMA GKV"] = match(T, f("RA"), f("DEC"), f("redshift"), np.where(m > 5, m, np.nan), 1.5, .004)
    for a in M: P(f"  {a:15s} {np.isfinite(M[a]).sum():7,} red galaxies in common with the DESI group catalogue (z 0.02 to 0.2)")
    rob = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
    def noise(names, lo, hi, est, seed=None):
        A = np.array([M[n] for n in names]); g = np.isfinite(A).all(0); A = A[:, g]; mm = np.median(A - np.median(A, 1)[:, None], 0) + np.median(A[0]); k = (mm > lo) & (mm < hi); A = A[:, k]; mm = mm[k]; A = np.array([a - np.polyval(np.polyfit(mm, a - mm, 1), mm) for a in A]); n = A.shape[1]
        if seed is not None: A = A[:, np.random.default_rng(seed).integers(0, n, n)]
        pr = list(itertools.combinations(range(len(names)), 2)); D = np.array([est(A[i] - A[j]) ** 2 for i, j in pr]); G = np.zeros((len(pr), len(names)))
        for r, (i, j) in enumerate(pr): G[r, i] = G[r, j] = 1
        v = np.linalg.lstsq(G, D, rcond=None)[0]; return np.sign(v) * np.abs(v) ** .5, D ** .5, n
    g = np.isfinite(M["FastSpecFit"]); P(f"  FastSpecFit less DESI group: scatter {rob((M['FastSpecFit'] - M['DESI group'])[g]):.4f} dex: the same star masses, so it is no third opinion and is left out")
    P("  noise of each, from the three differences; an error that all three share is not seen this way")
    for names in (("DESI group", "Wisconsin SDSS", "GAMA GKV"),):
        for lo, hi in ((10.4, 10.8), (10.8, 11.1), (11.1, 11.7), (10.4, 11.7)):
            v, D, n = noise(names, lo, hi, rob)
            if n < 60: P(f"  {' / '.join(names)} {lo}-{hi}: only {n}"); continue
            b = np.array([noise(names, lo, hi, rob, s)[0] for s in range(60)]).std(0); s, _, _ = noise(names, lo, hi, np.std); P(f"  {lo}-{hi} n {n:6,}  " + ", ".join(f"{a} {x:+.3f} +- {e:.3f} (plain rms {y:+.3f})" for a, x, e, y in zip(names, v, b, s)) + "   differences " + " ".join(f"{x:.3f}" for x in D))
    open(os.path.join(H3, "ldr3_noise.out"), "w").write("\n".join(O) + "\n")
