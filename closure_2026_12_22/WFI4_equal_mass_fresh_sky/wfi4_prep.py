#!/usr/bin/env python3
"""WFI4 step 1, places only: SDSS main-sample galaxies outside (fresh) and inside (old) the sky of the DESI group catalogue, red or blue, star mass on DESI's scale, all colours; area by cells; how far each star mass is seen. No difference of two redshifts is formed here.
Selection, red/blue call and mass scale are LDR2's (ldr2_prep.py, read only). python3 -I -W ignore -B wfi4_prep.py -> _external_data/wfi4/sky.npz (outside git), wfi4_prep.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(os.path.dirname(H)); X = os.path.join(R, "_external_data"); OUT = []
def P(s): print(s, flush=True); OUT.append(s)
U = lambda ra, de: np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]
A1 = {True: (-.157, .013, -.461), False: (-.122, -.104, -.487)}           # LDR1 amendment A1: DESI less Wisconsin
CAT = os.environ.get("WFI4_DESI", os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"))      # MSS1's repaired copy when set
def main():
    d = fits.open(os.path.join(R, "..", "_external_data", "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz"))[1].data; z = np.array(d["Z"], float); k = (z > .01) & (z < .20) & (np.array(d["SPECPRIMARY"]) == 1) & ((np.array(d["LEGACY_TARGET1"]).astype(np.int64) & (64 | 128 | 256)) != 0) & (np.array(d["MSTELLAR_MEDIAN"]) > 8)
    w = {n: np.array(d[n])[k].astype(float) for n in ("RA", "DEC", "Z", "MSTELLAR_MEDIAN", "CALPHA", "CALPHA_NORM", "WARNING")}; P(f"SDSS main-sample galaxies, redshift 0.01 to 0.20: {len(w['Z']):,}"); names = [n for n in d.names]; P("columns with magnitudes: " + ", ".join(n for n in names if "MAG" in n.upper() or "FLUX" in n.upper() or "PETRO" in n.upper())[:300])
    D = fits.open(CAT, memmap=True)[1].data; ra, de, zD, q, fl, lD = (np.array(D[n], float) for n in ("RA", "DEC", "Z", "QUIESCENT", "Z_ASSIGNED_FLAG", "LOGMSTAR")); T = cKDTree(U(ra, de)); u = U(w["RA"], w["DEC"]); e, i = T.query(u, workers=4); m = (e * 206265 < 1.5) & (np.abs(zD[i] - w["Z"]) < .002) & (fl[i] <= 0); near = np.array(T.query_ball_point(u, np.radians(.5), return_length=True, workers=4))
    B = np.c_[np.ones(len(w["Z"])), w["CALPHA"] / w["CALPHA_NORM"].reshape(len(w["Z"]), -1)]; fin = np.isfinite(B).all(1); g = m & (w["WARNING"] == 0) & fin; r = np.random.default_rng(1).permutation(np.flatnonzero(g & (w["MSTELLAR_MEDIAN"] > 10.)))
    a, b = r[::2], r[1::2]; qq = (q[i] == 1).astype(float); f = np.linalg.lstsq(B[a], qq[a], rcond=None)[0]; s = np.where(fin, np.nan_to_num(B) @ f, 1.); tt = np.linspace(.2, .8, 61); t = tt[np.argmax([np.mean((s[a] > x) == (qq[a] == 1)) for x in tt])]; red = s > t; P(f"red or blue taught on DESI's label: right for {np.mean(red[b] == (qq[b] == 1)):.3f}; of those called red {np.mean(qq[b][red[b]]):.3f} are, of those called blue {1 - np.mean(qq[b][~red[b]]):.3f} are")
    lw = w["MSTELLAR_MEDIAN"]; dl = lambda x, zz, c: A1[c][0] + A1[c][1] * (x - 11) + A1[c][2] * (zz - .1); lm = lw + np.where(red, dl(lw, w["Z"], True), dl(lw, w["Z"], False))
    for nm, c in (("red", red), ("blue", ~red)): h = m & c & (lm > 10.) & (w["Z"] < .14); x = (lm - lD[i])[h]; P(f"star mass less DESI's own, {nm}: median {np.median(x):+.3f}, half width of the middle 68 per cent {np.diff(np.percentile(x, [16, 84]))[0] / 2:.3f}")
    sky = np.where(near == 0, 1, np.where(near > 60, 2, 0)); P("galaxies: fresh {:,}, old {:,}, edge (not used) {:,}".format(*((sky == v).sum() for v in (1, 2, 0))))
    # area: equal-area cells (ra, sin dec); a cell counts by the share of its 9 parts that hold a galaxy, corrected for parts empty by chance; second way: random points with a galaxy within 0.25 degree
    for v, nm in ((1, "fresh"), (2, "old")):
        o = sky == v; ar = []
        for n in (1., .7, .5):
            c = np.floor(w["RA"][o] / n).astype(int) * 100000 + np.floor((np.sin(np.radians(w["DEC"][o])) + 1) * 57.2958 / n).astype(int); _, k_ = np.unique(c, return_counts=True); mu = np.percentile(k_, 60); full = k_ > .5 * mu; ar.append(k_.sum() / k_[full].mean() * n * n)
        P(f"{nm}: effective area, number over the mean density of cells more than half full: " + " / ".join(f"{x:.0f}" for x in ar) + " square degrees for cells of 1, 0.7, 0.5 degree")
        g = np.random.default_rng(3); M = 1500000; rr = np.degrees(g.random(M) * 2 * np.pi); dd = np.degrees(np.arcsin(g.uniform(-.35, 1, M))); To = cKDTree(u[o]); n1 = To.query(U(rr, dd), workers=4)[0]; P(f"{nm}: random points with a galaxy within 0.15 / 0.25 / 0.35 degree: " + " / ".join(f"{(n1 < np.radians(x)).mean() * 41253 * 1.35 / 2:.0f}" for x in (.15, .25, .35)) + " square degrees")
    np.savez(os.path.join(X, "wfi4", "sky.npz"), ra=w["RA"], dec=w["DEC"], z=w["Z"], lm=lm, lw=lw, red=red, sky=sky, warn=w["WARNING"])
    # how far a star mass is seen: number per volume above a mass, shell by shell, over that of the nearest shells
    zz = np.linspace(0, .4, 4001); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); DC = np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))] * 299792.458 / 70; V = lambda p, q_: np.interp(q_, zz, DC) ** 3 - np.interp(p, zz, DC) ** 3; ZB = np.arange(.02, .161, .01); P("number per volume (arbitrary units), both skies, by star mass in 0.1 dex and redshift in 0.01 from 0.02")
    for a_ in np.arange(9.4, 11.0, .1):
        n = np.array([((lm > a_) & (lm < a_ + .1) & (w["Z"] > x) & (w["Z"] < y) & (sky > 0)).sum() / V(x, y) for x, y in zip(ZB[:-1], ZB[1:])]) * 1e5; P(f"{a_:.1f} " + " ".join(f"{x:5.1f}" for x in n))
    open(os.path.join(H, "wfi4_prep.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": main()
