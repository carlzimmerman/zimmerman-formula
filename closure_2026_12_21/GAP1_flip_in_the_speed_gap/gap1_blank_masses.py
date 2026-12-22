#!/usr/bin/env python3
"""GAP1 by-product, counts only, no shear: the record's isolated KiDS lenses (lr_lenses.npz, lr_esd_remeasure.py) were isolated against a neighbour pool that drops every galaxy with a blank MASS_MED. How many keep a neighbour that
breaks their own rule (star mass above a tenth of the lens's, within 3 Mpc on the sky and the same distance window) once blanks are filled from MASS_BEST? -> gap1_blank_masses.out. Changes no word."""
import os, sys, numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(os.path.dirname(HERE)); LR = os.path.join(R, "real_research", "data", "lensing_rar"); OUT = []
def P(s): print(s); OUT.append(s)
b = fits.open(os.path.join(LR, "KiDS_DR4_brightsample.fits"))[1].data; L = fits.open(os.path.join(LR, "KiDS_DR4_brightsample_LePhare.fits"))[1].data; f = lambda T, n: np.array(T[n], "f8"); C = 2.998e8 / (70 * 1e3 / 3.0857e22) / 3.0857e22
def DC(z): zz = np.linspace(0, np.max(z), 2048); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); return np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))] * C)
r, z, un, M, B, ra, de = f(b, "MAG_AUTO_CALIB"), f(b, "zphot_ANNz2"), np.array(b["masked"]) == 0, f(L, "MASS_MED") + .15, f(L, "MASS_BEST") + .15, f(b, "RAJ2000"), f(b, "DECJ2000")
base = (r < 20) & (z > .1) & (z < .5) & un; med = base & (M > 7); blank = base & ~(M > 7) & (B > 7); P(f"neighbour pool as used {med.sum():,}; galaxies left out for a blank MASS_MED {blank.sum():,} ({blank.sum() / (med.sum() + blank.sum()):.2f} of all)")
for a, c in ((10, 10.5), (10.5, 11), (11, 11.5), (11.5, 12)): q = base & (B >= a) & (B < c); P(f"  star mass {a} to {c}: {np.mean(blank[q]):.2f} left out")
both = med & (B > 7); P(f"where both masses exist MASS_BEST - MASS_MED: median {np.median((B - M)[both]):+.3f}, 16 to 84 per cent {np.percentile((B - M)[both], 16):+.3f} to {np.percentile((B - M)[both], 84):+.3f}")
ln = np.load(os.path.join(LR, "lr_lenses.npz")); u = lambda x, y: np.c_[np.cos(np.radians(y)) * np.cos(np.radians(x)), np.cos(np.radians(y)) * np.sin(np.radians(x)), np.sin(np.radians(y))]; X = u(ln["ra"], ln["dec"]); chi = ln["chi"]
def nearest(pool, mass, idx):                                    # smallest distance offset of a rule-breaking neighbour of each lens
    k = np.flatnonzero(pool); t = cKDTree(u(ra[k], de[k])); ck, mk = DC(z[k]), mass[k]; o = np.full(len(idx), np.inf)
    for a in range(0, len(idx), 20000):
        s = idx[a:a + 20000]
        for j, n in enumerate(t.query_ball_point(X[s], 3.0 / chi[s], workers=4)):
            n = np.asarray(n, int); i = s[j]; d = np.abs(ck[n] - chi[i]); n = n[(mk[n] > ln["logM"][i] - 1) & ~((d < 1e-6) & (np.sum((t.data[n] - X[i]) ** 2, 1) < 1e-16))] if len(n) else n
            if len(n): o[a + j] = np.abs(ck[n] - chi[i]).min()
    return o
sub = np.random.default_rng(3).permutation(len(chi))[:4000]; o = nearest(med, M, sub); W = min((3, 5, 10, 15, 20, 30, 50, 100), key=lambda w: abs(w - np.floor(o.min() + 1e-3)) + 1e3 * (w > o.min() + .02)); P(f"known answer: nearest counted neighbour of 4,000 lenses is never closer than {o.min():.2f} Mpc along the line of sight, so the record's window is {W} Mpc")
o = nearest(blank, B, np.arange(len(chi))); bad = o < W; P(f"isolated lenses with a missed neighbour that breaks their own rule: {bad.sum():,} of {len(chi):,} ({bad.mean():.2f})")
for a, c in ((8, 10.3), (10.3, 10.6), (10.6, 10.8), (10.8, 11)): q = (ln["logM"] >= a) & (ln["logM"] < c); P(f"  lens star mass {a} to {c}: {np.mean(bad[q]):.2f} of {q.sum():,}")
np.save(os.path.join(R, "_external_data", "gap1", "lr_lenses_missed_neighbour.npy"), bad); open(os.path.join(HERE, "gap1_blank_masses.out"), "w").write("\n".join(OUT) + "\nCounts only. Changes no word.\n")
