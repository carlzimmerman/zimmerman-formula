#!/usr/bin/env python3
"""MSS1 step 1 (FROZEN_CRITERIA.md): a copy of the data tree in which only LOGMSTAR differs, with checks MA1, MA2. python3 -W ignore -B mss1_build.py tree | ma1 | pairs -> _external_data/mss1/shadow (outside git), mss1_build_<mode>.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys, glob, shutil, subprocess; sys.dont_write_bytecode = True
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); X = os.path.join(REPO, "_external_data"); SH = os.path.join(X, "mss1", "shadow"); SR = os.path.join(SH, "repo"); SX = os.path.join(SR, "_external_data"); C22 = "closure_2026_12_22"; LANES = ("RBS1_red_blue_satellite_speeds", "LVM1_light_and_motion", "KND1_what_kind"); DG = "desi_dr1_bgs_groups_v1.0"; FN = "bgs-groups-dr1-v1.0.fits"; O = []
def P(s): print(s, flush=True); O.append(s)
U = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
clone = lambda a, b: subprocess.run(["cp", "-c", a, b], check=True)
def shift():
    """(new LOGMSTAR, flag -1 rows) and check MA2"""
    D = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; ra, de, z, lm = (np.array(D[k], float) for k in ("RA", "DEC", "Z", "LOGMSTAR")); q = np.array(D["QUIESCENT"]).astype(bool); fl = np.array(D["Z_ASSIGNED_FLAG"]); w = fits.open(os.path.join(REPO, "..", "_external_data", "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz"))[1].data; wm, wz = np.array(w["MSTELLAR_MEDIAN"], float), np.array(w["Z"], float); k = (wm > 10) & (wz > .005) & (wz < .27); wm, wz = wm[k], wz[k]
    s = np.flatnonzero(((fl == 0) | (fl == -1)) & (z > .02) & (z < .25) & (lm > 9.5)); e, i = cKDTree(U(np.array(w["RA"], float)[k], np.array(w["DEC"], float)[k])).query(U(ra[s], de[s])); m = (e * 206265 < 1.5) & (np.abs(wz[i] - z[s]) < .002); s, i = s[m], i[m]; new = lm.copy(); ok = True
    for nm, c in (("red", True), ("blue", False)):
        g = (fl[s] == 0) & (q[s] == c); A = np.c_[np.ones(g.sum()), wm[i[g]] - 11, z[s[g]] - .1, (wm[i[g]] - 11) ** 2]; y = lm[s[g]] - wm[i[g]]; u = np.ones(len(y), bool)
        for _ in range(10): B = np.linalg.lstsq(A[u], y[u], rcond=None)[0]; r = y - A @ B; sd = 1.4826 * np.median(np.abs(r[u] - np.median(r[u]))); u = np.abs(r) < 4 * sd
        f = (fl == -1) & (q == c); new[f] = lm[f] + B[0] + B[1] * (lm[f] - 11) + B[2] * (np.clip(z[f], .02, .25) - .1) + B[3] * (np.clip(lm[f], 10, 12) - 11) ** 2; P(f"{nm}: flag 0 galaxies with both numbers {g.sum():,}; DESI less Wisconsin = {B[0]:+.3f} {B[1]:+.3f} (log M - 11) {B[2]:+.3f} (z - 0.1) {B[3]:+.3f} (log M - 11)^2, scatter {sd:.3f}; flag -1 galaxies moved {f.sum():,}")
        for lo in (10.7, 10.9, 11.1):
            v = [np.median((new[s] - wm[i])[(fl[s] == t) & (q[s] == c) & (wm[i] >= lo) & (wm[i] < lo + .2)]) for t in (-1, 0)]; g2 = abs(v[0] - v[1]) < .02; ok &= g2; P(f"  MA2 {nm} {lo} to {lo + .2:.1f}: new less Wisconsin flag -1 {v[0]:+.3f}, flag 0 {v[1]:+.3f}: {'PASS' if g2 else 'FAIL'}")
    P(f"MA2 {'PASS' if ok else 'FAIL'}"); return new
def tree():
    new = shift()
    if not os.path.exists(SH): plant_tree()
    t = os.path.join(SX, DG, FN)
    with fits.open(t, mode="update", memmap=True) as h: h[1].data["LOGMSTAR"][:] = new; h.flush()
    b = np.array(fits.open(t, memmap=True)[1].data["LOGMSTAR"], float); P(f"copy written: LOGMSTAR differs in {(np.abs(b - np.array(fits.open(os.path.join(X, DG, FN), memmap=True)[1].data['LOGMSTAR'], float)) > 1e-6).sum():,} rows, largest departure from the wanted value {np.abs(b - new).max():.1e}")
def plant_tree():
    os.makedirs(os.path.join(SR, C22)); os.symlink(os.path.join(os.path.dirname(REPO), "_external_data"), os.path.join(SH, "_external_data")); os.makedirs(SX)
    for n in os.listdir(REPO):
        if n not in (".git", C22, "_external_data"): os.symlink(os.path.join(REPO, n), os.path.join(SR, n))
    for n in os.listdir(X):
        if n not in ("mss1", "rbs1", "lvm1", "knd1", "fsk1", DG): os.symlink(os.path.join(X, n), os.path.join(SX, n))
    for n in ("rbs1", "lvm1", "knd1", "knd1/real", "fsk1", DG): os.makedirs(os.path.join(SX, n))
    for f in glob.glob(os.path.join(X, "fsk1", "*")):
        if os.path.isfile(f): clone(f, os.path.join(SX, "fsk1", os.path.basename(f)))
    for n in os.listdir(os.path.join(REPO, C22)):
        a, b = os.path.join(REPO, C22, n), os.path.join(SR, C22, n)
        if n in LANES:
            os.makedirs(b)
            for f in glob.glob(os.path.join(a, "*.py")) + glob.glob(os.path.join(a, "*checks.json")) + glob.glob(os.path.join(a, "*shape.json")): shutil.copy(f, b)
        elif not n.startswith("MSS1"): os.symlink(a, b)
    t = os.path.join(SX, DG, FN); clone(os.path.join(X, DG, FN), t); os.chmod(t, 0o644)
def lib(root): sys.path.insert(0, os.path.join(root, C22, LANES[0])); import rbs1_lib as r; assert r.HERE.startswith(root + os.sep + C22); return r
def ma1():
    r = lib(REPO); c = r.catalogue(); p = r.pairs(c); a, b = (np.load(os.path.join(X, "rbs1", n)) for n in ("cat.npz", "pairs.npz")); same = all(np.array_equal(a[k], c[k], equal_nan=True) for k in a.files) and all(np.array_equal(b[k], p[k]) for k in b.files); P(f"MA1 rebuild with the old masses gives RBS1's catalogue and pairs ({len(b['h']):,} hosts, {len(b['i']):,} pairs) back: {'PASS' if same else 'FAIL'}")
def pairs():
    r = lib(SR); c = r.catalogue(); p = r.pairs(c); np.savez(os.path.join(SX, "rbs1", "cat.npz"), **{k: v for k, v in c.items() if k != "u"}); np.savez(os.path.join(SX, "rbs1", "pairs.npz"), **p); o = np.load(os.path.join(X, "rbs1", "pairs.npz"))["h"]; P(f"corrected tables: {len(p['h']):,} hosts of log M 10.6 to 11.3 ({len(np.setdiff1d(p['h'], o)):,} new, {len(np.setdiff1d(o, p['h'])):,} gone), {len(p['i']):,} pairs")
if __name__ == "__main__": globals()[sys.argv[1]](); open(os.path.join(HERE, f"mss1_build_{sys.argv[1]}.out"), "w").write("\n".join(O) + "\n")
