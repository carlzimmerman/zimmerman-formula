#!/usr/bin/env python3
"""NWT32 step 0: read the raw catalogues once and keep only the columns needed (cache/, not committed).
 python3 nwt32_prep.py D   -> KiDS DR4.1 gold catalogue + the position match of the bright sample to MAG_GAAP_r
 python3 nwt32_prep.py L   -> KiDS-Legacy
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); DD = os.path.join(REPO, "real_research", "data", "lensing_rar"); C = os.path.join(HERE, "cache")
cat = sys.argv[1]; T0 = time.time(); OUT = []
def P(*a): s = " ".join(map(str, a)); print(s, flush=True); OUT.append(s)
fn = os.path.join(DD, "KiDS_DR4.1_SOM_gold_WL_cat.fits" if cat == "D" else "klg1_kids_legacy/KiDS_Legacy_NS_unblind_final.fits")
with fits.open(fn, memmap=True, lazy_load_hdus=True) as h:
    off = h.fileinfo(1)["datLoc"]; n = h[1].header["NAXIS2"]; rl = h[1].header["NAXIS1"]; full = h[1].columns.dtype.newbyteorder(">")
    assert not any(k.startswith(("TSCAL", "TZERO")) for k in h[1].header)
assert full.itemsize == rl
def unit(r, d): r, d = np.radians(r), np.radians(d); return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)
names = ["RAJ2000", "DECJ2000", "e1", "e2", "weight", "Z_B", "PSF_e1", "PSF_e2", "THELI_NAME"]
if cat == "D":
    b = fits.open(os.path.join(DD, "KiDS_DR4_brightsample.fits"))[1].data; bu = unit(np.array(b["RAJ2000"], float), np.array(b["DECJ2000"], float)); tree = cKDTree(bu); nb = len(bu)
    tol = 2 * math.sin(math.radians(1 / 3600) / 2); sep = np.full(nb, np.inf); gaap = np.full(nb, np.nan)
ra = np.empty(n, "u4"); dec = np.empty(n, "i4"); e = np.empty((n, 2), "f4"); w = np.empty(n, "f4"); zb = np.empty(n, "i2"); psf = np.empty((n, 2), "i2"); tile = np.empty(n, "i2"); TN = {}
CH = 100000
with open(fn, "rb") as f:
    f.seek(off)
    for i in range(0, n, CH):
        m = min(CH, n - i); a = np.frombuffer(f.read(m * rl), full, m); s = slice(i, i + m)
        ra[s] = np.round(a["RAJ2000"] * 1e7); dec[s] = np.round(a["DECJ2000"] * 1e7); e[s, 0] = a["e1"]; e[s, 1] = a["e2"]; w[s] = a["weight"]; zb[s] = np.round(a["Z_B"] * 1e3)
        psf[s, 0] = np.clip(np.round(a["PSF_e1"] * 1e5), -32000, 32000); psf[s, 1] = np.clip(np.round(a["PSF_e2"] * 1e5), -32000, 32000)
        u, inv = np.unique(a["THELI_NAME"], return_inverse=True); tile[s] = np.array([TN.setdefault(x, len(TN)) for x in u], "i2")[inv]
        if cat == "D":
            k = a["MAG_AUTO"] < 21
            if k.any():
                dist, j = tree.query(unit(a["RAJ2000"][k].astype(float), a["DECJ2000"][k].astype(float)), distance_upper_bound=tol); g = a["MAG_GAAP_r"][k].astype(float)
                for q in np.flatnonzero(np.isfinite(dist)):
                    if dist[q] < sep[j[q]]: sep[j[q]] = dist[q]; gaap[j[q]] = g[q]
P(f"{cat}: {n:,} sources, {len(TN)} pointings, weight > 0: {(w > 0).sum():,}; Z_B {zb.min()/1e3} to {zb.max()/1e3}; mean e weighted {np.average(e[:,0], weights=w):+.6f} {np.average(e[:,1], weights=w):+.6f}; not finite {(~np.isfinite(e).all(1)).sum()}")
nm = [x.decode().strip() if isinstance(x, bytes) else str(x).strip() for x in TN]; P("first pointings", nm[:3], nm[-2:])
np.savez(os.path.join(C, f"src_{cat}.npz"), ra=ra, dec=dec, e=e, w=w, zb=zb, psf=psf, tile=tile, tname=np.array(nm))
if cat == "D": P(f"bright rows with a measured MAG_GAAP_r: {np.isfinite(gaap).sum():,} (FN4c 45,672 on its match)"); np.savez(os.path.join(C, "gaap.npz"), gaap=gaap)
P(f"[{time.time()-T0:.0f} s]"); open(os.path.join(HERE, f"nwt32_prep_{cat}.out"), "w").write("\n".join(OUT) + "\n")
