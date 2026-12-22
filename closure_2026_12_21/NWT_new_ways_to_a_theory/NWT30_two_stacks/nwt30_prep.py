#!/usr/bin/env python3
"""NWT30 step 0: read the raw catalogue once in chunks (sources sorted in declination strips; bright matches for the flux scale), rebuild the lens lists.
Lists: W10 (RAW11's), B = FN4c's rebuild of the published list, V8 = FN4c's second flux scale. FN4c's own functions are used from its files (its cache was not kept).
   nice -n 10 python3 -B nwt30_prep.py -> cache/src.npz, cache/lens.npz (not committed), nwt30_prep.out
Information only; adopts nothing; no model loaded."""
import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, "..", "..", "..")); D = os.path.join(REPO, "real_research", "data", "lensing_rar"); C = os.path.join(H, "cache"); T0 = time.time(); OUT = []
def P(s): print(f"[{time.time() - T0:5.0f} s] {s}", flush=True); OUT.append(s)
F4 = os.path.join(REPO, "finish_2026_11_04", "FN4_galaxy_rows_data", "FN4c_brouwer_lens_rebuild")
b = fits.open(os.path.join(D, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; L = fits.open(os.path.join(D, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data
assert np.array_equal(np.asarray(b["ID"]), np.asarray(L["ID"]))
ra, dec, rmag, z = (np.array(b[k], "f8") for k in ("RAJ2000", "DECJ2000", "MAG_AUTO_CALIB", "zphot_ANNz2")); masked = np.array(b["masked"], "i8"); mbest = np.array(L["MASS_BEST"], "f8"); mmed = np.array(L["MASS_MED"], "f8")
mabs, kcor, zlp = (np.array(L[k], "f8") for k in ("MAG_ABS_r", "K_COR_r", "REDSHIFT")); filt = np.array(L["MABS_FILTr"], "i8"); NROWS = len(z)
def unitv(r, d): r, d = np.radians(r), np.radians(d); return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)
U = unitv(ra, dec); tree = cKDTree(U); tol = 2 * math.sin(math.radians(1 / 3600) / 2)
cat = os.path.join(D, "KiDS_DR4.1_SOM_gold_WL_cat.fits")
with fits.open(cat, memmap=True, lazy_load_hdus=True) as h: off = h.fileinfo(1)["datLoc"]; n = int(h[1].header["NAXIS2"]); rl = int(h[1].header["NAXIS1"]); dt = h[1].columns.dtype.newbyteorder(">")
assert dt.itemsize == rl
S = {k: np.empty(n, t) for k, t in (("ra", "f8"), ("dec", "f8"), ("e1", "f4"), ("e2", "f4"), ("w", "f4"), ("zb", "f8"))}; best = np.full(NROWS, np.inf); gaap = np.full(NROWS, np.nan)
with open(cat, "rb") as f:
    f.seek(off)
    for i in range(0, n, 200000):
        m = min(200000, n - i); a = np.frombuffer(f.read(m * rl), dtype=dt, count=m)
        for k, q in (("ra", "RAJ2000"), ("dec", "DECJ2000"), ("e1", "e1"), ("e2", "e2"), ("w", "weight"), ("zb", "Z_B")): S[k][i:i + m] = a[q]
        ma = a["MAG_AUTO"].astype("f8"); kp = np.isfinite(ma) & (ma < 21)
        if kp.any():
            g = a["MAG_GAAP_r"][kp].astype("f8"); ds, j = tree.query(unitv(a["RAJ2000"][kp].astype("f8"), a["DECJ2000"][kp].astype("f8")), distance_upper_bound=tol)
            for q in np.nonzero(np.isfinite(ds))[0]:
                if ds[q] < best[j[q]]: best[j[q]] = ds[q]; gaap[j[q]] = g[q]
P(f"sources {n:,}; Z_B {S['zb'].min():.2f} to {S['zb'].max():.2f}, {len(np.unique(S['zb']))} values; mean ellipticity {np.average(S['e1'], weights=S['w']):+.5f} {np.average(S['e2'], weights=S['w']):+.5f}; per-component scatter (w^2) {math.sqrt(np.average(0.5 * (S['e1'].astype('f8') ** 2 + S['e2'].astype('f8') ** 2), weights=S['w'].astype('f8') ** 2)):.4f} (published files {math.sqrt(0.078021):.4f})")
SW = 0.05; st = np.floor((S["dec"] + 90) / SW).astype("i4"); S["ra"] = S["ra"] % 360.0; o = np.lexsort((S["ra"], st)); st = st[o]; zv, zi = np.unique(S["zb"][o], return_inverse=True); ns = int(180 / SW) + 1
np.savez(os.path.join(C, "src.npz"), **{k: S[k][o] for k in ("ra", "dec", "e1", "e2", "w")}, zi=zi.astype("i4"), zv=zv, start=np.searchsorted(st, np.arange(ns + 1)).astype("i8"), SW=SW)
# ------------------------- lens lists, FN4c's rules through its own functions
T = open(os.path.join(F4, "fn4c_post.py")).read(); ns_ = dict(np=np, cKDTree=cKDTree, mbest=mbest, z=z, masked=masked, U=U, NROWS=NROWS, W=dict(gaap=gaap), rmag=rmag)
exec("from astropy.cosmology import LambdaCDM, FlatLambdaCDM\n" + T[T.index('matched = np.isfinite(W["gaap"])'):T.index("def unitv")], ns_); exec(T[T.index("EDGES = np.linspace(7.0") if "\nEDGES" in T else T.index("U = unitv(ra, dec); EDGES") + len("U = unitv(ra, dec); "):T.index('P("FN4c POST-RESULT')], ns_)
fs1, fsm, matched = ns_["fs1"], ns_["fs_match"], ns_["matched"]
ok = np.isfinite(mabs) & (mabs > -40) & (mabs < 0) & (filt > 0) & (zlp > 0.002) & np.isfinite(kcor); DM = np.full(NROWS, np.nan); DM[ok] = ns_["FlatLambdaCDM"](H0=70.0, Om0=0.3).distmod(zlp[ok]).value; mrec = mabs + DM + kcor; cal = matched & ok
fs8 = np.where(matched, fsm, np.where(ok, (mrec + float(np.median(gaap[cal] - mrec[cal])) - rmag) / 2.5, fs1)); R = {}
for nm, fs, want in (("B", fs1, 255052), ("V8", fs8, 259166)):
    N, s = ns_["rebuild"](fs); P(f"list {nm}: {N:,} lenses (FN4c {want:,}) -> {'PASS' if N == want else 'FAIL'}"); q = s["il"][s["iso"]]; R["row_" + nm] = s["ip"][q]; R["lm_" + nm] = s["lmp"][q] + 0.056
ln = np.load(os.path.join(D, "lr_lenses.npz")); dd, j = cKDTree(U).query(unitv(ln["ra"], ln["dec"])); assert dd.max() < 1e-8; R["row_W"] = j; R["lm_W"] = ln["logM"]; assert np.allclose(mmed[j] + 0.15, ln["logM"], atol=1e-5)
np.savez(os.path.join(C, "lens.npz"), ra=ra, dec=dec, z=z, rmag=rmag, fs1=fs1, fs8=fs8, mbest=mbest, **R)
com = np.intersect1d(R["row_W"], R["row_B"]); P(f"lenses in both W10 and B: {len(com):,} ({len(com) / len(j):.3f} of W10, {len(com) / len(R['row_B']):.3f} of B)")
def mg(l): return np.log10(np.mean(10 ** l * (1 + 10 ** (-0.69 * l + 6.63))))
E = [8.5, 10.3, 10.6, 10.8, 11.0]
for nm in ("W", "B", "V8"):
    l = R["lm_" + nm]; zz = z[R["row_" + nm]]; P(f"  {nm:3s} per bin " + "; ".join(f"N {((l >= a) & (l < e)).sum():6d} <M_gal> {mg(l[(l >= a) & (l < e)]):.3f} <z> {zz[(l >= a) & (l < e)].mean():.3f}" for a, e in zip(E, E[1:])) + "   (paper 10.14, 10.57, 10.78, 10.96)")
open(os.path.join(H, "nwt30_prep.out"), "w").write("\n".join(OUT) + "\n")
