#!/usr/bin/env python3
"""NWT12R step 2a: why NWT12 uses 0.067 dex and the blind step found 0.105. Same matched galaxies, one choice at a time.
nice -n 10 python3 -I -B check_offset.py -> check_offset.out"""
import os, csv, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
zz = np.linspace(0, 1.2, 4801); e = 1 / np.sqrt(.3 * (1 + zz) ** 3 + .7); chi = np.concatenate([[0], np.cumsum(.5 * (e[1:] + e[:-1]) * np.diff(zz))])
DL = lambda x: (1 + x) * np.interp(x, zz, chi)
def uv(r, d): r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
g = fits.open(os.path.join(REPO, "_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data
C = {k: np.array(g[k], "f8") for k in ("RA", "DEC", "LOGMSTAR", "Z", "Z_ASSIGNED_FLAG", "APP_MAG_R")}; Q = np.array(g["QUIESCENT"]).astype(bool)
pop = np.load(os.path.join(HERE, "blind_pop.npz")); LIP = set(zip(pop["lm"].tolist(), pop["z"].tolist())); veto = np.array([(a, b) in LIP for a, b in zip(C["LOGMSTAR"].tolist(), C["Z"].tolist())])
K = os.path.join(REPO, "real_research/data/lensing_rar"); b = fits.open(os.path.join(K, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; L = fits.open(os.path.join(K, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data
kr, kd, kz = (np.array(b[k], "f8") for k in ("RAJ2000", "DECJ2000", "zphot_ANNz2")); km = np.array(L["MASS_MED"], "f8") + .15
ln = np.load(os.path.join(K, "lr_lenses.npz")); key = {(a, d): i for i, (a, d) in enumerate(zip(kr, kd))}; isl = np.zeros(len(kr), bool); isl[[key[(a, d)] for a, d in zip(ln["ra"], ln["dec"])]] = True
G = np.concatenate([np.array([(float(r["RA"]), float(r["DEC"]), float(r["redshift"]), float(r["logmstar"])) for r in csv.DictReader(open(f, newline=""))]) for f in
    (os.path.join(REPO, "..", "_external_data/gama_dr4_gkv/gkv_stellarmass_g09.csv"), os.path.join(REPO, "_external_data/sls3_gama_g23_2026_11_20/gkv_stellarmass_g23.csv"))])
s = np.where((C["Z_ASSIGNED_FLAG"] == 0) & (C["LOGMSTAR"] > 7) & (np.abs(C["DEC"]) < 40))[0]; X = uv(C["RA"][s], C["DEC"][s]); r1 = math.radians(1 / 3600)
dk, jk = cKDTree(uv(kr, kd)).query(X, distance_upper_bound=r1); dg, jg = cKDTree(uv(G[:, 0], G[:, 1])).query(X, distance_upper_bound=r1)
hk, hg = np.isfinite(dk), np.isfinite(dg); jk = np.where(hk, jk, 0); jg = np.where(hg, jg, 0)
md, zs, v, q = C["LOGMSTAR"][s], C["Z"][s], veto[s], Q[s]; mk, zk = km[jk], kz[jk]; mg, zg = G[jg, 3], G[jg, 2]
hk &= (mk > 7) & (np.abs(zk - zs) < .02 * (1 + zs)) & (zs > .05) & (zs < .5); hg &= (mg > 7) & (np.abs(zg - zs) < .003)
cor = 2 * np.log10(DL(zs) / DL(np.maximum(zk, .01)))
def m(x): return f"{np.median(x):+.3f} +- {1.25 * 1.4826 * np.median(np.abs(x - np.median(x))) / math.sqrt(len(x)):.3f} (N {len(x)})"
P("KiDS (LePhare + 0.15) minus DESI, dex: left as catalogued (at the photo-z), right moved to the spectroscopic distance")
for nm, w in (("KiDS's own isolated lenses (GPC1's set, NWT12's -0.067)", hk & isl[jk]), ("all matched", hk), ("LIP1's veto lenses", hk & v), ("LIP1's veto lenses, quiescent", hk & v & q), ("LIP1's veto lenses, star-forming", hk & v & ~q)):
    P(f"  {nm:58s} {m((mk - md)[w])} | {m((mk + cor - md)[w])}")
P("  photo-z minus spec-z, veto lenses by z: " + "  ".join(f"{a}-{c}: {np.median((zk - zs)[w]):+.4f}" for a, c in ((.05, .1), (.1, .15), (.15, .2), (.2, .3), (.3, .5)) for w in [hk & v & (zs >= a) & (zs < c)]))
t = hk & hg
P("\nSame galaxies in all three catalogues")
for nm, w in (("all", t), ("LIP1's veto lenses", t & v), ("KiDS's own isolated lenses", t & isl[jk]), ("z > 0.1 and KiDS mass 10.2-11.2 (EMR1's cut)", t & (zs > .1) & (mk > 10.2) & (mk < 11.2))):
    P(f"  {nm:46s} GAMA-DESI {m((mg - md)[w])} | GAMA-KiDS catalogued {m((mg - mk)[w])} | GAMA-KiDS at spec distance {m((mg - mk - cor)[w])}")
P("\nGAMA minus DESI, mean 10^(0.76 x offset) as a dex shift, veto lenses (what a stack with slope 0.76 sees): %+.3f" % (np.log10(np.mean(10 ** (.76 * np.clip((mg - md)[hg & v], -1, 1)))) / .76))
open(os.path.join(HERE, "check_offset.out"), "w").write("\n".join(OUT) + "\n")
