#!/usr/bin/env python3
"""LGX1 step 0: places of the loneliest red galaxies (LDR3's samples A, B, C) and of other red ones, and how many lie on the eRASS1 tiles that are on disk. Counts only; no photon is read. python3 -W ignore -B lgx1_sample.py -> _external_data/lgx1/hosts.npz (outside git), lgx1_sample.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, glob; sys.dont_write_bytecode = True
HL_ = os.path.dirname(os.path.abspath(__file__)); Z_ = os.path.dirname(HL_); RP_ = os.path.dirname(Z_); XL = os.path.join(RP_, "_external_data", "lgx1")
sys.path.insert(0, os.path.join(Z_, "LDR3_loneliest_reds"))
from ldr3_core import *
from astropy.io import fits
HL_ = os.path.dirname(os.path.abspath(__file__)); O = []
def P(s=""): print(s, flush=True); O.append(s)
def unit(a, d): a, d = np.radians(a), np.radians(d); return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)
RAW = os.path.join(RP_, "closure_2026_12_09", "RAW13_g13a_raw_cluster_shear", "raw", "erass1_dr1"); T2 = os.path.join(RP_, "_external_data", "cgl2", "tiles")
def tiles():
    q = {os.path.basename(p): p for d in (RAW, T2) for p in glob.glob(os.path.join(d, "??????")) if len(glob.glob(p + "/*_022_*.fits.gz")) == 2}; return dict(sorted(q.items()))
EB4 = np.array([10.6, 10.9, 11.1, 11.3, 11.8])
if __name__ == "__main__":
    P(__doc__.split("python3")[0]); T = tiles(); tv = unit(np.array([int(q[:3]) for q in T], float), 90. - np.array([int(q[3:]) for q in T], float)); P(f"eRASS1 tiles on disk with photons and exposure map: {len(T)}")
    c, p, h = data(); zc, lim = limits(c, h); H = p["h"]; S = pick(c, p, h, speed=False); seen = np.abs(p["dv"]) < 1500; n_ = len(H)
    nr = lambda x: np.bincount(p["i"][seen & (-p["dl"] < x)], minlength=n_) > 0
    near, near7, near5 = nr(1.), nr(.7), nr(.5); comp = np.bincount(p["i"][seen & (-p["dl"] < 1.)], minlength=n_); big = np.full(n_, -9.); np.maximum.at(big, p["i"][seen], p["dl"][seen])      # neighbours within 1 dex; star mass of the largest neighbour less the host's
    vis = np.interp(S["z"], zc, lim) < S["lm"] - 1.; m_ = (S["lm"] >= 10.3) & (S["lm"] < 11.8); has = np.isfinite(h["S"]); redc = (c["q"][H] == 1); zok = (S["z"] > .02) & (S["z"] < .16)
    base = S["ok"] & S["red"] & ~near & vis & m_; other = S["ok"] & S["red"] & near & vis & m_; sat = redc & vis & m_ & zok & ~S["ok"]
    for nm, u in (("A", base & has), ("B", base & ~has)):
        L = np.load(os.path.join(X3, nm + ".npz")); assert len(L["lm"]) == u.sum() and np.allclose(L["lm"], S["lm"][u]) and np.allclose(L["z"], S["z"][u]); P(f"{nm}: {u.sum():,} hosts, star masses and redshifts equal to LDR3's file")
    D = fits.open(os.path.join(RP_, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ra, de = np.array(D["RA"], float)[H], np.array(D["DEC"], float)[H]; zd = np.array(D["Z"], float)[H]; assert np.allclose(zd, S["z"], atol=1e-4)
    k = base | other | sat; cl = np.where(base & has, 0, np.where(base, 1, np.where(other, 3, 4))); R = dict(ra=ra[k], dec=de[k], z=S["z"][k], lm=S["lm"][k], cl=cl[k], comp=comp[k], big=big[k], near5=near5[k], near7=near7[k], S=h["S"][k], row=H[k])
    # sample C: LDR3's own step, run again with RA and DEC kept
    s = open(os.path.join(Z3, "LDR2_central_speed_fresh_sky", "ldr2_prep.py")).read()
    def r(o, n):
        global s; assert s.count(o) == 1, o; s = s.replace(o, n)
    r('g = m & (w["WARNING"] == 0) & np.isfinite(B).all(1);', 'g = m & (w["WARNING"] == 0) & np.isfinite(B).all(1) & (np.array(D["Z_ASSIGNED_FLAG"]).astype(int)[i] == 0);'); r('for nm, v, iso, sh in (("fresh", 1, .5, 0.), ("old", 2, .5, 0.), ("fresh_iso3", 1, .3, 0.), ("fresh_iso7", 1, .7, 0.), ("fresh_shift", 1, .5, 6000.)):', 'for nm, v, iso, sh in (("C_raw", 1, 1., 0.), ("C5_raw", 1, .5, 0.)):'); r("(lm[s_] >= 10.6)", "(lm[s_] >= 10.3)"); r('os.path.join(X2, nm + ".npz")', 'os.path.join(XL_, nm + ".npz")'); r('open(os.path.join(H2, "ldr2_prep.out"), "w")', 'open(os.path.join(XL_, "C_raw.txt"), "w")'); r("lm=lm[hh], S=S[hh]", 'lm=lm[hh], ra=w["RA"][hh], dec=w["DEC"][hh], S=S[hh]')
    path = os.path.join(Z3, "LDR2_central_speed_fresh_sky", "ldr2_prep.py"); exec(compile(s, path, "exec"), dict(__name__="__main__", __file__=path, XL_=XL)); C = dict(np.load(os.path.join(XL, "C_raw.npz"))); C5 = dict(np.load(os.path.join(XL, "C5_raw.npz"))); vC = np.interp(C["z"], zc, lim) + DEEP < C["lm"] - 1.; kC = C["ok"] & vC; L = np.load(os.path.join(X3, "C.npz")); assert kC.sum() == len(L["lm"]) and np.allclose(C["lm"][kC], L["lm"]); P(f"C: {kC.sum():,} hosts, equal to LDR3's file")
    oC = C5["ok"] & ~C["ok"] & vC; q = kC | oC; e = lambda x: np.full(q.sum(), x)
    RC = dict(ra=C["ra"][q], dec=C["dec"][q], z=C["z"][q], lm=C["lm"][q], cl=np.where(kC, 2, 5)[q], comp=e(-1), big=e(-9.), near5=e(False), near7=e(False), S=C["S"][q], row=e(-1)); R = {a: np.concatenate([R[a], RC[a]]) for a in R}
    co = unit(R["ra"], R["dec"]) @ tv.T; R["tile"] = co.argmax(1); R["sep"] = np.degrees(np.arccos(np.clip(co.max(1), -1, 1))); on = R["sep"] < 2.0; NM = ["A loneliest, DESI with central speed", "B loneliest, DESI without", "C loneliest, SDSS outside DESI", "company: lone by LDR1's rule, a neighbour within 1.0 dex", "not lone: satellites and members", "company in SDSS outside DESI: none within 0.5, one within 1.0 dex"]
    P("\nhosts by log star mass 10.6-10.9-11.1-11.3-11.8, in all / within 2.0 degrees of a tile's centre")
    for i, nm in enumerate(NM): P(f"  {nm}: " + ", ".join(f"{((R['cl'] == i) & (R['lm'] >= a) & (R['lm'] < b)).sum():,} / {((R['cl'] == i) & on & (R['lm'] >= a) & (R['lm'] < b)).sum():,}" for a, b in zip(EB4[:-1], EB4[1:])) + f"; median redshift on tiles {np.median(R['z'][(R['cl'] == i) & on & (R['lm'] >= 10.6)]):.3f}")
    np.savez(os.path.join(XL, "hosts.npz"), tiles=np.array(list(T)), **R); open(os.path.join(HL_, "lgx1_sample.out"), "w").write("\n".join(O) + "\n")
