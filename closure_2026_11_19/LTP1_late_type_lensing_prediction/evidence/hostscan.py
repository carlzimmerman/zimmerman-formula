#!/usr/bin/env python3
"""KO1: are KiDS's outer points the lens's own field?   Criteria: FROZEN_CRITERIA.md (b1b91fae33), committed alone first;
AMENDMENT_A1.md (ae28af31fa): KA5's expectation by brute force, R4's chance level from shuffled positions.

Run (from this folder, one thread):
    python3 ko1.py              -> ko1.json, ko1.out
    python3 ko1.py --mutate     -> ko1_MUTATE.json, ko1_MUTATE.out
Optional: KO1_CACHE=<file.npz outside the repo> keeps the catalogue scans between the two runs.
Inputs are the staged, git-ignored files under real_research/data/lensing_rar/.  The shear catalogue is not read.
kappa = 1/2 FITTED; not theory closed.  Adopts nothing.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import json, math, time
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")), "fable52_push", "KO1_kids_outer_points")
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
B21 = os.path.join(DATA, "brouwer2021_rar")
MUTATE = "--mutate" in sys.argv
TAG = "ko1_MUTATE" if MUTATE else "ko1"
CACHE = os.environ.get("KO1_CACHE", "")
T0 = time.time()
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

# ------------------------------------------------------------------ constants (the stage script's own, so bins agree)
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; c_SI = 2.998e8; H0_SI = 70e3 / Mpc
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOT = ("canonical", "alt")
LINE = 10 ** -0.05                    # the record's KiDS gate line as a factor (0.891)
X_SHARE = 0.11958060485606123 / 0.0215    # SWT1's share, OD / OB
X_CAP = 53.64                         # ten times 5.364 (CFG804's census cap)
NPAT = 50
O = [0, 1, 2, 3]                      # outer bins
SIGMA_M_GATE, SIGMA_M_REP = 0.2, 0.1
SETTINGS = [(0.3, 230.0), (0.3, 115.0), (0.5, 230.0), (0.5, 115.0)]

def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)
def glaw(g, a0):
    return nu(g / a0) * g
def DC(z, n=2048):                    # the record's comoving distance (flat, Om 0.3, H0 70), verbatim convention
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c_SI / H0_SI) / Mpc
    return np.interp(z, zz, chi)
def unitvec(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
def fcold(logMs):
    return 10 ** (-0.69 * logMs + 6.63)
def mgal_of(logMs):
    return 10 ** logMs * (1 + fcold(logMs))

# ------------------------------------------------------------------ staged lensing sums
ln = np.load(os.path.join(DATA, "lr_lenses.npz"))
PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
WG, WW, NN, EDGES = PL["WG"], PL["WW"], PL["NN"], PL["gbar_edges"]
FL = np.load(os.path.join(DATA, "cfg96_isoflags.npz")); f20, f30 = FL["f20"], FL["f30"]
ST = np.load(os.path.join(DATA, "cfg96_stack.npz")); patch = ST["patch"]
C116 = np.load(os.path.join(DATA, "cfg116_perlens.npz"))
NL = len(ln["ra"]); typ = ln["typ"]; zl = ln["z"]; logMs = ln["logM"]; Mg = ln["Mgal"] * Msun; chil = ln["chi"]
ALL = np.ones(NL, bool)
P(f"KO1 {'MUTATE ' if MUTATE else ''}run.  lenses {NL:,}; W20 {int(f20.sum()):,}; W30 {int(f30.sum()):,}; bins {len(EDGES) - 1}; outer bins O = {O}, "
  f"edges {EDGES[0]:.3e} to {EDGES[4]:.3e} m/s^2")

def scan(Lx, Lchi, LlogM, Lself, chord, Px, Pchi, PlogM, tree, dmass, strict, wins=(), hist_edges=None, CH=400):
    """Per lens: min |chi_j - chi_l| over pool objects j != self with log M*_j > (or >=) log M*_l + dmass and chord <= chord_l;
    counts inside each window of `wins`; optional histogram of |dchi| of all qualifying pairs."""
    n = len(Lchi); dmin = np.full(n, np.inf)
    cnt = {w: np.zeros(n, np.int64) for w in wins}
    H = np.zeros(len(hist_edges) - 1) if hist_edges is not None else None
    for i0 in range(0, n, CH):
        i1 = min(i0 + CH, n)
        lists = tree.query_ball_point(Lx[i0:i1], r=chord[i0:i1])
        c = np.fromiter((len(x) for x in lists), dtype=np.int64, count=len(lists))
        tot = int(c.sum())
        if tot == 0: continue
        k = np.repeat(np.arange(len(c)), c)
        j = np.fromiter((jj for x in lists for jj in x), dtype=np.int64, count=tot)
        li = i0 + k
        keep = j != Lself[li]
        keep &= (PlogM[j] > LlogM[li] + dmass) if strict else (PlogM[j] >= LlogM[li] + dmass)
        li, j = li[keep], j[keep]
        dc = np.abs(Pchi[j] - Lchi[li])
        np.minimum.at(dmin, li, dc)
        for w in wins:
            np.add.at(cnt[w], li[dc < w], 1)
        if H is not None:
            H += np.histogram(dc, bins=hist_edges)[0]
    return dmin, cnt, H

HEDGES = np.arange(0.0, 500.0 + 1e-9, 10.0)
CAT = {}
def load_catalogue():
    from astropy.io import fits
    P("\nloading the bright sample")
    HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); b = HB[1].data
    HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HL[1].data
    assert np.array_equal(np.asarray(b["ID"]), np.asarray(Lp["ID"]))
    C = CAT
    C["r"] = np.array(b["MAG_AUTO_CALIB"], dtype="f8"); C["z"] = np.array(b["zphot_ANNz2"], dtype="f8")
    C["masked"] = np.array(b["masked"]).astype(np.int64)
    C["logM"] = np.array(Lp["MASS_MED"], dtype="f8") + 0.15
    C["ur"] = np.array(Lp["MAG_ABS_u"] - Lp["MAG_ABS_r"], dtype="f8")
    C["ra"] = np.array(b["RAJ2000"], dtype="f8"); C["dec"] = np.array(b["DECJ2000"], dtype="f8")
    del b, Lp; HB.close(); HL.close()
    P(f"  {len(C['ra']):,} objects  [{time.time() - T0:.0f} s]")
    pool = (C["r"] < 20) & (C["z"] > 0.1) & (C["z"] < 0.5) & (C["masked"] == 0) & np.isfinite(C["logM"]) & (C["logM"] > 7)
    sel = pool & (C["logM"] < 11.0) & np.isfinite(C["ur"])
    C["ip"] = np.where(pool)[0]; C["il"] = np.where(sel)[0]; C["pos"] = np.searchsorted(C["ip"], C["il"])
    C["zP"] = C["z"][C["ip"]]; C["logMP"] = C["logM"][C["ip"]]; C["chiP"] = DC(C["zP"]); C["xP"] = unitvec(C["ra"][C["ip"]], C["dec"][C["ip"]])
    C["treeP"] = cKDTree(C["xP"])
def isolation(dmass):
    C = CAT; pos = C["pos"]
    return scan(C["xP"][pos], C["chiP"][pos], C["logMP"][pos], pos, 3.0 / C["chiP"][pos], C["xP"], C["chiP"], C["logMP"], C["treeP"], dmass, True, CH=500)[0]
def ka2_numbers(dmin_c):
    C = CAT; il, pos = C["il"], C["pos"]
    I0 = dmin_c >= 10
    same = (int(I0.sum()) == NL)
    if same:
        same = all(np.array_equal(a, ln[k]) for a, k in ((C["ra"][il][I0], "ra"), (C["dec"][il][I0], "dec"), (C["zP"][pos][I0], "z"),
                                                        (mgal_of(C["logMP"][pos][I0]), "Mgal")))
    ok20 = bool(same and np.array_equal((dmin_c >= 20)[I0], f20)); ok30 = bool(same and np.array_equal((dmin_c >= 30)[I0], f30))
    return I0, np.array([len(il), int(I0.sum()), float(same), float(ok20), float(ok30)])


load_catalogue(); C = CAT
I0, ka2 = ka2_numbers(isolation(-1.0))
P(f"KA2 {ka2}")
cat_idx = C["il"][I0]
nb = (C["r"] < 20) & (C["z"] >= 0.02) & (C["z"] <= 0.8) & np.isfinite(C["logM"]) & (C["logM"] > 7)
inb = np.where(nb)[0]
xN = unitvec(C["ra"][inb], C["dec"][inb]); chiN = DC(C["z"][inb]); logMN = C["logM"][inb]
selfN = np.searchsorted(inb, cat_idx); assert np.all(inb[selfN] == cat_idx)
treeN = cKDTree(xN); xL = xN[selfN]
def rh_of(logM):
    return np.minimum(3.0, np.sqrt(G * mgal_of(logM) * Msun / 1e-15) / Mpc)
def chord_of(logM):
    th = rh_of(logM) * (1 + zl) / chil
    return 2 * np.sin(th / 2)
dmin = scan(xL, chil, logMs, selfN, chord_of(logMs), xN, chiN, logMN, treeN, 0.3, False)[0]
P(f"host-free (Delta 0.3, W 230): {int((dmin >= 230).sum())}  [{time.time()-T0:.0f} s]")
np.savez("hostfree.npz", dmin=dmin, ka2=ka2)
