#!/usr/bin/env python3
"""SLS1 H1 stage 1: neighbour pairs around the 40,667 host-free lenses (criteria FROZEN_CRITERIA.md).
Real positions and three background draws (sky positions of same-type lenses whose chi differs by > 500 Mpc, at the
lens's own chi and distance). Pairs within R_h, |dchi| < 460 Mpc (W 230 is a subset). Writes group histograms of the
excess in (s, log M_b,j), per-type per-patch histograms for jackknife errors, per-lens environment, the completeness limit.
Run from this folder: python3 sls1_nb.py -> sls1_nb.npz, sls1_nb.out   (reads ../LTP1_late_type_lensing_prediction/evidence/hostfree.npz)
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, sys, time, math, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
EVID = os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence")
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
P("criteria sha256 " + hashlib.sha256(open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest())
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; c_SI = 2.998e8; H0_SI = 70e3 / Mpc; NPAT = 50
WMAX = 460.0; WPRI = 230.0; DCHI_BG = 500.0
def DC(z, n=4096):
    zz = np.linspace(0, max(np.max(z), 1.0), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c_SI / H0_SI) / Mpc
    return np.interp(z, zz, chi)
def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
def mgal_of(lm): return 10 ** lm * (1 + 10 ** (-0.69 * lm + 6.63))

ln = np.load(os.path.join(DATA, "lr_lenses.npz")); patch_all = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
hf = np.load(os.path.join(EVID, "hostfree.npz"))["dmin"] >= 230.0
assert int(hf.sum()) == 40667
props = np.load(os.path.join(HERE, "sls1_lensprops.npz"))
I = np.where(hf)[0]; n = len(I)
zl = ln["z"][I]; chil = ln["chi"][I]; typ = ln["typ"][I]; lMbl = np.log10(ln["Mgal"][I]); patch = patch_all[I]
catl = props["cat_idx"][I]; ur = props["ur"][I]
DAl = chil / (1 + zl)                                                    # Mpc, physical angular-diameter distance
RH = np.minimum(3.0, np.sqrt(G * ln["Mgal"][I] * Msun / 1e-15) / Mpc)   # Mpc physical
chord = 2 * np.sin(RH / DAl / 2)

HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); b = HB[1].data
HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HL[1].data
r_ = np.array(b["MAG_AUTO_CALIB"], "f8"); z_ = np.array(b["zphot_ANNz2"], "f8")
lM_ = np.array(Lp["MASS_MED"], "f8") + 0.15; ra_ = np.array(b["RAJ2000"], "f8"); dec_ = np.array(b["DECJ2000"], "f8")
del b, Lp; HB.close(); HL.close()
pool = (r_ < 20) & (z_ >= 0.02) & (z_ <= 0.8) & np.isfinite(lM_) & (lM_ > 7); ip = np.where(pool)[0]
xN = unitvec(ra_[ip], dec_[ip]); chiN = DC(z_[ip]); lMbN = np.log10(mgal_of(lM_[ip])); tree = cKDTree(xN)
selfN = np.searchsorted(ip, catl); assert np.all(ip[selfN] == catl)
xL = xN[selfN]
P(f"pool {len(ip):,}; host-free lenses {n:,}  [{time.time() - T0:.0f} s]")

# completeness limit M_lim(z): 90th percentile of log M* of pool objects with 19.8 < r < 20, z bins 0.02
zb = np.arange(0.02, 0.82, 0.02); mlim = np.full(len(zb) - 1, np.nan)
for k in range(len(zb) - 1):
    s = pool & (r_ > 19.8) & (z_ >= zb[k]) & (z_ < zb[k + 1])
    if s.sum() > 50: mlim[k] = np.percentile(lM_[s], 90)
P("M_lim(z) (log M*): " + " ".join(f"{0.5 * (zb[k] + zb[k + 1]):.2f}:{mlim[k]:.2f}" for k in range(0, len(mlim), 2)))

# background partners: 3 draws of same-type lenses with |dchi| > 500 Mpc
rng = np.random.default_rng(20261119)
partners = np.zeros((3, n), np.int64)
for t in (0, 1):
    it = np.where(typ == t)[0]
    for d in range(3):
        for i in it:
            while True:
                j = it[rng.integers(len(it))]
                if abs(chil[j] - chil[i]) > DCHI_BG: break
            partners[d, i] = j
P(f"partners drawn  [{time.time() - T0:.0f} s]")

def pairs(Xc, selfmask):
    """pairs around positions Xc (one per lens) with the lens's own chord, chi and distance."""
    L, S, D, M = [], [], [], []
    for i0 in range(0, n, 400):
        i1 = min(i0 + 400, n)
        lists = tree.query_ball_point(Xc[i0:i1], r=chord[i0:i1])
        c = np.fromiter((len(x) for x in lists), np.int64, len(lists)); tot = int(c.sum())
        if tot == 0: continue
        li = i0 + np.repeat(np.arange(len(c)), c); j = np.fromiter((jj for x in lists for jj in x), np.int64, tot)
        dc = np.abs(chiN[j] - chil[li]); keep = dc < WMAX
        if selfmask: keep &= j != selfN[li]
        li, j, dc = li[keep], j[keep], dc[keep]
        s = 2 * np.arcsin(np.minimum(np.linalg.norm(xN[j] - Xc[li], axis=1) / 2, 1.0)) * DAl[li] * 1e3   # kpc physical
        L.append(li.astype(np.int32)); S.append(s.astype(np.float32)); D.append(dc.astype(np.float32)); M.append(lMbN[j].astype(np.float32))
    return [np.concatenate(a) for a in (L, S, D, M)]
SETS = {"real": pairs(xL, True)}
for d in range(3):
    SETS[f"bg{d + 1}"] = pairs(xL[partners[d]], False)
for k, v in SETS.items():
    P(f"{k}: {len(v[0]):,} pairs (|dchi| < 460), {int((v[2] < WPRI).sum()):,} at < 230  [{time.time() - T0:.0f} s]")

# environment: raw pool M_b within 1 Mpc and |dchi| < 230 (real positions)
li, s, dc, lm = SETS["real"]; m = (s < 1000.0) & (dc < WPRI)
env = np.bincount(li[m], weights=10 ** lm[m].astype(np.float64), minlength=n)
# matched halves (FROZEN rule): cells log M_b 0.2 x z 0.05 x u-r 0.15, within type; median split
def halves(V, use_colour=True, seed=0, shuffle=False):
    rg = np.random.default_rng(seed); lab = np.full(n, -1)
    key = (typ.astype(np.int64) * 10 ** 9 + np.floor(lMbl / 0.2).astype(np.int64) * 10 ** 6 + np.floor(zl / 0.05).astype(np.int64) * 10 ** 3
           + (np.floor(ur / 0.15).astype(np.int64) if use_colour else 0))
    for kk in np.unique(key):
        ii = np.where(key == kk)[0]
        if len(ii) < 2: continue
        v = V[ii].copy()
        if shuffle: v = rg.permutation(v)
        o = ii[np.argsort(v + 1e-12 * rg.random(len(ii)), kind="stable")]
        lab[o[: len(o) // 2]] = 0; lab[o[len(o) - len(o) // 2:]] = 1
        if len(o) % 2: lab[o[len(o) // 2]] = 0
    return lab
envh = halves(env)
P(f"env halves: rich {int((envh == 1).sum()):,}, poor {int((envh == 0).sum()):,}, dropped {int((envh < 0).sum()):,}")

# grids and groups
RHO = np.logspace(np.log10(2.0), np.log10(3000.0), 90)               # kpc
SE = np.concatenate([[0.0], RHO])                                     # s bin edges: bin b = [SE[b], SE[b+1])
ME = np.arange(7.0, 12.55, 0.1); NM = len(ME) - 1
gM = np.clip(np.floor((lMbl - 9.6) / 0.1).astype(int), 0, 14); gZ = np.clip(np.floor((zl - 0.1) / 0.05).astype(int), 0, 7)
gE = np.where(envh == 1, 1, 0)
grp = ((typ * 15 + gM) * 8 + gZ) * 2 + gE; NG = 2 * 15 * 8 * 2
Ng = np.bincount(grp, minlength=NG)
def hist(name, W, by="grp"):
    li, s, dc, lm = SETS[name]; m = dc < W
    sb = np.clip(np.searchsorted(SE, s[m], side="right") - 1, 0, len(RHO) - 1)
    mb = np.clip(np.floor((lm[m] - 7.0) / 0.1).astype(int), 0, NM - 1)
    if by == "grp":
        k = grp[li[m]]; NGx = NG
    else:                                                               # type x patch
        k = typ[li[m]] * NPAT + patch[li[m]]; NGx = 2 * NPAT
    return np.bincount((k * len(RHO) + sb) * NM + mb, minlength=NGx * len(RHO) * NM).reshape(NGx, len(RHO), NM)
H = {}; HP = {}
for W in (WPRI, WMAX):
    hr, h1, h2, h3 = (hist(k, W) for k in ("real", "bg1", "bg2", "bg3"))
    H[f"ex{int(W)}"] = (hr - 0.5 * (h1 + h2)).astype(np.float32); H[f"ka4_{int(W)}"] = (h3 - 0.5 * (h1 + h2)).astype(np.float32)
    pr, p1, p2, p3 = (hist(k, W, by="patch") for k in ("real", "bg1", "bg2", "bg3"))
    HP[f"ex{int(W)}"] = (pr - 0.5 * (p1 + p2)).astype(np.float32); HP[f"ka4_{int(W)}"] = (p3 - 0.5 * (p1 + p2)).astype(np.float32)
    for t, nm in ((0, "late"), (1, "early")):
        sl = slice(t * 240, (t + 1) * 240)
        tot = lambda h: float((h[sl].sum(1) * 10 ** (ME[:-1] + 0.05)[None, :]).sum()) / int((typ == t).sum())
        P(f"W {int(W)} {nm}: per lens  real {tot(hr):.3e}  bg1 {tot(h1):.3e}  bg2 {tot(h2):.3e}  bg3 {tot(h3):.3e}  Msun of M_b; "
          f"excess {tot(hr) - 0.5 * (tot(h1) + tot(h2)):.3e}; excess pairs {float(H[f'ex{int(W)}'][sl].sum()) / int((typ == t).sum()):.2f}")
np.savez_compressed(os.path.join(HERE, "sls1_nb.npz"), I=I, grp=grp, Ng=Ng, envh=envh, env=env, RHO=RHO, ME=ME, zb=zb, mlim=mlim,
                    partners=partners, **H, **{"P" + k: v for k, v in HP.items()})
P(f"done  [{time.time() - T0:.0f} s]")
open(os.path.join(HERE, "sls1_nb.out"), "w").write("\n".join(OUT) + "\n")
