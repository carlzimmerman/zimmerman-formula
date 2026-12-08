#!/usr/bin/env python3
"""KO3 (FROZEN_CRITERIA.md, sha256 34f9a58080..., section 4): KO2's neighbour columns rebuilt, with KO2's own kernel table
(--table ko2, KA-R0's copy and twin TW1) or the repaired table (--table graded [--rung 2]): the ONE change is the set of
delta nodes, KO2's 1,681 uniform ln-delta nodes merged with graded nodes about each finite band edge x_e,
delta = x_e (1 -/+ eps_k), eps_k = EPS0 x RATIO^-k down to EPS_MIN (rung 1: 0.2, 1.02, 1e-4; rung 2: 0.3, 1.01, 1e-5).
Everything else is copied from closure_2026_11_09/KO2_kids_own_field_by_type/ko2.py (not imported): constants, pool, cuts,
classes, tables' m_band and cumulative trapezoid, kern_bins, chunk_columns, five shuffles default_rng(52 + s), both windows.
Writes <cache>/<tag>/ko2_X230_<f>.f32 (K3B1's layout) and ko2_X115_<f>.f64, plus ko3_columns_<tag>.json / .out here.
  KO3_CACHE=<dir outside the repo> nice -n 15 python3 -I -B ko3_columns.py --table graded
The lensing sums (WG, WX) are not read.  kappa = 1/2 and 5.41 FITTED.  Adopts nothing."""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
if sys.platform == "darwin" and os.environ.get("MallocMediumZone") != "0":
    os.environ["MallocMediumZone"] = "0"; os.environ["MallocLargeCache"] = "0"
    os.execv(sys.executable, [sys.executable] + sys.argv)
import json, math, time, resource
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
CACHE0 = os.environ.get("KO3_CACHE", "")
if not CACHE0: sys.exit("set KO3_CACHE to a directory outside the repo")
TABLE = sys.argv[sys.argv.index("--table") + 1]; assert TABLE in ("ko2", "graded")
RUNG = int(sys.argv[sys.argv.index("--rung") + 1]) if "--rung" in sys.argv else 1
TAG = "ko2" if TABLE == "ko2" else f"graded_r{RUNG}"
CACHE = os.path.join(CACHE0, TAG); os.makedirs(CACHE, exist_ok=True)
T0 = time.time(); CPU0 = time.process_time(); OUT = []
def mem(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20 if sys.platform == "darwin" else resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 10
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

# ------------------------------------------------------------------ constants (ko2.py, copied)
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; c_SI = 2.998e8; H0_SI = 70e3 / Mpc
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOT = ("canonical", "alt"); NF = 2
NB = 13; W_PRI, W_BR = 230.0, 115.0; REACH = 2.0; DMIN = 0.005; NSHUF = 5
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def glaw(g, a0): return nu(g / a0) * g
def Qf(g, a0): return g / 2 + np.sqrt(g) / 2 * np.sqrt(g + 4 * a0) + 2 * a0 * np.arcsinh(np.sqrt(g / (4 * a0)))
def Sf(g, a0): return Qf(g, a0) - glaw(g, a0)
def DC(z, n=2048):
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c_SI / H0_SI) / Mpc
    return np.interp(z, zz, chi)
def unitvec(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
def mgal_of(logMs): return 10 ** logMs * (1 + 10 ** (-0.69 * logMs + 6.63))

ln = np.load(os.path.join(DATA, "lr_lenses.npz")); PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
WW, EDGES = PL["WW"], PL["gbar_edges"]
NL = len(ln["ra"]); typ = ln["typ"]; zl = ln["z"]; logMs = ln["logM"]; Mg = ln["Mgal"] * Msun; chil = ln["chi"]
e0 = EDGES[0]; e13 = EDGES[13]
XE = np.sqrt(e0 / EDGES)
BANDX = {1: (XE[13], XE[7]), 2: (XE[7], XE[4]), 3: (XE[4], XE[0]), 4: (XE[0], np.inf)}
MC = np.array([math.pi * Qf(e13, A0[f]) / e13 for f in FOOT])
RH = np.minimum(3.0, np.sqrt(G * Mg / e0) / Mpc); DMAX = RH + REACH; DA = chil / (1 + zl)
RE = np.minimum(np.sqrt(G * Mg[:, None] / EDGES[None, :14]) / Mpc, 3.0)
P(f"KO3 columns, table {TAG}.  lenses {NL:,}; windows {W_PRI:.0f} / {W_BR:.0f} Mpc; shuffles {NSHUF}")

from astropy.io import fits
HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); bcat = HB[1].data
HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HL[1].data
assert np.array_equal(np.asarray(bcat["ID"]), np.asarray(Lp["ID"]))
r_ = np.array(bcat["MAG_AUTO_CALIB"], dtype="f8"); z_ = np.array(bcat["zphot_ANNz2"], dtype="f8")
logM_ = np.array(Lp["MASS_MED"], dtype="f8") + 0.15
ur_ = np.array(Lp["MAG_ABS_u"], dtype="f8") - np.array(Lp["MAG_ABS_r"], dtype="f8")
ra_ = np.array(bcat["RAJ2000"], dtype="f8"); dec_ = np.array(bcat["DECJ2000"], dtype="f8")
del bcat, Lp; HB.close(); HL.close(); del HB, HL

# ------------------------------------------------------------------ the kernel tables: the one change is the delta node set
NR = 2401
LNR = np.linspace(math.log(1e-3), math.log(60.0), NR); DLR = LNR[1] - LNR[0]
LNDU = np.linspace(math.log(1e-3), math.log(60.0), 1681); DLDU = LNDU[1] - LNDU[0]
if TABLE == "ko2":
    LND = LNDU
else:
    EPS0, RAT, EMIN = {1: (0.2, 1.02, 1e-4), 2: (0.3, 1.01, 1e-5)}[RUNG]
    eps = []; e_ = EPS0
    while e_ >= EMIN:
        eps.append(e_); e_ /= RAT
    eps = np.array(eps); extra = []
    for xe in (XE[13], XE[7], XE[4], XE[0]):
        extra += list(np.log(xe * (1 - eps))) + list(np.log(xe * (1 + eps)))
    extra = np.array(extra); extra = extra[(extra > LNDU[0]) & (extra < LNDU[-1])]
    allv = np.sort(np.concatenate([LNDU, extra])); keep = np.concatenate([[True], np.diff(allv) > 1e-12])
    LND = allv[keep]
    P(f"  graded delta nodes, rung {RUNG}: eps {EPS0} -> {EMIN} by {RAT} ({len(eps)} per side per edge); edges x_e "
      f"{', '.join(f'{v:.5f}' for v in (XE[13], XE[7], XE[4], XE[0]))}; nodes {len(LNDU)} uniform + {len(LND) - len(LNDU)} graded = {len(LND)}")
ND = len(LND)
XQ, WQ = np.polynomial.legendre.leggauss(48)
TH = (XQ + 1) * math.pi / 2; WTH = WQ * math.pi / 2
def Fenc(x, a0):
    g = e0 / x ** 2
    return math.pi * Qf(g, a0) / g
def m_band(r, delta, B, a0):
    """ko2.py's m_band, copied."""
    x1, x2 = BANDX[B]
    m = np.zeros_like(r)
    xb = np.minimum(x2, r - delta); okf = xb > x1
    if okf.any():
        m[okf] += Fenc(xb[okf], a0) - Fenc(x1, a0)
    lo = np.maximum(np.abs(r - delta), x1); hi = np.minimum(r + delta, x2); okp = hi > lo
    if okp.any():
        a, b = lo[okp][:, None], hi[okp][:, None]
        x = (a + b) / 2 - (b - a) / 2 * np.cos(TH)[None, :]
        jac = (b - a) / 2 * np.sin(TH)[None, :]
        arg = np.clip((x * x + delta * delta - r[okp][:, None] ** 2) / (2 * x * delta), -1.0, 1.0)
        phi = np.arccos(arg) / math.pi
        s = Sf(e0 / x ** 2, a0) / e0
        m[okp] += (2 * math.pi * x * s * phi * jac * WTH[None, :]).sum(1)
    return m
def build_tables():
    fn = os.path.join(CACHE, f"ko2_tables_{NR}x{ND}.npy")
    if os.path.exists(fn):
        return np.load(fn)
    T = np.zeros((NR, ND, 8)); r = np.exp(LNR)
    for jd, dl in enumerate(np.exp(LND)):
        for bi, B in enumerate((1, 2, 3, 4)):
            for fi, f in enumerate(FOOT):
                m = m_band(r, dl, B, A0[f])
                cum = np.concatenate([[0.0], np.cumsum((m[1:] + m[:-1]) * DLR)])
                T[:, jd, 2 * bi + fi] = cum - m
    np.save(fn, T)
    return T
TAB = build_tables(); TABF = TAB.reshape(NR * ND, 8)
P(f"kernel tables {NR} x {ND} x 8 ready  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
if TABLE == "graded":
    fko2 = os.path.join(CACHE0, "ko2", f"ko2_tables_{NR}x1681.npy")
    if os.path.exists(fko2):
        T2 = np.load(fko2, mmap_mode="r"); iu = np.searchsorted(LND, LNDU); assert np.allclose(LND[iu], LNDU, rtol=0, atol=1e-12)
        dev = float(np.max(np.abs(TAB[:, iu, :] - T2)) / np.max(np.abs(T2))); del T2
        check("KA-R1 the repaired table at KO2's uniform nodes equals KO2's table (1e-12 of the maximum)", dev <= 1e-12, f"max deviation {dev:.1e}")
    else:
        check("KA-R1 the repaired table at KO2's uniform nodes equals KO2's table (1e-12 of the maximum)", False, "KO2's table not built yet")

def dindex(delta):
    if TABLE == "ko2":                                               # ko2.py, copied
        t = np.clip((np.log(np.maximum(delta, 1e-300)) - LND[0]) / DLDU, 0.0, ND - 1 - 1e-9)
        j0 = t.astype(np.int64); return j0, t - j0
    lv = np.clip(np.log(np.maximum(delta, 1e-300)), LND[0], LND[-1])
    j0 = np.clip(np.searchsorted(LND, lv, side="right") - 1, 0, ND - 2)
    h = np.clip((lv - LND[j0]) / (LND[j0 + 1] - LND[j0]), 0.0, 1.0)
    return j0, h
def jlook(r, j0, h):
    t = np.clip((np.log(np.maximum(r, 1e-300)) - LNR[0]) / DLR, 0.0, NR - 1 - 1e-9)
    i0 = t.astype(np.int64); f = t - i0
    base = i0 * ND + j0
    w00 = (1 - f) * (1 - h); w10 = f * (1 - h); w01 = (1 - f) * h; w11 = f * h
    return TABF[base] * w00[:, None] + TABF[base + ND] * w10[:, None] + TABF[base + 1] * w01[:, None] + TABF[base + ND + 1] * w11[:, None]
def jpoint(r, delta):
    with np.errstate(divide="ignore", invalid="ignore"):
        v = np.where(r > delta, 2 * np.log(r / delta) - 1.0, 0.0)
    return v[:, None] * MC[None, :]
def kern_bins(REl, d, ell):
    delta = d / ell; j0, h = dindex(delta)
    r_prev = REl[:, 0] / ell
    J_prev = np.concatenate([jpoint(r_prev, delta), jlook(r_prev, j0, h)], axis=1)
    for b in range(NB):
        r_next = REl[:, b + 1] / ell
        J_next = np.concatenate([jpoint(r_next, delta), jlook(r_next, j0, h)], axis=1)
        den = r_prev ** 2 - r_next ** 2
        valid = den > 1e-12 * r_prev ** 2
        with np.errstate(divide="ignore", invalid="ignore"):
            K = np.where(valid[:, None], (e0 / math.pi) * (J_prev - J_next) / den[:, None], 0.0)
        yield b, K
        r_prev, J_prev = r_next, J_next

# ------------------------------------------------------------------ pool and classes (ko2.py, copied)
nb = (r_ < 20) & (z_ >= 0.02) & (z_ <= 0.8) & np.isfinite(logM_) & (logM_ > 7); inb = np.where(nb)[0]
xN = unitvec(ra_[inb], dec_[inb]); chiN = DC(z_[inb]); logMN = logM_[inb]; urN = ur_[inb]
ellN = np.sqrt(G * mgal_of(logMN) * Msun / e0) / Mpc
kp = np.ascontiguousarray(np.c_[ra_[inb], dec_[inb]]).view(np.dtype((np.void, 16))).ravel()
kl = np.ascontiguousarray(np.c_[ln["ra"], ln["dec"]]).view(np.dtype((np.void, 16))).ravel()
okp = np.argsort(kp, kind="stable"); pos_ = np.minimum(np.searchsorted(kp[okp], kl), len(kp) - 1)
selfN = np.where(kp[okp][pos_] == kl, okp[pos_], -1); assert np.all(selfN >= 0)
del kp, kl, okp, pos_
treeN = cKDTree(xN); xL = xN[selfN]
del r_, z_, logM_, ur_, ra_, dec_, nb
wl = WW[:, :NB].sum(1); THR = {}
for t in (0, 1):
    m = typ == t; o = np.argsort(logMs[m]); lv = logMs[m][o]; cw = np.cumsum(wl[m][o])
    v = float(lv[np.searchsorted(cw, 0.5 * cw[-1])]); THR[t] = 0.5 * (v + float(logMN[logMN > v].min()))
def class_of(logm, ur, giant_ok=True):
    t = (ur > 2.0).astype(np.int64); thr = np.where(t == 1, THR[1], THR[0]); c = 2 * t + (logm >= thr).astype(np.int64)
    return np.where(logm >= 11.0, 4, c) if giant_ok else c
GRP = class_of(logMN, urN)
P(f"  pool {len(inb):,}; thresholds late {THR[0]:.5f} early {THR[1]:.5f}  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")

def chunk_columns(ids, qx, qself, Px, Pchi, Pell, Pgrp, tree, wins):
    """ko2.py's chunk_columns, copied."""
    n = len(ids); out = {w: np.zeros((n, NB, 5, 2 * 5)) for w in wins}; npair = {w: 0 for w in wins}
    chord = 2 * np.sin(DMAX[ids] * (1 + zl[ids]) / chil[ids] / 2)
    lists = tree.query_ball_point(qx, r=chord)
    c = np.fromiter((len(x) for x in lists), dtype=np.int64, count=n); tot = int(c.sum())
    if tot == 0:
        return out, npair
    li = np.repeat(np.arange(n), c); j = np.fromiter((jj for x in lists for jj in x), dtype=np.int64, count=tot)
    del lists
    gl = ids[li]
    dchi = np.abs(Pchi[j] - chil[gl])
    keep = (j != qself[li]) & (dchi < max(wins))
    li, j, gl, dchi = li[keep], j[keep], gl[keep], dchi[keep]
    ch = np.linalg.norm(Px[j] - qx[li], axis=1)
    d = 2 * np.arcsin(np.minimum(ch / 2, 1.0)) * DA[gl]
    keep = (d >= DMIN) & (d < DMAX[gl])
    li, j, gl, dchi, d = li[keep], j[keep], gl[keep], dchi[keep], d[keep]
    if len(li) == 0:
        return out, npair
    Gk = li * 5 + Pgrp[j]
    order = np.argsort(Gk, kind="stable"); Gs = Gk[order]
    starts = np.concatenate([[0], np.flatnonzero(np.diff(Gs)) + 1]); gu = Gs[starts]; lu, cu = gu // 5, gu % 5
    wm = {w: (dchi < w)[order].astype(np.float64) for w in wins}
    for w in wins:
        npair[w] = int((dchi < w).sum())
    REl = RE[gl][order]; d_o = d[order]; ell_o = Pell[j][order]
    for b, K in kern_bins(REl, d_o, ell_o):
        for w in wins:
            out[w][lu, b, cu, :] += np.add.reduceat(K * wm[w][:, None], starts, axis=0)
    return out, npair

# ------------------------------------------------------------------ the pass (ko2.py's, both windows written)
X230F = [os.path.join(CACHE, f"ko2_X230_{f}.f32") for f in FOOT]; X115F = [os.path.join(CACHE, f"ko2_X115_{f}.f64") for f in FOOT]
perms = [np.random.default_rng(52 + s).permutation(NL) for s in range(NSHUF)]
XA = [open(fn + ".tmp", "wb") for fn in X230F]; XB = [open(fn + ".tmp", "wb") for fn in X115F]
npairs = {"real_230": 0, "real_115": 0, "shuf_230": 0}
CH = 1200
for c0 in range(0, NL, CH):
    ids = np.arange(c0, min(c0 + CH, NL))
    real, npr = chunk_columns(ids, xL[ids], selfN[ids], xN, chiN, ellN, GRP, treeN, (W_PRI, W_BR))
    npairs["real_230"] += npr[W_PRI]; npairs["real_115"] += npr[W_BR]
    sh = []
    for s in range(NSHUF):
        o, nps = chunk_columns(ids, xL[perms[s][ids]], selfN[perms[s][ids]], xN, chiN, ellN, GRP, treeN, (W_PRI, W_BR))
        sh.append(o); npairs["shuf_230"] += nps[W_PRI]
    X230 = real[W_PRI] - sum(o[W_PRI] for o in sh) / NSHUF
    X115 = real[W_BR] - sum(o[W_BR] for o in sh) / NSHUF
    for fi in range(NF):
        sel = slice(fi, 10, 2)
        XA[fi].write(np.ascontiguousarray(X230[..., sel].reshape(len(ids), NB, 25), dtype=np.float32).tobytes())
        XB[fi].write(np.ascontiguousarray(X115[..., sel].reshape(len(ids), NB, 25), dtype=np.float64).tobytes())
    if (c0 // CH) % 15 == 0:
        P(f"  lenses {c0 + len(ids):,} / {NL:,}; real 230 pairs {npairs['real_230']:,}  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
for fh in XA + XB: fh.close()
for fn in X230F + X115F: os.replace(fn + ".tmp", fn)
ok = npairs["real_230"] == 12818695 and npairs["real_115"] == 6405419 and abs(npairs["shuf_230"] / NSHUF - 13123491.0) < 0.5
check("KA-R0 (pairs) real 230 / 115 and shuffled-per-shuffle pair counts equal ko2.json's 12,818,695 / 6,405,419 / 13,123,491.0", ok,
      f"{npairs['real_230']:,} / {npairs['real_115']:,} / {npairs['shuf_230'] / NSHUF:,.1f}")
RES = dict(lane="KO3", part="columns", table=TAG, delta_nodes=int(ND), npairs=npairs, checks=CHK,
           runtime_s=time.time() - T0, cpu_s=time.process_time() - CPU0, peak_MB=mem())
P(f"done: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, peak {RES['peak_MB']:.0f} MB.  Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, f"ko3_columns_{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"ko3_columns_{TAG}.out"), "w").write("\n".join(OUT) + "\n")
