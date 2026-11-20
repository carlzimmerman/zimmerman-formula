#!/usr/bin/env python3
"""SLS2 (2026-11-20): RULE G (each galaxy carries its own law halo, halos add linearly) tested on the 140,810 hosted lenses.
Criteria FROZEN_CRITERIA.md (+ amendments if any). Run from this folder:  python3 sls2.py [--subset N] -> sls2.out, sls2.json
Reads the staged lensing arrays and the KiDS-bright catalogue; reuses SLS1's code (copied). No shear catalogue.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Footings never pooled."""
import os, sys, json, math, time, hashlib, glob
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "4"
import numpy as np
from scipy.integrate import quad
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline
from scipy.stats import chi2 as CH2
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
SLS1 = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search")
SUB = int(sys.argv[sys.argv.index("--subset") + 1]) if "--subset" in sys.argv else 0
TAG = f"sls2_subset{SUB}" if SUB else "sls2"
T0 = time.time(); OUT = []; RES = {}
import resource
def P(s=""):
    if "[" in str(s) and " s]" in str(s):
        s = f"{s} (max RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)"
    print(s, flush=True); OUT.append(str(s))
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
for f in ["FROZEN_CRITERIA.md"] + sorted(os.path.basename(x) for x in glob.glob(os.path.join(HERE, "AMENDMENT_*.md"))):
    P(f"{f} sha256 " + hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest())
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; kpc = Mpc / 1e3; c_SI = 2.998e8; H0_SI = 70e3 / Mpc
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOT = ("canonical", "alt"); NPAT = 50
COLS = np.arange(1, 15); HART = (NPAT - len(COLS) - 2) / (NPAT - 1); SIGF = 1.25
def mgal_of(lm): return 10 ** lm * (1 + 10 ** (-0.69 * lm + 6.63))
def DC(z, n=2048):                                                     # hostscan's convention (grid to max z of the input)
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c_SI / H0_SI) / Mpc
    return np.interp(z, zz, chi)
def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]

# ------------------------------------------------------------------ lenses
ln = np.load(os.path.join(DATA, "lr_lenses.npz")); PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
PR = np.load(os.path.join(SLS1, "sls1_lensprops.npz"))
NL = len(ln["z"]); I = np.arange(NL)
if SUB: I = np.sort(np.random.default_rng(1).choice(NL, SUB, replace=False))
n = len(I)
WG = PL["WG"][I]; WW = PL["WW"][I]; EDGES = PL["gbar_edges"]; NB = 15
patch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"][I]
zl = ln["z"][I]; chil = ln["chi"][I]; typ = ln["typ"][I]; lMs = ln["logM"][I]; Mg = ln["Mgal"][I] * Msun; lMb = np.log10(ln["Mgal"][I])
ur = PR["ur"][I]; catl = PR["cat_idx"][I]; NORTH = ln["dec"][I] > -15
DAl = chil / (1 + zl); RH = np.minimum(3.0, np.sqrt(G * Mg / 1e-15) / Mpc); chord = 2 * np.sin(RH / DAl / 2)

# ------------------------------------------------------------------ pool (as SLS1 / hostscan)
HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); b_ = HB[1].data
HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HL[1].data
r_ = np.array(b_["MAG_AUTO_CALIB"], "f8"); z_ = np.array(b_["zphot_ANNz2"], "f8")
lM_ = np.array(Lp["MASS_MED"], "f8") + 0.15; ra_ = np.array(b_["RAJ2000"], "f8"); dec_ = np.array(b_["DECJ2000"], "f8")
del b_, Lp; HB.close(); HL.close()
pool = (r_ < 20) & (z_ >= 0.02) & (z_ <= 0.8) & np.isfinite(lM_) & (lM_ > 7); ip = np.where(pool)[0]
xN = unitvec(ra_[ip], dec_[ip]); chiN = DC(z_[ip]); lMN = lM_[ip]; MbN = mgal_of(lMN) * Msun; tree = cKDTree(xN)
selfN = np.searchsorted(ip, catl); assert np.all(ip[selfN] == catl); xL = xN[selfN]
del r_, z_, lM_, ra_, dec_
P(f"pool {len(ip):,}; lenses {n:,}  [{time.time() - T0:.0f} s]")

def scan(Xc, i0, i1, selfmask, W=460.0):
    lists = tree.query_ball_point(Xc[i0:i1], r=chord[i0:i1])
    c = np.fromiter((len(x) for x in lists), np.int64, len(lists)); tot = int(c.sum())
    li = i0 + np.repeat(np.arange(len(c)), c); j = np.fromiter((jj for x in lists for jj in x), np.int64, tot)
    dc = np.abs(chiN[j] - chil[li]); keep = dc < W
    if selfmask: keep &= j != selfN[li]
    li, j, dc = li[keep], j[keep], dc[keep]
    s = 2 * np.arcsin(np.minimum(np.linalg.norm(xN[j] - Xc[li], axis=1) / 2, 1.0)) * DAl[li] * Mpc   # m physical
    return li, j, dc, s
CH = 250
# pass 0: hosts (log M*_j >= log M*_l + 0.3, |dchi| < 230, within R_h)
nhost = np.zeros(n, int); hlm = np.full(n, -np.inf); hs = np.full(n, np.nan)
for i0 in range(0, n, CH):
    li, j, dc, s = scan(xL, i0, min(i0 + CH, n), True)
    m = (lMN[j] >= lMs[li] + 0.3) & (dc < 230.0); li, j, s = li[m], j[m], s[m]
    np.add.at(nhost, li, 1)
    o = np.lexsort((-s, lMN[j]))                                        # last per lens = most massive (nearest on ties)
    li, j, s = li[o], j[o], s[o]; last = np.r_[li[1:] != li[:-1], True]
    hlm[li[last]] = lMN[j[last]]; hs[li[last]] = s[last]
HOSTED = nhost > 0; HF = ~HOSTED
P(f"hosted {int(HOSTED.sum()):,}, host-free {int(HF.sum()):,}  [{time.time() - T0:.0f} s]")
if not SUB:
    check("KA3 host counts 140,810 / 40,667", int(HOSTED.sum()) == 140810 and int(HF.sum()) == 40667, f"{int(HOSTED.sum()):,} / {int(HF.sum()):,}")
    hfref = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
    check("KA3b host-free set identical to hostscan.py", np.array_equal(hfref, HF), f"{int((hfref != HF).sum())} differ")
ratio = np.where(HOSTED, 10 ** (hlm - lMs), np.nan); hdist = np.where(HOSTED, hs / (RH * Mpc), np.nan)
LATE, EARLY = typ == 0, typ == 1
def tert(v, m):
    e = np.nanpercentile(v[m], [100 / 3, 200 / 3]); t = np.full(n, -1); t[m] = np.digitize(v[m], e); return t, e
RT = np.full(n, -1); DT = np.full(n, -1)
for tm in (LATE, EARLY):
    t, e = tert(ratio, HOSTED & tm); RT[HOSTED & tm] = t[HOSTED & tm]; P(f"  ratio tertile edges ({'early' if tm is EARLY else 'late'}): {e[0]:.2f}, {e[1]:.2f}")
    t, e = tert(hdist, HOSTED & tm); DT[HOSTED & tm] = t[HOSTED & tm]; P(f"  host distance / R_h tertile edges: {e[0]:.3f}, {e[1]:.3f}")
NH2 = (nhost >= 2).astype(int)

# ------------------------------------------------------------------ unit law object, offset tables (SLS1 code)
def Munit(x): return (1 + np.sqrt(1 + 4 * x * x)) / 2
def proj_cyl(rgrid, Mr, rho):
    lr = np.log(rgrid); dM = np.gradient(Mr, lr); out = np.empty(len(rho))
    for i, p in enumerate(rho):
        m = rgrid > p
        rr = np.concatenate([[p], rgrid[m]]); dd = np.concatenate([[np.interp(np.log(p), lr, dM)], dM[m]])
        out[i] = np.interp(np.log(p), lr, Mr) + np.trapz(dd * (1 - np.sqrt(np.maximum(0, 1 - (p / rr) ** 2))), np.log(rr))
    return out
XX = np.logspace(-5, 8, 5200); Xq = np.logspace(-4, 6.5, 1500)
mu_unit = proj_cyl(XX, Munit(XX), Xq); hX = mu_unit - 1.0; dhX = np.gradient(hX, Xq)
UG, WUG = np.polynomial.legendre.leggauss(96)
def h_of(X): return np.where(X < Xq[0], hX[0] * (X / Xq[0]) ** 2, np.exp(np.interp(np.log(np.maximum(X, Xq[0])), np.log(Xq), np.log(hX))))
def hp_of(X): return np.where(X < Xq[0], 2 * hX[0] * X / Xq[0] ** 2, np.exp(np.interp(np.log(np.maximum(X, Xq[0])), np.log(Xq), np.log(dhX))))
def mu_halo(rho_hat, s_hat):
    lo = np.abs(rho_hat - s_hat); hi = rho_hat + s_hat
    X = lo[:, None] + (hi - lo)[:, None] * (UG[None, :] + 1) / 2
    a = (X ** 2 + s_hat[:, None] ** 2 - rho_hat[:, None] ** 2) / (2 * X * s_hat[:, None])
    fr = np.arccos(np.clip(a, -1, 1)) / math.pi
    return np.where(rho_hat > s_hat, h_of(lo), 0.0) + ((hi - lo) / 2) * (fr * hp_of(X) * WUG[None, :]).sum(1)
# tables in (u = ln(rho_hat / s_hat), y = ln s_hat): the kink at rho = s lies on the grid line u = 0
GU = np.linspace(-14.0, 18.0, 4097); DGU = GU[1] - GU[0]
GS = np.linspace(math.log(1e-4), math.log(1e6), 2400); DGS = GS[1] - GS[0]
UUg, SSg = np.meshgrid(GU, GS, indexing="ij")
RRv = np.exp(UUg + SSg).ravel(); SSv = np.exp(SSg).ravel()
MUH = np.concatenate([mu_halo(RRv[k:k + 10000], SSv[k:k + 10000]) for k in range(0, RRv.size, 10000)]).reshape(UUg.shape)
del UUg, SSg, RRv, SSv
GST = np.linspace(math.log(1e-3), math.log(1e5), 160); DGST = GST[1] - GST[0]
XT = np.logspace(-5, 6.5, 1400); XTm = np.sqrt(XT[1:] * XT[:-1])
def Mh(r): return (np.sqrt(1 + 4 * r * r) - 1) / 2
def htrunc(t):
    h = np.empty(len(XT))
    for i, X in enumerate(XT):
        if X >= t: h[i] = Mh(t); continue
        rr = np.exp(np.linspace(math.log(X), math.log(t), 300)); dm = 2 * rr / np.sqrt(1 + 4 * rr * rr)
        h[i] = Mh(X) + np.trapz(dm * (1 - np.sqrt(np.maximum(0, 1 - (X / rr) ** 2))) * rr, np.log(rr))
    return h
MUT = np.zeros((len(GU), len(GST)))
for k, sv in enumerate(np.exp(GST)):
    ht = htrunc(sv); dht = np.diff(ht); rho = np.exp(GU) * sv
    a = (XTm[None, :] ** 2 + sv ** 2 - rho[:, None] ** 2) / (2 * XTm[None, :] * sv)
    MUT[:, k] = (np.arccos(np.clip(a, -1, 1)) / math.pi * dht[None, :]).sum(1) + np.where(rho > sv + XT[0], ht[0], 0)
P(f"offset tables done  [{time.time() - T0:.0f} s]")
def interp2(T, x, y, y0, dy):
    """bilinear in (u = x - y, y); x = ln rho_hat, y = ln s_hat."""
    fx = (x - y - GU[0]) / DGU; ix = np.clip(np.floor(fx).astype(np.int64), 0, T.shape[0] - 2); tx = np.clip(fx - ix, 0, 1)
    fy = (y - y0) / dy; iy = np.clip(np.floor(fy).astype(np.int64), 0, T.shape[1] - 2); ty = np.clip(fy - iy, 0, 1)
    return (T[ix, iy] * (1 - tx) * (1 - ty) + T[ix + 1, iy] * tx * (1 - ty) + T[ix, iy + 1] * (1 - tx) * ty + T[ix + 1, iy + 1] * tx * ty)
RE = np.minimum(np.sqrt(G * Mg[:, None] / EDGES[None, :]), 3 * Mpc)              # (n, 16) edge radii, descending
R1 = RE[:, 1:]; R2 = RE[:, :-1]; OKB = R2 > R1
AREA = math.pi * (R2 ** 2 - R1 ** 2)
UG4, WG4 = np.polynomial.legendre.leggauss(6)
LRE = np.log(RE); LNODE = (LRE[:, 1:, None] + (LRE[:, :-1] - LRE[:, 1:])[:, :, None] * (UG4[None, None, :] + 1) / 2)   # (n, 15, 6)
def pair_cells(li, Mj, s, a0, trunc=False):
    """per-pair cell contributions (P, 15) of the offset law object (point + halo), 4 G DeltaSigma annulus means.
    Point part exact; halo: mu from the table at the edges and 2 int mu dln(rho) by 6-node Gauss-Legendre per bin."""
    T, y0, dy = (MUT, GST[0], DGST) if trunc else (MUH, GS[0], DGS)
    lrM = 0.5 * np.log(G * Mj / a0); ys = np.log(s) - lrM
    mue = interp2(T, LRE[li] - lrM[:, None], ys[:, None] * np.ones((1, 16)), y0, dy)
    mun = interp2(T, LNODE[li] - lrM[:, None, None], ys[:, None, None] * np.ones((1, 15, 6)), y0, dy)
    integ = 0.5 * (LRE[li][:, :-1] - LRE[li][:, 1:]) * (mun * WG4).sum(-1)
    v = mue[:, 1:] - mue[:, :-1] + 2 * integ
    lr = LRE[li] - np.log(s)[:, None]; mp = (lr > 0).astype(float); Qp = np.maximum(lr, 0)
    v = v + mp[:, 1:] - mp[:, :-1] + 2 * (Qp[:, :-1] - Qp[:, 1:])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(OKB[li], 4 * G * Mj[:, None] * v / AREA[li], 0.0)

# KA1: table cell vs direct quadrature for 1,000 random configurations
rng = np.random.default_rng(11); errs = []
for _ in range(1000):
    i = rng.integers(n); Mj = 10 ** rng.uniform(8.5, 11.5) * Msun; s = 10 ** rng.uniform(math.log10(5), math.log10(RH[i] * 1e3)) * kpc
    tab = pair_cells(np.array([i]), np.array([Mj]), np.array([s]), A0["canonical"])[0]
    rM = math.sqrt(G * Mj / A0["canonical"]); rho = np.exp(np.linspace(math.log(5 * kpc), math.log(3.1 * Mpc), 3000))
    mu = Mj * mu_halo(rho / rM, np.full(len(rho), s / rM))                 # halo by quadrature; point part analytic
    Ic = np.concatenate([[0], np.cumsum(0.5 * (mu[1:] + mu[:-1]) * np.diff(np.log(rho)))])
    m1, m2 = np.interp(np.log(R1[i]), np.log(rho), mu) + Mj * (R1[i] > s), np.interp(np.log(R2[i]), np.log(rho), mu) + Mj * (R2[i] > s)
    i1 = np.interp(np.log(R1[i]), np.log(rho), Ic) + Mj * np.maximum(np.log(R1[i] / s), 0)
    i2 = np.interp(np.log(R2[i]), np.log(rho), Ic) + Mj * np.maximum(np.log(R2[i] / s), 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(OKB[i], 4 * G * (m1 - m2 + 2 * (i2 - i1)) / AREA[i], 0)
    errs.append(np.max(np.abs(tab - d)) / max(np.max(np.abs(d)), 1e-30))
errs = np.array(errs)
check("KA1 table vs direct (median < 1e-3, 99th pct < 1e-2)", np.median(errs) < 1e-3 and np.percentile(errs, 99) < 1e-2,
      f"median {np.median(errs):.1e}, 99th {np.percentile(errs, 99):.1e}")

# ------------------------------------------------------------------ partners and the neighbour sums
part = np.zeros((2, n), np.int64); rgp = np.random.default_rng(20261120)
for t in (0, 1):
    it = np.where(typ == t)[0]; ch = chil[it]
    for d in range(2):
        cand = it[rgp.integers(len(it), size=len(it))]
        bad = np.abs(chil[cand] - ch) <= 500.0
        while bad.any():
            cand[bad] = it[rgp.integers(len(it), size=int(bad.sum()))]; bad = np.abs(chil[cand] - ch) <= 500.0
        part[d, it] = cand
VAR = [("canonical", 230.0, False), ("canonical", 460.0, False), ("canonical", 230.0, True),
       ("alt", 230.0, False), ("alt", 460.0, False), ("alt", 230.0, True)]
ACC = np.zeros((len(VAR), n, NB))
# group key for bracket (b): type x log M_b 0.2 x z 0.1 x class cell (host-free / ratio t x dist t x nhost 2+) x N/S
ccell = np.where(HOSTED, 1 + RT * 6 + DT * 2 + NH2, 0)
gkey = (((typ * 11 + np.clip(np.floor((lMb - 9.0) / 0.2).astype(int), 0, 10)) * 4 + np.clip(np.floor((zl - 0.1) / 0.1).astype(int), 0, 3)) * 19 + ccell) * 2 + NORTH
NG = 2 * 11 * 4 * 19 * 2; Ng = np.bincount(gkey, minlength=NG)
RHO = np.logspace(np.log10(2.0), np.log10(3000.0), 90) * kpc; LRH = np.log(RHO); SE = np.concatenate([[0.0], RHO])
HPT = {230.0: np.zeros((NG, len(RHO))), 460.0: np.zeros((NG, len(RHO)))}
npairs = {}
for sname, Xc, wsign, selfm in (("real", xL, 1.0, True), ("bg1", xL[part[0]], -0.5, False), ("bg2", xL[part[1]], -0.5, False)):
    npairs[sname] = 0
    for i0 in range(0, n, CH):
        li, j, dc, s = scan(Xc, i0, min(i0 + CH, n), selfm)
        npairs[sname] += int((dc < 230).sum())
        Mj = MbN[j]
        for k, (f, W, tr) in enumerate(VAR):
            m = dc < W
            c = pair_cells(li[m], Mj[m], s[m], A0[f], trunc=tr) * wsign
            for kk in range(NB):
                ACC[k, :, kk] += np.bincount(li[m], weights=c[:, kk], minlength=n)
        for W in (230.0, 460.0):
            m = dc < W; sb = np.clip(np.searchsorted(SE, s[m], side="right") - 1, 0, len(RHO) - 1)
            HPT[W] += wsign * np.bincount(gkey[li[m]] * len(RHO) + sb, weights=Mj[m], minlength=NG * len(RHO)).reshape(NG, len(RHO))
    P(f"  {sname}: {npairs[sname]:,} pairs at |dchi| < 230  [{time.time() - T0:.0f} s]")
P(f"neighbour sums done  [{time.time() - T0:.0f} s]")

# flux-limit factor F_a (SLS1's)
NB1 = np.load(os.path.join(SLS1, "sls1_nb.npz"))
lmg = np.linspace(7.0, 12.5, 2000); xg = 10 ** (lmg - 10.66)
phi = math.log(10) * np.exp(-xg) * (3.96e-3 * xg ** 0.65 + 0.79e-3 * xg ** -0.47); mbg = mgal_of(lmg)
mlim_l = np.interp(zl, 0.5 * (NB1["zb"][1:] + NB1["zb"][:-1]), NB1["mlim"])
tot_ = np.trapz(np.sqrt(mbg) * phi, lmg)
Fa_tab = np.array([tot_ / np.trapz(np.where(lmg >= m, np.sqrt(mbg) * phi, 0), lmg) for m in np.linspace(7, 12, 501)])
F_a = np.interp(mlim_l, np.linspace(7, 12, 501), Fa_tab)

# ------------------------------------------------------------------ bracket (b), group level (SLS1 code)
RR = np.logspace(np.log10(1e-2 * kpc), np.log10(1e7 * kpc), 3000)
def law_dyn(Mb_r, a0):
    gN = G * Mb_r / RR ** 2; ag = np.abs(gN)
    return np.sign(gN) * (ag + np.sqrt(ag * ag + 4 * ag * a0)) / 2 * RR ** 2 / G
RHOF = np.exp(np.linspace(LRH[0], LRH[-1], 16 * (len(RHO) - 1) + 1)); LRF = np.log(RHOF)
def cells_from_mu(mu, which):
    mu = CubicSpline(LRH, mu, axis=1)(LRF)
    Icum = np.concatenate([np.zeros((mu.shape[0], 1)), np.cumsum(0.5 * (mu[:, 1:] + mu[:, :-1]) * np.diff(LRF)[None, :], 1)], 1)
    out = np.zeros((n, NB))
    for g in np.unique(which):
        ii = np.where(which == g)[0]
        a1, a2 = np.log(np.clip(R1[ii], RHO[0], RHO[-1])), np.log(np.clip(R2[ii], RHO[0], RHO[-1]))
        m1, m2 = np.interp(a1, LRF, mu[g]), np.interp(a2, LRF, mu[g]); i1, i2 = np.interp(a1, LRF, Icum[g]), np.interp(a2, LRF, Icum[g])
        with np.errstate(divide="ignore", invalid="ignore"):
            out[ii] = np.where(OKB[ii], 4 * G * (m1 - m2 + 2 * (i2 - i1)) / AREA[ii], 0.0)
    return out
Mmed = np.array([np.median(Mg[gkey == g]) if Ng[g] else 0 for g in range(NG)])
BC = {}
for f in FOOT:
    lone = {}
    for W in (230.0, 460.0):
        mub = np.zeros((NG, len(RHO)))
        pt = np.cumsum(HPT[W], 1) / np.maximum(Ng, 1)[:, None]
        for g in np.where(Ng > 0)[0]:
            Mnb = 0.544 * np.interp(np.log(RR), LRH, pt[g]); Mnb[RR < RHO[0]] *= (RR[RR < RHO[0]] / RHO[0]) ** 2
            if g not in lone: lone[g] = proj_cyl(RR, law_dyn(np.full(len(RR), Mmed[g]), A0[f]), RHO)
            mub[g] = proj_cyl(RR, law_dyn(Mmed[g] + Mnb, A0[f]), RHO) - lone[g]
        BC[(f, W)] = cells_from_mu(mub, gkey)
    P(f"  bracket (b) {f} done  [{time.time() - T0:.0f} s]")
del HPT

# ------------------------------------------------------------------ law cells (ILC1 projection)
XG, WGL = np.polynomial.legendre.leggauss(24); R3 = (3.0 * Mpc) ** 2
def law_profile():
    dm = lambda x: 2 * x / math.sqrt(1 + 4 * x * x); Xs = np.logspace(-3, 3.5, 400); out = []
    for X in Xs:
        sig = quad(lambda u: dm(math.sqrt(X * X + u * u)) / (2 * math.pi * (X * X + u * u)), 0, np.inf, limit=400)[0]
        inner = (math.sqrt(1 + 4 * X * X) - 1) / 2
        outer = quad(lambda x: dm(x) * (1 - math.sqrt(1 - X * X / (x * x))), X, np.inf, limit=400)[0]
        out.append(4 * ((1.0 + inner + outer) / (math.pi * X * X) - sig))
    return Xs, np.array(out)
LX, LF = law_profile()
def law_cells(a0):
    t_lo = G * Mg[:, None] / EDGES[None, 1:]; t_hi = np.minimum(G * Mg[:, None] / EDGES[None, :-1], R3); ok = t_hi > t_lo
    R = np.sqrt(np.where(ok[..., None], t_lo[..., None] + (t_hi - t_lo)[..., None] * (XG + 1) / 2, 1.0))
    f = a0 * np.exp(np.interp(np.log(R / np.sqrt(G * Mg / a0)[:, None, None]), np.log(LX), np.log(LF)))
    return np.where(ok, (f * WGL).sum(-1) / 2, 0.0)
LAW = {f: law_cells(A0[f]) for f in FOOT}
P(f"law cells done  [{time.time() - T0:.0f} s]")

# ------------------------------------------------------------------ stacking machinery
class Stack:
    """per-patch sums of data and any number of model vectors for one class (bins 1-14)."""
    def __init__(self, mask, w=None, WGx=None):
        WGx = WG if WGx is None else WGx; w = np.ones(n) if w is None else w
        self.mask = mask; self.pm = patch[mask]; self.ww = (w[:, None] * WW)[mask][:, COLS]
        self.Sw = self.bc(self.ww); self.tw = self.Sw.sum(0)
        Sg = self.bc((w[:, None] * WGx)[mask][:, COLS]); tg = Sg.sum(0)
        self.D = 4 * G * tg / self.tw
        with np.errstate(invalid="ignore", divide="ignore"):
            self.Dl = 4 * G * (tg - Sg) / (self.tw - self.Sw)
        C = (NPAT - 1) / NPAT * (self.Dl - self.Dl.mean(0)).T @ (self.Dl - self.Dl.mean(0))
        self.Ci = np.linalg.inv(C) * HART; self.N = int(mask.sum())
    def bc(self, a): return np.stack([np.bincount(self.pm, weights=a[:, k], minlength=NPAT) for k in range(a.shape[1])], 1)
    def model(self, cell):
        Sm = self.bc(self.ww * cell[self.mask][:, COLS]); tm = Sm.sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return tm / self.tw, (tm - Sm) / (self.tw - self.Sw)
    def fit(self, cell):
        M, Ml = self.model(cell); Ci = self.Ci
        A = float(M @ Ci @ self.D / (M @ Ci @ M)); r = self.D - A * M
        Al = np.einsum("pk,kj,pj->p", Ml, Ci, self.Dl) / np.einsum("pk,kj,pj->p", Ml, Ci, Ml)
        ro = r[:6]; Co = np.linalg.inv(np.linalg.inv(Ci / HART)[:6, :6]) * ((NPAT - 6 - 2) / (NPAT - 1))
        return dict(A=A, s=float(1 / math.sqrt(M @ Ci @ M)), chi2=float(r @ Ci @ r), chi2o=float(ro @ Co @ ro), Al=Al, M=M, Ml=Ml,
                    ratio=self.D / (A * M))
    def chi2_fixed(self, cell, A):
        M, _ = self.model(cell); r = self.D - A * M; return float(r @ self.Ci @ r)
def jks(x): x = np.asarray(x); return float(math.sqrt((NPAT - 1) / NPAT * ((x - x.mean()) ** 2).sum()))
def pval(c2, dof): return float(CH2.sf(c2 / SIGF ** 2, dof))
def reweight(sub, parent, key):
    K = int(key.max()) + 1; w = np.zeros(n)
    ht = np.bincount(key[parent], minlength=K).astype(float); hs = np.bincount(key[sub], minlength=K).astype(float)
    r = np.where(hs > 0, ht / np.maximum(hs, 1) * hs.sum() / ht.sum(), 0); w[sub] = r[key[sub]]; return w
MKEY = (np.clip(np.floor((lMb - 9.0) / 0.2).astype(int), 0, 12) * 20 + np.clip(np.floor((zl - 0.1) / 0.05).astype(int), 0, 19)) * 12 + np.clip(np.floor((ur - 0.8) / 0.3).astype(int), 0, 11)

# ------------------------------------------------------------------ grading
def models(f, Wv=230.0, tr=False, corr=False, acc=None):
    k = [i for i, v in enumerate(VAR) if v == (f, Wv, tr)][0]
    a = (ACC[k] if acc is None else acc) * (F_a[:, None] if corr else 1.0)
    b = BC[(f, Wv if not tr else 230.0)]
    L = LAW[f]
    return dict(L=L, G=L + a, T=L + b - 0.20 * (a - b), a=a, b=b)
def sfit(st, mod, Aref, Aref_l):
    """s with data = A_ref [L + b + s (a - b)], A_ref from the host-free class in the same jackknife realisation."""
    m0, m0l = st.model(mod["L"] + mod["b"]); dm, dml = st.model(mod["a"] - mod["b"]); Ci = st.Ci
    s = float(dm @ Ci @ (st.D - Aref * m0) / (Aref * dm @ Ci @ dm))
    sl = np.einsum("pk,kj,pj->p", dml, Ci, st.Dl - Aref_l[:, None] * m0l) / (Aref_l * np.einsum("pk,kj,pj->p", dml, Ci, dml))
    return s, jks(sl) * SIGF, sl
def s_free(st, mod):
    """POST HOC side row: A and s both free on the hosted class: D = A m0 + B dm, s = B / A."""
    m0, m0l = st.model(mod["L"] + mod["b"]); dm, dml = st.model(mod["a"] - mod["b"]); Ci = st.Ci
    def solve(D, a, b):
        X = np.stack([a, b], 1); p = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ D); return p[1] / p[0]
    s = solve(st.D, m0, dm); sl = np.array([solve(st.Dl[p], m0l[p], dml[p]) for p in range(NPAT)])
    return float(s), jks(sl) * SIGF
TYPES = (("late", LATE), ("early", EARLY))
def run_variant(f, Wv=230.0, tr=False, corr=False, rw=False, label="primary", acc=None, verbose=True, subclasses=True):
    mod = models(f, Wv, tr, corr, acc); out = {}
    for tn, tm in TYPES:
        hfS = Stack(HF & tm); ref = {X: hfS.fit(mod[X]) for X in ("L", "G", "T")}
        w = reweight(HOSTED & tm, HF & tm, MKEY) if rw else None
        hoS = Stack(HOSTED & tm, w=w)
        res = {X: hoS.fit(mod[X]) for X in ("L", "G", "T")}
        s, ss, sl = sfit(hoS, mod, ref["G"]["A"], ref["G"]["Al"])
        lev = res["G"]["A"] - ref["G"]["A"]; levs = jks(res["G"]["Al"] - ref["G"]["Al"]) * SIGF
        cfix = {X: hoS.chi2_fixed(mod[X], ref[X]["A"]) for X in ("L", "G", "T")}
        out[tn] = dict(N=hoS.N, ref={X: (ref[X]["A"], ref[X]["s"] * SIGF, ref[X]["chi2"]) for X in ref},
                       A={X: (res[X]["A"], res[X]["s"] * SIGF, res[X]["chi2"], res[X]["chi2o"]) for X in res},
                       s=(s, ss), level=(lev, levs), chi2fix=cfix, ratioG=res["G"]["ratio"].tolist(), pG=pval(res["G"]["chi2"], 13),
                       pGo=pval(res["G"]["chi2o"], 6))
        if label == "primary":
            sf, sfs = s_free(hoS, mod); out[tn]["s_free"] = (sf, sfs)
            P(f"      POST HOC (A2) {tn}: A and s both free on the hosted class: s {sf:+.3f} +- {sfs:.3f}")
        if verbose:
            P(f"  [{label}] {f} {tn:5s} hosted N {hoS.N:,} | host-free ref A_L {ref['L']['A']:.3f} A_G {ref['G']['A']:.3f}+-{ref['G']['s'] * SIGF:.3f} A_T {ref['T']['A']:.3f}")
            for X in ("L", "G", "T"):
                P(f"      {X}: A {res[X]['A']:.3f} +- {res[X]['s'] * SIGF:.3f}  chi2 {res[X]['chi2']:.1f}/13 (p {pval(res[X]['chi2'], 13):.3g})  outer 1-6 chi2 {res[X]['chi2o']:.1f}/6 (p {pval(res[X]['chi2o'], 6):.3g})  | chi2 at fixed A_ref {cfix[X]:.1f}")
            P(f"      level A_G hosted - host-free {lev:+.3f} +- {levs:.3f} ({lev / levs:+.2f} sigma); s {s:+.3f} +- {ss:.3f}"
              f" (vs 1: {(s - 1) / ss:+.2f}, vs 0: {s / ss:+.2f}, vs -0.2: {(s + 0.2) / ss:+.2f} sigma)")
            P("      per-bin data/(A_G G) bins 1-14: " + " ".join(f"{x:.2f}" for x in res["G"]["ratio"]))
        if subclasses and verbose:
            subs = [("ratio t", RT, (0, 1, 2)), ("dist t", DT, (0, 1, 2)), ("nhost 2+", NH2, (0, 1)), ("north", NORTH.astype(int), (0, 1))]
            for nm, var, vals in subs:
                for v in vals:
                    sub = HOSTED & tm & (var == v); w = reweight(sub, HOSTED & tm, MKEY); st = Stack(sub, w=w)
                    rG = st.fit(mod["G"]); rL = st.fit(mod["L"]); s_, ss_, _ = sfit(st, mod, ref["G"]["A"], ref["G"]["Al"])
                    out[f"{tn}|{nm}|{v}"] = dict(N=st.N, AL=rL["A"], AG=rG["A"], sG=rG["s"] * SIGF, chi2G=rG["chi2"], s=s_, ss=ss_)
                    P(f"      sub {nm} = {v}: N {st.N:,}  A_L {rL['A']:.3f}  A_G {rG['A']:.3f}+-{rG['s'] * SIGF:.3f} chi2 {rG['chi2']:.1f}  s {s_:+.3f}+-{ss_:.3f}")
                if nm == "north":
                    for v in (0, 1):
                        st = Stack(HF & tm & (NORTH.astype(int) == v)); r = st.fit(mod["G"])
                        P(f"      host-free ref {('S', 'N')[v]}: N {st.N:,} A_G {r['A']:.3f}+-{r['s'] * SIGF:.3f}")
    sw = np.array([1 / out[t]["s"][1] ** 2 for t in ("late", "early")]); sv = np.array([out[t]["s"][0] for t in ("late", "early")])
    sm = float((sw * sv).sum() / sw.sum()); sms = float(1 / math.sqrt(sw.sum()))
    out["s_mean"] = (sm, sms)
    if verbose:
        P(f"  [{label}] {f}: weighted-mean s {sm:+.3f} +- {sms:.3f}  (vs 1 {(sm - 1) / sms:+.2f}, vs 0 {sm / sms:+.2f}, vs -0.2 {(sm + 0.2) / sms:+.2f} sigma)")
    return out
P(f"\n== PRIMARY (W 230, uncorrected, untruncated)  [{time.time() - T0:.0f} s]")
PRI = {f: run_variant(f) for f in FOOT}
check("KA2 host-free early A_G reproduces SLS1 (1.500 / 1.367 within 0.05)",
      abs(PRI["canonical"]["early"]["ref"]["G"][0] - 1.500) < 0.05 and abs(PRI["alt"]["early"]["ref"]["G"][0] - 1.367) < 0.05,
      f"{PRI['canonical']['early']['ref']['G'][0]:.3f} / {PRI['alt']['early']['ref']['G'][0]:.3f}") if not SUB else None
P(f"\n== BRACKETS (side rows)  [{time.time() - T0:.0f} s]")
SIDE = {}
for f in FOOT:
    for lab, kw in (("W460", dict(Wv=460.0)), ("flux-corrected", dict(corr=True)), ("truncated at s", dict(tr=True)), ("reweighted to host-free", dict(rw=True))):
        SIDE[(f, lab)] = run_variant(f, label=lab, subclasses=False, **kw)

# ------------------------------------------------------------------ mutation arms
P(f"\n== MUTATIONS  [{time.time() - T0:.0f} s]")
MU = {}
for f in FOOT:
    def delta(acc):
        mod = models(f, acc=acc); d = 0
        for tn, tm in TYPES:
            hfS = Stack(HF & tm); rL, rG = hfS.fit(mod["L"]), hfS.fit(mod["G"]); hoS = Stack(HOSTED & tm)
            d += hoS.chi2_fixed(mod["G"], rG["A"]) - hoS.chi2_fixed(mod["L"], rL["A"])
        return d
    k0 = [i for i, v in enumerate(VAR) if v == (f, 230.0, False)][0]
    real = delta(None); sw = []
    for sd in range(10):
        rg = np.random.default_rng(500 + sd); perm = np.arange(n); key = typ * 10 ** 6 + MKEY
        perm[np.argsort(key, kind="stable")] = np.lexsort((rg.random(n), key))
        sw.append(delta(ACC[k0][perm]))
    sw = np.array(sw)
    if real < 0:
        check(f"MU-SWAP {f}: real Delta chi2 below every swap", real < sw.min(), f"real {real:+.1f}, swaps {sw.min():+.1f} to {sw.max():+.1f}")
    else:
        P(f"  MU-SWAP {f}: NOT APPLICABLE (real Delta chi2 {real:+.1f} >= 0); swaps {sw.min():+.1f} to {sw.max():+.1f}")
    MU[f] = dict(real=real, swaps=sw.tolist())
    mod = models(f)
    for tn, tm in TYPES:
        hfS = Stack(HF & tm); ref = hfS.fit(mod["G"]); hoS = Stack(HOSTED & tm); best = hoS.fit(mod["G"])
        plant = mod["L"] + mod["b"] + 0.5 * (mod["a"] - mod["b"])
        WGp = WG.copy(); m = HOSTED & tm
        WGp[m] = WG[m] - WW[m] * best["A"] * mod["G"][m] / (4 * G) + WW[m] * ref["A"] * plant[m] / (4 * G)
        stp = Stack(m, WGx=WGp); sp, sps, _ = sfit(stp, mod, ref["A"], ref["Al"])
        P(f"  MU-PLANT as frozen (residual about the free-amplitude G fit) {f} {tn}: {sp:+.3f} +- {sps:.3f}  (A2: not a valid recovery test)")
        # A2 (i): residual about the s-fit model at fixed A_ref (exact linear bookkeeping check)
        s0, _, _ = sfit(hoS, mod, ref["A"], ref["Al"])
        base = mod["L"] + mod["b"] + s0 * (mod["a"] - mod["b"])
        WGq = WG.copy(); WGq[m] = WG[m] - WW[m] * ref["A"] * base[m] / (4 * G) + WW[m] * ref["A"] * plant[m] / (4 * G)
        sq, sqs, _ = sfit(Stack(m, WGx=WGq), mod, ref["A"], ref["Al"])
        check(f"MU-PLANT-A2i {f} {tn}: s_p 0.5 recovered (residual about the s fit)", abs(sq - 0.5) < 2 * sqs, f"{sq:+.4f} +- {sqs:.3f}")
        # A2 (ii): noise plant: D = A_ref m_plant + Gaussian noise with the class covariance x 1.5625, 300 draws
        m0, _ = hoS.model(mod["L"] + mod["b"]); dmv, _ = hoS.model(mod["a"] - mod["b"]); mp, _ = hoS.model(plant)
        C = np.linalg.inv(hoS.Ci / HART) * SIGF ** 2; rgn = np.random.default_rng(77)
        Dn = ref["A"] * mp[None, :] + rgn.multivariate_normal(np.zeros(len(COLS)), C, 300)
        sn = (Dn - ref["A"] * m0[None, :]) @ hoS.Ci @ dmv / (ref["A"] * dmv @ hoS.Ci @ dmv)
        ok = abs(sn.mean() - 0.5) < 0.5 * sps and 0.6 <= sn.std() / sps <= 1.5
        check(f"MU-PLANT-A2ii {f} {tn}: noise plant mean / scatter", ok, f"mean {sn.mean():+.3f}, scatter {sn.std():.3f} vs quoted sigma {sps:.3f}")

# ------------------------------------------------------------------ verdicts
P("\n== VERDICTS")
for f in FOOT:
    o = PRI[f]; sm, sms = o["s_mean"]
    base_ok = all(v for k, v in CHK.items() if not k.startswith("MU-SWAP") or True)
    lev_z = {t: o[t]["level"][0] / o[t]["level"][1] for t in ("late", "early")}
    pG = {t: o[t]["pG"] for t in ("late", "early")}
    if not all(CHK.values()): w = "NO VERDICT"
    elif sms > 0.5 and all(o[t]["level"][1] > 0.25 for t in ("late", "early")): w = "NO POWER"
    elif any(abs(z) > 3 for z in lev_z.values()) or any(p < 0.001 for p in pG.values()) or abs(sm - 1) > 3 * sms: w = "RULE G FAILS"
    elif all(abs(z) < 2 for z in lev_z.values()) and all(p >= 0.01 for p in pG.values()) and abs(sm - 1) < 2 * sms: w = "RULE G HOLDS ON HOSTED LENSES"
    else: w = "PARTLY"
    P(f"  {f}: {w}  (level z late {lev_z['late']:+.2f}, early {lev_z['early']:+.2f}; shape p late {pG['late']:.3g}, early {pG['early']:.3g}; "
      f"s {sm:+.3f} +- {sms:.3f})")
    for t in ("late", "early"):
        c = o[t]["chi2fix"]
        P(f"    {t}: chi2 at fixed A_ref  L {c['L']:.1f}  G {c['G']:.1f}  T {c['T']:.1f}  (G - L {c['G'] - c['L']:+.1f}, G - T {c['G'] - c['T']:+.1f})")
    RES[f] = dict(verdict=w, primary=o)
RES["checks"] = CHK; RES["mutation"] = MU; RES["npairs"] = npairs
RES["side"] = {f"{k[0]}|{k[1]}": v for k, v in SIDE.items()}
P(f"\nall checks pass: {all(CHK.values())}   [{time.time() - T0:.0f} s]")
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else float(o))
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
