#!/usr/bin/env python3
"""K3B1 POST HOC diagnostics P1-P3 (AMENDMENTS.md A1; reported, never graded).

P1  KA-K5a with the independent kernel at 48 radial x 48 azimuthal nodes (run with K3B1_NR=48 K3B1_NT=48 for the P1 part).
P2  G1 with fresh seeds 350000 + k, K = 2,000: mean pull of every amplitude, primary and B1, both footings.
P3  400 further lenses (default_rng(7302), 200 late + 200 early, none of route ii-b's 40): neighbour columns with the
    independent kernel and with KO2's table kernel on the same pairs; the change in the normal equations, scaled by type,
    and the shift of R_ext(t); error by 200 bootstrap resamples within type.
The kernel, pool and pair code is copied verbatim from k3b1_columns.py (route ii-b); the fit machinery from k3b1_calib.py
(itself copied from ko2.py); KO2's table interpolation from ko2.py (jlook / dindex / jpoint / kern_bins).

Run:  KO2_CACHE=<cache dir> K3B1_NR=48 K3B1_NT=48 python3 -I -B k3b1_posthoc.py p1
      KO2_CACHE=<cache dir> python3 -I -B k3b1_posthoc.py p2
      KO2_CACHE=<cache dir> python3 -I -B k3b1_posthoc.py p3          -> k3b1_posthoc_<part>.json / .out

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
PART = sys.argv[1]
import json, math, time
import numpy as np
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
KO2J = os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type", "ko2.json")
CACHE = os.environ.get("KO2_CACHE", "")
if not CACHE:
    sys.exit("set KO2_CACHE")
MUT = False
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

GN = 6.674e-11; MSUN = 1.989e30; MPC = 3.0857e22; CL = 2.998e8; H0 = 70e3 / MPC
AZ = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FT = ["canonical", "alt"]
NBIN = 13; NSH = 5; WINS = (230.0, 115.0)
KO2 = json.load(open(KO2J))

def Dl(g, a0): return 0.5 * g + np.sqrt(0.25 * g * g + g * a0)
def Ql(g, a0): return 0.5 * g + 0.5 * np.sqrt(g * (g + 4.0 * a0)) + 2.0 * a0 * np.arcsinh(np.sqrt(g / (4.0 * a0)))

PLW = np.load(os.path.join(DATA, "cfg110_perlens.npz")); EDG = PLW["gbar_edges"]; e0 = EDG[0]; e13 = EDG[13]
def Sx(x, a0):
    """4 G Sigma of the law at distance x (units l = sqrt(G M / e0)) from its galaxy."""
    g = e0 / (x * x); return Ql(g, a0) - Dl(g, a0)
XE = np.sqrt(e0 / EDG)
BANDS = [(XE[13], XE[7]), (XE[7], XE[4]), (XE[4], XE[0]), (XE[0], np.inf)]    # inner, middle, outer, far
MUC = {f: math.pi * e0 * float(Ql(e13, AZ[f])) / e13 for f in FT}           # centre point: 4 G M_c / l^2

XT, WT = np.polynomial.legendre.leggauss(int(os.environ.get("K3B1_NT", "24")))
XR, WR = np.polynomial.legendre.leggauss(int(os.environ.get("K3B1_NR", "24")))
def band_cells(redges, delta, x1, x2, a0):
    """cell values (13,) of one band seen from a lens at separation delta, cells between consecutive redges (decreasing)."""
    rmax = redges[0]
    bps = {0.0, rmax}
    for xe in (x1, x2):
        if np.isfinite(xe):
            for v in (abs(delta - xe), delta + xe):
                if 0 < v < rmax: bps.add(v)
    for v in redges:
        if 0 < v < rmax: bps.add(float(v))
    bps = np.array(sorted(bps))
    a, b = bps[:-1], bps[1:]
    u = (XR + 1) / 2                                    # cosine map: rho = a + (b - a)(1 - cos(pi u))/2
    t = (1 - np.cos(np.pi * u)) / 2; dt = np.pi / 2 * np.sin(np.pi * u) * WR / 2
    rho = a[:, None] + (b - a)[:, None] * t[None, :]; w = (b - a)[:, None] * dt[None, :]
    rho = rho.ravel(); w = w.ravel()
    # azimuth limits: x in [x1, x2)  <=>  cos(theta) in (c2, c1]
    c1 = (rho ** 2 + delta ** 2 - x1 ** 2) / (2 * rho * delta)
    th1 = np.arccos(np.clip(c1, -1, 1))
    if np.isfinite(x2):
        c2 = (rho ** 2 + delta ** 2 - x2 ** 2) / (2 * rho * delta); th2 = np.arccos(np.clip(c2, -1, 1))
    else:
        th2 = np.full_like(rho, np.pi)
    span = np.maximum(th2 - th1, 0.0)
    th = th1[:, None] + span[:, None] * (XT[None, :] + 1) / 2
    x = np.sqrt(np.maximum(rho[:, None] ** 2 + delta ** 2 - 2 * rho[:, None] * delta * np.cos(th), 1e-300))
    integ = (Sx(x, a0) * WT[None, :]).sum(1) * span / 2
    f = 2 * rho * integ                                       # d mu / d rho
    seg = np.repeat(np.arange(len(a)), len(XR))
    segM = np.bincount(seg, weights=f * w, minlength=len(a)); segL = np.bincount(seg, weights=np.log(np.maximum(rho, 1e-300)) * f * w, minlength=len(a))
    cumM = np.concatenate([[0.0], np.cumsum(segM)]); cumL = np.concatenate([[0.0], np.cumsum(segL)])
    def at(r):
        i = int(np.searchsorted(bps, r)); assert abs(bps[i] - r) <= 1e-12 * max(r, 1e-30), (bps[i], r)
        return cumM[i], cumL[i]
    out = np.zeros(NBIN)
    for k in range(NBIN):
        rhi, rlo = redges[k], redges[k + 1]
        if rhi <= rlo * (1 + 1e-12):
            continue
        Mh, Lh = at(rhi); Ml, Llo = at(rlo)
        num = 2 * Mh * math.log(rhi) - 2 * Ml * math.log(rlo) - 2 * (Lh - Llo) - (Mh - Ml)
        out[k] = num / (math.pi * (rhi * rhi - rlo * rlo))
    return out
def centre_cells(redges, delta, mu):
    out = np.zeros(NBIN)
    for k in range(NBIN):
        rhi, rlo = redges[k], redges[k + 1]
        if rhi <= rlo * (1 + 1e-12) or rhi <= delta:
            continue
        num = 2 * mu * math.log(rhi / max(rlo, delta)) - (mu if rlo < delta else 0.0)
        out[k] = num / (math.pi * (rhi * rhi - rlo * rlo))
    return out

# ------------------------------------------------------------------ pool and lenses (independent)
from astropy.io import fits
with fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True) as h1, fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True) as h2:
    d1, d2 = h1[1].data, h2[1].data
    rmag = np.array(d1["MAG_AUTO_CALIB"], float); zph = np.array(d1["zphot_ANNz2"], float)
    ra = np.array(d1["RAJ2000"], float); dec = np.array(d1["DECJ2000"], float)
    lm = np.array(d2["MASS_MED"], float) + 0.15; ur = np.array(d2["MAG_ABS_u"], float) - np.array(d2["MAG_ABS_r"], float)
sel = (rmag < 20) & (zph >= 0.02) & (zph <= 0.8) & np.isfinite(lm) & (lm > 7)
pra, pdec, pz, pm, pur = np.radians(ra[sel]), np.radians(dec[sel]), zph[sel], lm[sel], ur[sel]
del rmag, zph, ra, dec, lm, ur, d1, d2
NPOOL = len(pz)
zg = np.linspace(0, 0.85, 1701)
chig = np.array([integrate.quad(lambda z: 1 / math.sqrt(0.3 * (1 + z) ** 3 + 0.7), 0, zz, epsrel=1e-12)[0] for zz in zg]) * CL / H0 / MPC
from scipy.interpolate import CubicSpline
chi_of = CubicSpline(zg, chig)
pchi = chi_of(pz)
pmg = 10 ** pm * (1 + 10 ** (-0.69 * pm + 6.63))
pell = np.sqrt(GN * pmg * MSUN / e0) / MPC
THR = {0: KO2["thresholds"]["late"], 1: KO2["thresholds"]["early"]}
ptyp = (pur > 2.0).astype(int)
pgrp = np.where(pm >= 11.0, 4, 2 * ptyp + (pm >= np.where(ptyp == 1, THR[1], THR[0])).astype(int))
L = np.load(os.path.join(DATA, "lr_lenses.npz"))
NL = len(L["z"]); ltyp = L["typ"]; lz = L["z"]; lra = np.radians(L["ra"]); ldec = np.radians(L["dec"]); lMg = L["Mgal"] * MSUN
lchi_rec = L["chi"]
rng = np.random.default_rng(7301)
PICK = np.concatenate([rng.choice(np.flatnonzero(ltyp == 0), 20, replace=False), rng.choice(np.flatnonzero(ltyp == 1), 20, replace=False)])
PERM = [np.random.default_rng(52 + s).permutation(NL) for s in range(NSH)]
# pool rows of every lens that is queried (the 40 and the 200 borrowed positions)
need = np.unique(np.concatenate([PICK] + [PERM[s][PICK] for s in range(NSH)]))
key = {}
for i in need:
    m = np.flatnonzero((np.abs(pra - lra[i]) < 1e-12) & (np.abs(pdec - ldec[i]) < 1e-12))
    key[i] = int(m[0]) if len(m) == 1 else -1
okk = all(key[i] >= 0 for i in need) and all(abs(pm[key[i]] - L["logM"][i]) < 1e-12 and (pur[key[i]] > 2.0) == (ltyp[i] == 1) for i in need)
if False:
    check("KA-K6 the queried lenses' pool rows found by position with equal log M* and type; pool size equals KO2's", okk and NPOOL == sum(KO2["classes"]["pool"].values()), f"{len(need)} lenses; pool {NPOOL:,} (ko2.json pool classes sum {sum(KO2['classes']['pool'].values()):,})")
P(f"lenses picked (rng 7301): {len(PICK)}; max |chi_quad - chi_record| over them {np.max(np.abs(chi_of(lz[PICK]) - lchi_rec[PICK])):.2e} Mpc  [{time.time() - T0:.0f} s]")

def hav(ra1, de1, ra2, de2):
    return 2 * np.arcsin(np.sqrt(np.sin((de2 - de1) / 2) ** 2 + np.cos(de1) * np.cos(de2) * np.sin((ra2 - ra1) / 2) ** 2))


RES = dict(lane="K3B1", part=PART, status="POST HOC (AMENDMENTS.md A1); reported, never graded",
           criteria_sha256="1138f6acff30fa2e2a6289fd24ab395186d08647928e7426b7d1e76c1f56c5df")

# ------------------------------------------------------------------ P1: KA-K5a at more nodes (copied from k3b1_columns.py)
if PART == "p1":
    a0 = AZ["canonical"]
    red = np.array([20.0, 8.0, 3.0, 1.0, 0.6, 0.3, 0.1, 0.05, 0.03, 0.02, 0.015, 0.012, 0.011, 0.0105])
    def conc_cell(x1, x2, rhi, rlo):
        mu = lambda r: integrate.quad(lambda x: 2 * math.pi * x * float(Sx(x, a0)), x1, min(r, x2), epsrel=1e-12, limit=200)[0] if r > x1 else 0.0
        inner = integrate.quad(lambda r: 2 * mu(r) / r, rlo, rhi, points=[p for p in (x1, x2) if rlo < p < rhi], epsrel=1e-10, limit=200)[0]
        return (inner - (mu(rhi) - mu(rlo))) / (math.pi * (rhi ** 2 - rlo ** 2))
    k5a = {}
    for nm, (x1, x2) in zip(("inner", "middle", "outer"), BANDS[:3]):
        tab = band_cells(red, 1e-4, x1, x2, a0)
        ref = np.array([conc_cell(x1, x2, red[k], red[k + 1]) for k in range(NBIN)])
        k5a[nm] = float(np.max(np.abs(tab - ref)) / np.max(np.abs(ref)))
    RES["nodes"] = dict(radial=len(XR), azimuth=len(XT)); RES["KA_K5a_dev"] = k5a
    P(f"P1: KA-K5a with {len(XR)} radial x {len(XT)} azimuthal nodes: max deviation per band {k5a} -> {'within' if max(k5a.values()) < 1e-4 else 'outside'} 1e-4")

# ------------------------------------------------------------------ shared: KO2's instrument in design space (copied from k3b1_calib.py / ko2.py)
if PART in ("p2", "p3"):
    from scipy import sparse
    PLD = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
    WW, WG = PLD["WW"][:, :NBIN], PLD["WG"][:, :NBIN]
    WX = np.load(os.path.join(DATA, "cfg116_perlens.npz"))["WX"][:, :NBIN]
    patch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
    Lk = np.load(os.path.join(DATA, "lr_lenses.npz")); NLk = len(Lk["z"]); typk = Lk["typ"]; logMk = Lk["logM"]; Mgk = Lk["Mgal"] * MSUN
    G = GN; NPAT = 50; NB = NBIN; EDGES = EDG
    def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
    def glaw(g, a0): return nu(g / a0) * g
    def Qf(g, a0): return g / 2 + np.sqrt(g) / 2 * np.sqrt(g + 4 * a0) + 2 * a0 * np.arcsinh(np.sqrt(g / (4 * a0)))
    XG, WGL = np.polynomial.legendre.leggauss(24); R3 = (3.0 * MPC) ** 2
    def band_kernel(g, B, a0):
        if B == 0:
            return g * Qf(e13, a0) / e13
        g1 = EDGES[{1: 7, 2: 4, 3: 0}[B]]; g2 = EDGES[{1: 13, 2: 7, 3: 4}[B]]
        inb = glaw(g, a0) - g * Qf(g2, a0) / g2
        beyond = g * (Qf(g1, a0) / g1 - Qf(g2, a0) / g2)
        return np.where(g >= g2, 0.0, np.where(g >= g1, inb, beyond))
    def own_cells(Mg_arr):
        n = len(Mg_arr); own = np.zeros((n, NB, 4, 2)); law = np.zeros((n, NB, 2))
        for b in range(NB):
            t_lo = G * Mg_arr / EDGES[b + 1]; t_hi = np.minimum(G * Mg_arr / EDGES[b], R3); ok = t_hi > t_lo
            t = t_lo[:, None] + (t_hi - t_lo)[:, None] * (XG[None, :] + 1) / 2
            g = G * Mg_arr[:, None] / t
            for fi, f in enumerate(FT):
                for B in range(4):
                    own[:, b, B, fi] = np.where(ok, (band_kernel(g, B, AZ[f]) * WGL[None, :]).sum(1) / 2, 0.0)
                law[:, b, fi] = np.where(ok, (glaw(g, AZ[f]) * WGL[None, :]).sum(1) / 2, 0.0)
        return own, law
    OWN, LAW1 = own_cells(Mgk)
    CLS = 2 * typk + (logMk >= np.where(typk == 1, THR[1], THR[0])).astype(np.int64)
    def own_col(c, B): return 4 * c + B
    def nb_col(g, B): return 16 + 5 * g + B
    cols, NAMES = [], []
    for c in range(5):
        o = c < 4
        for nm, ent in (("centre", ([own_col(c, 0)] if o else []) + [nb_col(c, 0)]), ("inner", ([own_col(c, 1)] if o else []) + [nb_col(c, 1)]),
                        ("ext", ([own_col(c, 2), own_col(c, 3)] if o else []) + [nb_col(c, 2), nb_col(c, 3), nb_col(c, 4)])):
            v = np.zeros(41); v[ent] = 1.0; cols.append(v); NAMES.append((c, nm))
    T = np.array(cols).T; IX = {nm: i for i, nm in enumerate(NAMES)}
    WCL = {}
    for fi in range(2):
        w = np.array([float((WW[CLS == c] * LAW1[CLS == c, :, fi] ** 2).sum()) for c in range(4)])
        WCL[fi] = {0: w[:2] / w[:2].sum(), 1: w[2:] / w[2:].sum()}
    def jk(xl, axis=0):
        xl = np.asarray(xl); return np.sqrt((NPAT - 1) / NPAT * ((xl - xl.mean(axis, keepdims=True)) ** 2).sum(axis))
    oh = sparse.csr_matrix((np.ones(NLk), (patch, np.arange(NLk))), shape=(NPAT, NLk))
    pidx = [np.where(patch == p)[0] for p in range(NPAT)]
    def xfile(fi, design):
        f = FT[fi]
        if design == "primary":
            return np.memmap(os.path.join(CACHE, f"ko2_X230_{f}.f32"), dtype=np.float32, mode="r", shape=(NLk, NB, 25))
        return np.memmap(os.path.join(CACHE, f"ko2_X115_{f}.f64"), dtype=np.float64, mode="r", shape=(NLk, NB, 25))
    def base_xT(ids, fi, Xnb):
        n = len(ids); x = np.zeros((n, NB, 41)); own = OWN[ids, :, :, fi]; cl = CLS[ids]
        for c in range(4):
            m = cl == c
            x[m, :, 4 * c:4 * c + 4] = own[m]
        x[:, :, 16:] = Xnb
        return x @ T
    def build(fi, design, CH=5000):
        X = xfile(fi, design)
        N = np.zeros((NPAT, 15, 15)); v = np.zeros((NPAT, 15)); cX = np.zeros((NLk, 15))
        for c0 in range(0, NLk, CH):
            ids = np.arange(c0, min(c0 + CH, NLk)); n = len(ids)
            xT = base_xT(ids, fi, np.asarray(X[c0:c0 + n], dtype=np.float64))
            ww = WW[ids]; msk = ww > 0
            Z = np.einsum("nb,nbk,nbl->nkl", ww, xT, xT, optimize=True); ohc = oh[:, ids]
            N += (ohc @ Z.reshape(n, -1)).reshape(NPAT, 15, 15)
            v += ohc @ np.einsum("nb,nbk->nk", 4 * G * WG[ids] * msk, xT)
            cX[ids] = np.einsum("nb,nbk->nk", 4 * G * WX[ids] * msk, xT)
        return N, v, cX
    class Solver:
        def __init__(self, N):
            Nt = N.sum(0)
            def inv(M):
                sc = 1 / np.sqrt(np.diag(M)); return sc[:, None] * np.linalg.inv(M * sc[:, None] * sc[None, :]) * sc[None, :]
            self.Mi = inv(Nt); self.Mip = np.array([inv(Nt - N[p]) for p in range(NPAT)])
        def __call__(self, V):
            Vt = V.sum(-2); a = Vt @ self.Mi.T
            al = np.einsum("pkl,...pl->...pk", self.Mip, Vt[..., None, :] - V)
            return a, al
    def Rof(a, fi, t):
        W = WCL[fi][t]; cs = (2 * t, 2 * t + 1)
        return float(a[[IX[(c, "ext")] for c in cs]] @ W / (a[[IX[(c, "inner")] for c in cs]] @ W))

# ------------------------------------------------------------------ P2: fresh G1 seeds
if PART == "p2":
    K2 = 2000
    RES["K"] = K2; RES["foot"] = {}
    for fi, f in enumerate(FT):
        RES["foot"][f] = {}
        for design in ("primary", "B1"):
            N, v, cX = build(fi, design); sol = Solver(N)
            V = np.zeros((K2, NPAT, 15))
            for k0 in range(0, K2, 100):
                S = np.array([(1 - 2 * np.random.default_rng(350000 + k).integers(0, 2, NLk)).astype(np.float64) for k in range(k0, k0 + 100)])
                for p in range(NPAT):
                    V[k0:k0 + 100, p] = S[:, pidx[p]] @ cX[pidx[p]]
            an, aln = sol(V); z = an / jk(aln, axis=1)
            zm = z.mean(0); zs = z.std(0, ddof=1)
            RES["foot"][f][design] = dict(z_mean={str(NAMES[k]): float(zm[k]) for k in range(15)}, z_sd={str(NAMES[k]): float(zs[k]) for k in range(15)},
                                         frac_max_over_3=float(np.mean(np.max(np.abs(z), 1) > 3)))
            P(f"P2 {f} {design}: K {K2}; mean pull range [{zm.min():+.3f}, {zm.max():+.3f}] (early-high ext {zm[IX[(3, 'ext')]]:+.3f}); "
              f"sd range [{zs.min():.3f}, {zs.max():.3f}]; P(max|z| > 3) {np.mean(np.max(np.abs(z), 1) > 3):.3f}  [{time.time() - T0:.0f} s]")
            del V, an, aln

# ------------------------------------------------------------------ P3: KO2's kernel error on 400 further lenses
if PART == "p3":
    TAB = np.load(os.path.join(CACHE, "ko2_tables_2401x1681.npy"), mmap_mode="r")
    NR, ND = 2401, 1681
    LNR = np.linspace(math.log(1e-3), math.log(60.0), NR); LND = np.linspace(math.log(1e-3), math.log(60.0), ND)
    DLR = LNR[1] - LNR[0]; DLD = LND[1] - LND[0]
    MCk = np.array([math.pi * float(Ql(e13, AZ[f])) / e13 for f in FT])
    def ko2_pair(red, dl):
        """(13, 5, 2): KO2's table kernel (centre + 4 bands, both footings), as ko2.py's kern_bins."""
        t = min(max((math.log(dl) - LND[0]) / DLD, 0.0), ND - 1 - 1e-9); j0 = int(t); h = t - j0
        rr = np.clip((np.log(red) - LNR[0]) / DLR, 0.0, NR - 1 - 1e-9); i0 = rr.astype(int); fr = rr - i0
        Jt = (TAB[i0, j0] * ((1 - fr) * (1 - h))[:, None] + TAB[i0 + 1, j0] * (fr * (1 - h))[:, None]
              + TAB[i0, j0 + 1] * ((1 - fr) * h)[:, None] + TAB[i0 + 1, j0 + 1] * (fr * h)[:, None])       # (14, 8)
        jp = np.where(red > dl, 2 * np.log(red / dl) - 1.0, 0.0)
        J = np.zeros((14, 5, 2)); J[:, 0, :] = jp[:, None] * MCk[None, :]
        for bi in range(4):
            J[:, bi + 1, :] = Jt[:, 2 * bi:2 * bi + 2]
        den = red[:-1] ** 2 - red[1:] ** 2; ok = den > 1e-12 * red[:-1] ** 2
        out = np.zeros((13, 5, 2))
        out[ok] = (e0 / math.pi) * (J[:-1][ok] - J[1:][ok]) / den[ok][:, None, None]
        return out
    def pair_cols(i, qi):
        chi_i = float(chi_of(lz[i])); DA = chi_i / (1 + lz[i])
        Rh = min(3.0, math.sqrt(GN * lMg[i] / e0) / MPC); dmax = Rh + 2.0
        RE = np.minimum(np.sqrt(GN * lMg[i] / EDG[:14]) / MPC, 3.0)
        d = hav(lra[qi], ldec[qi], pra, pdec) * DA; dchi = np.abs(pchi - chi_i)
        cand = np.flatnonzero((d >= 0.005) & (d < dmax) & (dchi < max(WINS))); cand = cand[cand != key[qi]]
        out = {(W, kn): np.zeros((NBIN, 25, 2)) for W in WINS for kn in ("indep", "ko2")}
        for j in cand:
            red = RE / pell[j]; dl = d[j] / pell[j]; gi = 5 * pgrp[j]
            ki = np.zeros((13, 5, 2))
            for fi, f in enumerate(FT):
                ki[:, 0, fi] = centre_cells(red, dl, MUC[f])
                for B, (x1, x2) in enumerate(BANDS):
                    ki[:, B + 1, fi] = band_cells(red, dl, x1, x2, AZ[f])
            kk = ko2_pair(red, dl)
            for W in WINS:
                if dchi[j] < W:
                    out[(W, "indep")][:, gi:gi + 5, :] += ki; out[(W, "ko2")][:, gi:gi + 5, :] += kk
        return out
    rng = np.random.default_rng(7302)
    pool_l = {t: np.setdiff1d(np.flatnonzero(ltyp == t), PICK) for t in (0, 1)}
    PICK3 = np.concatenate([rng.choice(pool_l[0], 200, replace=False), rng.choice(pool_l[1], 200, replace=False)])
    need3 = np.unique(np.concatenate([PICK3] + [PERM[s][PICK3] for s in range(NSH)]))
    for i in need3:
        if i not in key:
            m = np.flatnonzero((np.abs(pra - lra[i]) < 1e-12) & (np.abs(pdec - ldec[i]) < 1e-12)); key[i] = int(m[0]) if len(m) == 1 else -1
    assert all(key[i] >= 0 for i in need3)
    DX = {(W, fi): np.zeros((len(PICK3), NBIN, 25)) for W in WINS for fi in range(2)}
    for n_, i in enumerate(PICK3):
        acc = pair_cols(i, i)
        for s in range(NSH):
            o = pair_cols(i, PERM[s][i])
            for kk in acc: acc[kk] = acc[kk] - o[kk] / NSH
        for W in WINS:
            for fi in range(2):
                DX[(W, fi)][n_] = acc[(W, "indep")][:, :, fi] - acc[(W, "ko2")][:, :, fi]
        if n_ % 50 == 0:
            P(f"  P3 lens {n_ + 1} / {len(PICK3)}  [{time.time() - T0:.0f} s]")
    RES["lenses"] = [int(i) for i in PICK3]; RES["foot"] = {}
    Nt_type = {t: int((ltyp == t).sum()) for t in (0, 1)}
    for fi, f in enumerate(FT):
        RES["foot"][f] = {}
        for W, design in ((230.0, "primary"), (115.0, "B1")):
            N, v, _ = build(fi, design); Nt, vt = N.sum(0), v.sum(0)
            X = xfile(fi, design)
            xb = base_xT(PICK3, fi, np.asarray(X[PICK3], dtype=np.float64))
            Tnb = T[16:]
            xn = xb + DX[(W, fi)] @ Tnb
            ww = WW[PICK3]; msk = ww > 0
            dN = np.einsum("nb,nbk,nbl->nkl", ww, xn, xn) - np.einsum("nb,nbk,nbl->nkl", ww, xb, xb)
            dv = np.einsum("nb,nbk->nk", 4 * G * WG[PICK3] * msk, xn - xb)
            wt = np.where(ltyp[PICK3] == 0, Nt_type[0] / 200, Nt_type[1] / 200)
            def shifted(sel):
                a1 = np.linalg.solve(Nt + (wt[sel, None, None] * dN[sel]).sum(0), vt + (wt[sel, None] * dv[sel]).sum(0))
                return a1
            a0_ = np.linalg.solve(Nt, vt); a1 = shifted(np.arange(len(PICK3)))
            rb = np.random.default_rng(7303); boots = {0: [], 1: []}
            i_l, i_e = np.arange(200), np.arange(200, 400)
            for _ in range(200):
                sel = np.concatenate([rb.choice(i_l, 200), rb.choice(i_e, 200)])
                ab = shifted(sel)
                for t in (0, 1): boots[t].append(Rof(ab, fi, t) - Rof(a0_, fi, t))
            RES["foot"][f][design] = {}
            for t, tn in ((0, "late"), (1, "early")):
                dR = Rof(a1, fi, t) - Rof(a0_, fi, t); sb = float(np.std(boots[t], ddof=1))
                RES["foot"][f][design][tn] = dict(R=Rof(a0_, fi, t), R_shifted=Rof(a1, fi, t), dR=dR, s_boot=sb)
                P(f"P3 {f} {design} {tn}: R_ext {Rof(a0_, fi, t):.4f} -> {Rof(a1, fi, t):.4f} with the exact kernel (estimated): dR {dR:+.4f} +- {sb:.4f} (bootstrap)")
            P(f"  amplitude shifts (estimated): max |da| {np.max(np.abs(a1 - a0_)):.4f}  [{time.time() - T0:.0f} s]")

RES["checks"] = CHK
P("POST HOC, reported only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, f"k3b1_posthoc_{PART}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"k3b1_posthoc_{PART}.out"), "w").write("\n".join(OUT) + "\n")
