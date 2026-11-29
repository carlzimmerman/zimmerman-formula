#!/usr/bin/env python3
"""AMW1 task A (criteria FROZEN_CRITERIA.md, sealed in SEAL.md): the same arithmetic on both sides, on the same KiDS host-free
lenses in the same pipeline. Form B: the law's own halo as AMT1 counts it (and a data-normalized bracket). LCDM: an NFW halo
fitted to the same stack (SHMR-anchored mass shift and concentration factor fitted; brackets). Y = M_dark / M_b,obs at
10 / 30 / 60 r_M and each side's R200c; F_out = 1 - R / Y. Also the B1 inputs (GAS1 lines, need at fixed radii) and G4.
    nice -n 15 python3 -I amw1_arith.py            -> amw1_arith.json / amw1_arith.out
    nice -n 15 python3 -I amw1_arith.py --mutate   -> amw1_arith_MUTATE.json / amw1_arith_MUTATE.out (M2: shear x 0.25)
Pipeline pieces copied from ILC1 (closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/ilc1.py) and ONE1
(fable52_push/ONE1_counted_once/one1_kids.py); nothing imported from them. kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, sys, json, math, time, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "a0kit")); import a0kit
MUT = "--mutate" in sys.argv
TAG = "amw1_arith_MUTATE" if MUT else "amw1_arith"
DATA = REPO / "real_research" / "data" / "lensing_rar"
EVID = REPO / "closure_2026_11_19" / "LTP1_late_type_lensing_prediction" / "evidence"
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def tm(): return f"[{time.time() - T0:.1f} s]"
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

P("AMW1 task A" + (" -- MUTATE M2 (shear data x 0.25)" if MUT else "") + ". kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
P("criteria sha256 " + hashlib.sha256((HERE / "FROZEN_CRITERIA.md").read_bytes()).hexdigest())
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; kpc = Mpc / 1e3
A0 = a0kit.footings(); FOOT = ("canonical", "alt")
A0_REC = {"canonical": 9.3603e-11, "alt": 1.1312e-10}                # the record's values, known answers only
P(f"a0kit.footings(): canonical {A0['canonical']:.5e}, alt {A0['alt']:.5e} m/s^2 (record values {A0_REC['canonical']:.4e} / {A0_REC['alt']:.4e} used only in KA2/KA4)")
NPAT = 50; h = 0.7; Om = 0.3; Ob = 0.048; ns = 0.965; s8 = 0.81
rho_c0 = 3 * (100 * h * 1e3 / Mpc) ** 2 / (8 * math.pi * G)
R541 = 5.41; R_PL = 0.1200 / 0.02237
ONE = json.loads((REPO / "fable52_push" / "ONE1_counted_once" / "one1.json").read_text())
XS = {f: float(ONE["foot"][f]["X"]) for f in FOOT}
P(f"form B share X_s (ONE1 one1.json): {XS['canonical']:.4f} / {XS['alt']:.4f}")
def Xof(x): return (np.sqrt(1 + 4 * np.asarray(x, float) ** 2) - 1) / 2

# ======================================================================= data (ILC1's stage)
ln = np.load(DATA / "lr_lenses.npz"); PL = np.load(DATA / "cfg110_perlens.npz")
WG, WW, EDGES = PL["WG"], PL["WW"], PL["gbar_edges"]
if MUT: WG = WG * 0.25
patch = np.load(DATA / "cfg96_stack.npz")["patch"]
zl = ln["z"]; logMs = ln["logM"]; Mgal = ln["Mgal"]; typ = ln["typ"]; NB = len(EDGES) - 1
hf = np.load(EVID / "hostfree.npz")["dmin"] >= 230.0
check("KA3 host-free count (40,667)", int(hf.sum()) == 40667, f"{int(hf.sum()):,}")
CLS = {"all": hf, "late": hf & (typ == 0), "early": hf & (typ == 1)}
P("classes: " + ", ".join(f"{k} {int(v.sum()):,}" for k, v in CLS.items()))
WIN = {"primary_6_14": list(range(6, 15)), "bracket_1_14": list(range(1, 15))}
GMID = np.sqrt(EDGES[1:] * EDGES[:-1])

XG, WGL = np.polynomial.legendre.leggauss(24); R3 = (3.0 * Mpc) ** 2
def nodes(Mg_kg):
    t_lo = G * Mg_kg[:, None] / EDGES[None, 1:]; t_hi = np.minimum(G * Mg_kg[:, None] / EDGES[None, :-1], R3)
    ok = t_hi > t_lo
    t = t_lo[..., None] + (t_hi - t_lo)[..., None] * (XG + 1) / 2
    return np.sqrt(np.where(ok[..., None], t, 1.0)), ok
def cellmean(f, ok): return np.where(ok, (f * WGL).sum(-1) / 2, 0.0)

def psums(mask, A):
    pm = patch[mask]; a = A[mask]
    return np.stack([np.bincount(pm, weights=a[:, k], minlength=NPAT) for k in range(NB)], 1)
DS = {}
for c, m in CLS.items():
    Sg = psums(m, WG); Sw = psums(m, WW)
    D = 4 * G * Sg.sum(0) / Sw.sum(0); Dl = 4 * G * (Sg.sum(0) - Sg) / (Sw.sum(0) - Sw)
    C = (NPAT - 1) / NPAT * (Dl - Dl.mean(0)).T @ (Dl - Dl.mean(0))
    DS[c] = dict(Sg=Sg, Sw=Sw, D=D, Dl=Dl, C=C)
def Cinv(c, win):
    n = len(win); Cw = DS[c]["C"][np.ix_(win, win)]; return np.linalg.inv(Cw) * (NPAT - n - 2) / (NPAT - 1)
def lin_fit(D, Ci, M):
    A = float(M @ Ci @ D / (M @ Ci @ M)); r = D - A * M; return A, float(r @ Ci @ r), float(1 / math.sqrt(M @ Ci @ M))
P(f"data stacks ready {tm()}")

# ======================================================================= the law: exact projection (ILC1) and the truncated halo (ONE1)
def law_profile():
    dm = lambda x: 2 * x / math.sqrt(1 + 4 * x * x)
    Xs = np.logspace(-3, 3.5, 400); out = []
    for X in Xs:
        sig = quad(lambda u: dm(math.sqrt(X * X + u * u)) / (2 * math.pi * (X * X + u * u)), 0, np.inf, limit=400)[0]
        inner = (math.sqrt(1 + 4 * X * X) - 1) / 2
        outer = quad(lambda x: dm(x) * (1 - math.sqrt(1 - X * X / (x * x))), X, np.inf, limit=400)[0]
        out.append(4 * ((1.0 + inner + outer) / (math.pi * X * X) - sig))
    return Xs, np.array(out)
LX, LF = law_profile()
def dsig(u, X):
    """ONE1: DeltaSigma of the law's halo ending where nu = 1 + X, units M_b / r_M^2; baryons a point."""
    xt = math.sqrt(X * (X + 1)) if np.isfinite(X) else np.inf; out = np.empty(len(u))
    for i, ui in enumerate(u):
        if ui >= xt: out[i] = (1 + X) / (math.pi * ui * ui); continue
        T = math.acosh(xt / ui) if np.isfinite(xt) else 45.0
        t = np.linspace(0.0, T, 6001); x = ui * np.cosh(t); dmm = x / np.sqrt(0.25 + x * x)
        Sig = np.trapz(dmm / np.cosh(t), t) / (2 * math.pi * ui)
        Mc = 0.5 + math.sqrt(0.25 + ui * ui) + ui * np.trapz(dmm * np.tanh(t) * np.exp(-t), t)
        out[i] = Mc / (math.pi * ui * ui) - Sig
    return out
uk = np.array([1.0, 10.0, 100.0]); d_one = 4 * dsig(uk, 1e8); d_ilc = np.exp(np.interp(np.log(uk), np.log(LX), np.log(LF)))
dev5 = float(np.max(np.abs(d_one / d_ilc - 1)))
check("KA5 ONE1 dsig (X = 1e8) vs ILC1 law_profile at u = 1, 10, 100", dev5 < 2e-3, f"max rel {dev5:.2e}")
UG = np.geomspace(1e-2, 1e5, 900); LUG = np.log(UG)
DB = {f: 4 * dsig(UG, XS[f]) for f in FOOT}                            # 4 G DeltaSigma / a0 of form B's own halo
P(f"law tables ready {tm()}")

# KA4: ILC1's host-free law amplitude, all 15 bins, per lens, record a0
mk = CLS["all"]; Rn, okn = nodes(Mgal[mk] * Msun)
for f in FOOT:
    a0 = A0_REC[f]; rM = np.sqrt(G * Mgal[mk] * Msun / a0)[:, None, None]
    cell = cellmean(a0 * np.exp(np.interp(np.log(Rn / rM), np.log(LX), np.log(LF))), okn)
    M = (WW[mk] * cell).sum(0) / WW[mk].sum(0)
    A, x2, sA = lin_fit(DS["all"]["D"], np.linalg.inv(DS["all"]["C"]) * (NPAT - NB - 2) / (NPAT - 1), M)
    ref = {"canonical": (1.636, 0.070), "alt": (1.493, 0.064)}[f]
    if MUT: P(f"  KA4 {f} (mutated data, not graded): A {A:.4f} +- {sA:.4f}")
    else: check(f"KA4 ILC1 host-free law amplitude ({f}, record a0)", abs(A - ref[0]) <= 0.002, f"A {A:.4f} +- {sA:.4f} chi2 {x2:.2f} (ILC1 {ref[0]} +- {ref[1]})")
del Rn, okn

# ======================================================================= LCDM pieces (ILC1)
def Ez(z): return np.sqrt(Om * (1 + z) ** 3 + 1 - Om)
def rho_c(z): return rho_c0 * Ez(z) ** 2
def growth(z):
    def g(z):
        om = Om * (1 + z) ** 3 / Ez(z) ** 2; ol = 1 - om
        return 2.5 * om / (om ** (4 / 7) - ol + (1 + om / 2) * (1 + ol / 70)) / (1 + z)
    return g(z) / g(0.0)
def T_nw(k):
    omh2 = Om * h * h; obh2 = Ob * h * h; fb = Ob / Om
    s = 44.5 * np.log(9.83 / omh2) / np.sqrt(1 + 10 * obh2 ** 0.75)
    aG = 1 - 0.328 * np.log(431 * omh2) * fb + 0.38 * np.log(22.3 * omh2) * fb ** 2
    Ge = Om * h * (aG + (1 - aG) / (1 + (0.43 * k * h * s) ** 4)); q = k * (2.7255 / 2.7) ** 2 / Ge
    L0 = np.log(2 * math.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)
kgrid = np.logspace(-4, 2.5, 6000)
def Wth(x): return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
Praw = kgrid ** ns * T_nw(kgrid) ** 2
s8raw = math.sqrt(np.trapz(Praw * Wth(kgrid * 8) ** 2 * kgrid ** 2, kgrid) / (2 * math.pi ** 2)); Pk = Praw * (s8 / s8raw) ** 2
def sigmaM(Mh):
    R = (3 * np.atleast_1d(Mh) * h / (4 * math.pi * Om * 2.775e11)) ** (1 / 3)
    return np.sqrt(np.trapz(Pk[None, :] * Wth(np.outer(R, kgrid)) ** 2 * kgrid ** 2, kgrid, axis=1) / (2 * math.pi ** 2))
def tinker_bias(nu):
    y = math.log10(200.0); dc = 1.686
    A = 1 + 0.24 * y * math.exp(-(4 / y) ** 4); a = 0.44 * y - 0.88; B = 0.183; b = 1.5
    C = 0.019 + 0.107 * y + 0.19 * math.exp(-(4 / y) ** 4); c = 2.4
    return 1 - A * nu ** a / (nu ** a + dc ** a) + B * nu ** b + C * nu ** c
LMT = np.linspace(9.5, 15.5, 121); SIGT = sigmaM(10 ** LMT)
def bias_of(lMh, z): return tinker_bias(1.686 / (np.interp(lMh, LMT, SIGT) * growth(z)))
rr = np.logspace(-2, 2.7, 500)
xi = np.array([np.trapz(Pk * kgrid ** 2 * np.sinc(kgrid * r / math.pi) * np.exp(-(kgrid * 0.05) ** 2), kgrid) / (2 * math.pi ** 2) for r in rr])
Rc = np.logspace(-2, 1.6, 200); pis = np.linspace(0, 200, 4001)
Sg2 = np.array([2 * np.trapz(np.interp(np.sqrt(R * R + pis ** 2), rr, xi, right=0.0), pis) for R in Rc])
cum = np.concatenate([[0], np.cumsum(0.5 * (Sg2[1:] * Rc[1:] + Sg2[:-1] * Rc[:-1]) * np.diff(Rc))]) + Sg2[0] * Rc[0] ** 2 / 2
DSlin = 2 * cum / Rc ** 2 - Sg2
def ds2h(Rphys, z, bias):
    v = np.interp(np.log(Rphys * (1 + z) / Mpc * h), np.log(Rc), DSlin)
    return bias * growth(z) ** 2 * Om * rho_c0 * v * (Mpc / h) * (1 + z) ** 2
def nfw_g(x):
    """Wright & Brainerd dimensionless DeltaSigma / (r_s delta_c rho_c), ILC1's closed form."""
    x = np.asarray(x, float); g = np.empty_like(x)
    lo = x < 1 - 1e-6; hi = x > 1 + 1e-6; mid = ~(lo | hi); xl = x[lo]; xh = x[hi]
    g[lo] = (8 * np.arctanh(np.sqrt((1 - xl) / (1 + xl))) / (xl ** 2 * np.sqrt(1 - xl ** 2)) + 4 / xl ** 2 * np.log(xl / 2)
             - 2 / (xl ** 2 - 1) + 4 * np.arctanh(np.sqrt((1 - xl) / (1 + xl))) / ((xl ** 2 - 1) * np.sqrt(1 - xl ** 2)))
    g[hi] = (8 * np.arctan(np.sqrt((xh - 1) / (1 + xh))) / (xh ** 2 * np.sqrt(xh ** 2 - 1)) + 4 / xh ** 2 * np.log(xh / 2)
             - 2 / (xh ** 2 - 1) + 4 * np.arctan(np.sqrt((xh - 1) / (1 + xh))) / ((xh ** 2 - 1) ** 1.5))
    g[mid] = 10 / 3 + 4 * np.log(0.5)
    return g
LXN = np.linspace(np.log(1e-5), np.log(1e5), 40001); LGN = np.log(nfw_g(np.exp(LXN)))
def nfw_g_fast(x): return np.exp(np.interp(np.log(x), LXN, LGN))
def mfun(y): return np.log1p(y) - y / (1 + y)
def nfw_ds(R, M200, c, z):
    r200 = (3 * M200 / (4 * math.pi * 200 * rho_c(z))) ** (1 / 3); rs = r200 / c
    dch = (200 / 3) * c ** 3 / mfun(c); return rs * dch * rho_c(z) * nfw_g_fast(R / rs)
def nfw_ds_num(R, M200, c, z):
    r200 = (3 * M200 / (4 * math.pi * 200 * rho_c(z))) ** (1 / 3); rs = r200 / c
    rho_s = (200 / 3) * c ** 3 / mfun(c) * rho_c(z); rho = lambda r: rho_s / ((r / rs) * (1 + r / rs) ** 2)
    Sig = lambda Rx: 2 * rs * rho_s * quad(lambda u: rho(math.sqrt(Rx * Rx + (u * rs) ** 2)) / rho_s, 0, np.inf, limit=400, epsabs=0, epsrel=1e-10)[0]
    mean = 2 / R ** 2 * rs ** 2 * quad(lambda q: Sig(q * rs) * q, 1e-7, R / rs, limit=400, epsabs=0, epsrel=1e-9)[0]
    return mean - Sig(R)
dev6 = max(abs(nfw_ds(np.array([Rx]), 1e12 * Msun, 8.0, 0.2)[0] / nfw_ds_num(Rx, 1e12 * Msun, 8.0, 0.2) - 1) for Rx in (30 * kpc, 200 * kpc, 1500 * kpc))
def nfw_menc(r, M200, c, z):
    r200 = (3 * M200 / (4 * math.pi * 200 * rho_c(z))) ** (1 / 3); return M200 * mfun(r / (r200 / c)) / mfun(c)
r200t = (3 * 1e12 * Msun / (4 * math.pi * 200 * rho_c(0.2))) ** (1 / 3)
dev6b = abs(nfw_menc(r200t, 1e12 * Msun, 8.0, 0.2) / (1e12 * Msun) - 1)
check("KA6 NFW closed form (tabulated g) vs numerical projection; M(<R200) = M200", dev6 < 1e-4 and dev6b < 1e-10, f"max rel {dev6:.1e}; {dev6b:.1e}")
def c_dm14(M200, z):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z ** 1.21); b = -0.101 + 0.026 * z
    return 10 ** (a + b * np.log10(M200 * h / 1e12))
def ms_moster13(lMh, z):
    zz = z / (1 + z); M1 = 11.590 + 1.195 * zz; N = 0.0351 - 0.0247 * zz; be = 1.376 - 0.826 * zz; ga = 0.608 + 0.329 * zz
    x = 10 ** (lMh - M1); return lMh + np.log10(2 * N / (x ** -be + x ** ga))
def ms_behroozi13(lMh, z):
    a = 1 / (1 + z); nu = np.exp(-4 * a * a)
    le = -1.777 + (-0.006 * (a - 1)) * nu - 0.119 * (a - 1); lM1 = 11.514 + (-1.793 * (a - 1) - 0.251 * z) * nu
    al = -1.412 + (0.731 * (a - 1)) * nu; de = 3.508 + (2.608 * (a - 1) - 0.043 * z) * nu; ga = 0.316 + (1.319 * (a - 1) + 0.279 * z) * nu
    f = lambda x: -np.log10(10 ** (al * x) + 1) + de * np.log10(1 + np.exp(x)) ** ga / (1 + np.exp(10 ** -x))
    return le + lM1 + f(lMh - lM1) - f(0 * lMh)
def halo_mass(shmr, lMs, z):
    lg = np.linspace(10.0, 15.5, 1101); out = np.empty_like(lMs, dtype=float); zr = np.round(z, 2)
    for zb in np.unique(zr):
        sel = zr == zb; fn = ms_moster13 if shmr == "Moster13" else ms_behroozi13
        out[sel] = np.interp(lMs[sel], fn(lg, zb), lg)
    return out + (-math.log10(1.2) if shmr == "Behroozi13" else 0.0)
P(f"LCDM pieces ready {tm()}")

# ======================================================================= compression into (log M*, z) cells
hidx = np.where(hf)[0]
ci_m = np.floor((logMs[hidx] - 7.0) / 0.02).astype(np.int64); ci_z = np.floor(zl[hidx] / 0.02).astype(np.int64)
key = ci_m * 1000 + ci_z; ukeys, inv = np.unique(key, return_inverse=True); NC = len(ukeys)
wl = WW[hidx].sum(1)
def wmean(v): return np.bincount(inv, weights=wl * v, minlength=NC) / np.bincount(inv, weights=wl, minlength=NC)
CM_lms = wmean(logMs[hidx]); CM_z = wmean(zl[hidx]); CM_Mg = 10 ** wmean(np.log10(Mgal[hidx]))      # Msun
lens_cell = np.full(len(zl), -1, np.int64); lens_cell[hidx] = inv
SWW, SWD = {}, {}
for c, m in CLS.items():
    sel = m[hidx]; ii = inv[sel]; pp = patch[hidx][sel]; T = np.zeros((NPAT, NC, NB))
    for k in range(NB): np.add.at(T[:, :, k], (pp, ii), WW[hidx][sel][:, k])
    SWW[c] = T
P(f"{NC} cells for {len(hidx):,} host-free lenses {tm()}")
CRn, COK = nodes(CM_Mg * Msun)                                       # (NC, NB, 24)
CZ3 = CM_z[:, None, None]

def model_stack(c, fcell, win):
    """full and leave-one-out stacked model in the window bins from a cell model fcell (NC, NB)."""
    T = SWW[c][:, :, win]; num = np.einsum("pck,ck->pk", T, fcell[:, win]); den = T.sum(1)
    return num.sum(0) / den.sum(0), (num.sum(0) - num) / (den.sum(0) - den)
def law_cell(f, X=None):
    a0 = A0[f]; rM = np.sqrt(G * CM_Mg * Msun / a0)[:, None, None]; tab = DB[f] if X is None else 4 * dsig(UG, X)
    return cellmean(a0 * np.exp(np.interp(np.log(CRn / rM), LUG, np.log(tab))), COK)
HM_CACHE = {}
def lcdm_params(th, kind, shmr="Moster13"):
    if kind == "shmr":
        if shmr not in HM_CACHE: HM_CACHE[shmr] = halo_mass(shmr, CM_lms, CM_z)
        lMh = HM_CACHE[shmr] + th[0]; M200 = 10 ** lMh; c = c_dm14(M200, CM_z) * 10 ** th[1]
    else:                                                             # mu-bracket: M200 = 10^th0 M_b, c = 10^th1
        M200 = 10 ** th[0] * CM_Mg; lMh = np.log10(M200); c = np.full(NC, 10 ** th[1])
    return M200, c, lMh
def lcdm_cell(th, kind, w2h=False, shmr="Moster13", bins=None):
    M200, c, lMh = lcdm_params(th, kind, shmr); b = list(range(NB)) if bins is None else list(bins)
    Rb = CRn[:, b]; f = nfw_ds(Rb, (M200 * Msun)[:, None, None], c[:, None, None], CZ3)
    if w2h: f = f + ds2h(Rb, CZ3, bias_of(lMh, CM_z)[:, None, None])
    f = f + (CM_Mg * Msun)[:, None, None] / (math.pi * Rb ** 2)
    out = np.zeros((NC, NB)); out[:, b] = cellmean(4 * G * f, COK[:, b]); return out

# KA7: compressed cells against per-lens evaluation (class all, every bin of the bracket window)
mk = CLS["all"]; Rn, okn = nodes(Mgal[mk] * Msun); zz = zl[mk][:, None, None]
dev7 = {}
for f in FOOT:
    rM = np.sqrt(G * Mgal[mk] * Msun / A0[f])[:, None, None]
    exact = cellmean(A0[f] * np.exp(np.interp(np.log(Rn / rM), LUG, np.log(DB[f]))), okn)
    Me = (WW[mk] * exact).sum(0) / WW[mk].sum(0); Mc, _ = model_stack("all", law_cell(f), list(range(NB)))
    dev7[f"law {f}"] = float(np.max(np.abs(Mc[1:] / Me[1:] - 1)))
lMh = halo_mass("Moster13", logMs[mk], zl[mk]); M200 = 10 ** lMh; cc = c_dm14(M200, zl[mk])
fe = nfw_ds(Rn, (M200 * Msun)[:, None, None], cc[:, None, None], zz) + (Mgal[mk] * Msun)[:, None, None] / (math.pi * Rn ** 2)
exact = cellmean(4 * G * fe, okn); Me = (WW[mk] * exact).sum(0) / WW[mk].sum(0)
Mc, _ = model_stack("all", lcdm_cell((0.0, 0.0), "shmr"), list(range(NB))); dev7["NFW Moster13"] = float(np.max(np.abs(Mc[1:] / Me[1:] - 1)))
del Rn, okn, fe, exact
check("KA7 compressed cells vs per-lens model, bins 1-14", max(dev7.values()) <= 3e-3, ", ".join(f"{k} {v:.1e}" for k, v in dev7.items()))
P(f"{tm()}")

# ======================================================================= fits
def chi2_fn(c, win, kind, w2h, D=None, Ci=None, loo=None):
    Dw = (DS[c]["D"] if D is None else D)[win]; Ci = Cinv(c, win) if Ci is None else Ci
    def fn(th):
        Mf, Ml = model_stack(c, lcdm_cell(th, kind, w2h, bins=win), win); Mx = Mf if loo is None else Ml[loo]
        Dx = Dw if loo is None else DS[c]["Dl"][loo][win]; r = Dx - Mx; return float(r @ Ci @ r)
    return fn
def fit_lcdm(c, win, kind, w2h, step=0.05, loo=None, start=None):
    fn = chi2_fn(c, win, kind, w2h, loo=loo)
    if start is None:
        g0 = np.arange(-1.2, 1.2 + 1e-9, step) if kind == "shmr" else np.arange(0.5, 3.5 + 1e-9, step)
        g1 = np.arange(-1.0, 1.0 + 1e-9, step) if kind == "shmr" else np.arange(-0.3, 1.7 + 1e-9, step)
        best = (np.inf, None)
        for a in g0:
            for b in g1:
                v = fn((a, b))
                if v < best[0]: best = (v, (a, b))
        start = best[1]
    r = minimize(fn, np.array(start), method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=400))
    return tuple(float(v) for v in r.x), float(r.fun)
def weights(c, win, loo=None):
    T = SWW[c][:, :, win].sum(2); return T.sum(0) - (T[loo] if loo is not None else 0.0)
def Y_lcdm(th, kind, c, win, f, loo=None, shmr="Moster13"):
    M200, cc, _ = lcdm_params(th, kind, shmr); w = weights(c, win, loo)
    rM = np.sqrt(G * CM_Mg * Msun / A0[f]); out = {}
    for x in (10, 30, 60):
        out[f"{x} r_M"] = float(np.sum(w * nfw_menc(x * rM, M200 * Msun, cc, CM_z) / (CM_Mg * Msun)) / w.sum())
    r200 = (3 * M200 * Msun / (4 * math.pi * 200 * rho_c(CM_z))) ** (1 / 3)
    out["R200c"] = float(np.sum(w * M200 / CM_Mg) / w.sum()); out["R200c_in_rM"] = float(np.sum(w * r200 / rM) / w.sum())
    out["R200c_kpc"] = float(np.sum(w * r200 / kpc) / w.sum())
    return out
def formB_R200(f, c, win):
    """own R200c of form B's halo: mean density of law halo + baryons = 200 rho_c(z); vectorised bisection in log x."""
    w = weights(c, win); rM = np.sqrt(G * CM_Mg * Msun / A0[f]); xt = math.sqrt(XS[f] * (XS[f] + 1)); tgt = 200 * rho_c(CM_z)
    lo = np.full(NC, 0.1); hi = np.full(NC, 2000.0)
    for _ in range(80):
        mid = np.sqrt(lo * hi); Ym = np.where(mid < xt, Xof(mid), XS[f])
        rho = (1 + Ym) * CM_Mg * Msun / (4 / 3 * math.pi * (mid * rM) ** 3); up = rho > tgt
        lo = np.where(up, mid, lo); hi = np.where(up, hi, mid)
    xs = np.sqrt(lo * hi); Yb = np.where(xs < xt, Xof(xs), XS[f])
    return dict(x200=float(np.sum(w * xs) / w.sum()), Y=float(np.sum(w * Yb) / w.sum()), R200_kpc=float(np.sum(w * xs * rM / kpc) / w.sum()))
def YB_count(f):
    xt = math.sqrt(XS[f] * (XS[f] + 1)); return {f"{x} r_M": float(Xof(x) if x < xt else XS[f]) for x in (10, 30, 60)}
def Fout(Y, R): return 1 - R / Y

RES = dict(checks=CHK, a0=A0, X_s=XS, ncell=NC, classes={c: int(m.sum()) for c, m in CLS.items()}, fits={})
JK = not MUT
CLASSES = ("all", "late", "early") if not MUT else ("all",)
for c in CLASSES:
    P(f"\n================ class {c} ({int(CLS[c].sum()):,} lenses)")
    R_c = dict(formB={}, lcdm={})
    for wn, win in WIN.items():
        if MUT and wn != "primary_6_14": continue
        Ci = Cinv(c, win); Dw = DS[c]["D"][win]
        # ---- form B: AMT1 count and the data-normalized bracket
        for f in FOOT:
            Mf, _ = model_stack(c, law_cell(f), win); AB, x2B, sAB = lin_fit(Dw, Ci, Mf)
            cnt = YB_count(f); dn = {k: AB * (1 + v) - 1 for k, v in cnt.items()}
            R200B = formB_R200(f, c, win)
            R_c["formB"][f"{wn} {f}"] = dict(A_B=AB, sA_B=sAB, chi2=x2B, nbin=len(win), Y_count=cnt, Y_dn=dn, R200=R200B)
            P(f"  form B {wn} {f}: A_B {AB:.3f} +- {sAB:.3f} (chi2 {x2B:.2f} / {len(win) - 1}); Y count 10/30/60 r_M "
              f"{cnt['10 r_M']:.2f}/{cnt['30 r_M']:.2f}/{cnt['60 r_M']:.2f}; data-normalized 60 r_M {dn['60 r_M']:.1f}; "
              f"own R200c at {R200B['x200']:.1f} r_M ({R200B['R200_kpc']:.0f} kpc), Y {R200B['Y']:.1f}")
        # ---- LCDM fits
        variants = [("shmr", False)] if wn == "primary_6_14" else [("shmr", True)]
        if wn == "primary_6_14" and not MUT: variants.append(("mu", False))
        for kind, w2h in variants:
            th, x2 = fit_lcdm(c, win, kind, w2h, step=0.05 if (wn == 'primary_6_14' and kind == 'shmr') else 0.1)
            entry = dict(theta=th, chi2=x2, nbin=len(win), w2h=w2h, Y={f: Y_lcdm(th, kind, c, win, f) for f in FOOT})
            name = f"{wn} {'NFW SHMR-anchored' if kind == 'shmr' else 'NFW mu x M_b'}{' + 2-halo' if w2h else ''}"
            M200, cc, _ = lcdm_params(th, kind); w = weights(c, win)
            entry["M200_wmean_log"] = float(np.sum(w * np.log10(M200)) / w.sum()); entry["c_wmean"] = float(np.sum(w * cc) / w.sum())
            if JK and wn == "primary_6_14" and kind == "shmr":
                ths, Ys = [], {f: [] for f in FOOT}
                for l in range(NPAT):
                    tl, _ = fit_lcdm(c, win, kind, w2h, loo=l, start=th); ths.append(tl)
                    for f in FOOT: Ys[f].append(Y_lcdm(tl, kind, c, win, f, loo=l))
                ths = np.array(ths); jkf = math.sqrt((NPAT - 1) / NPAT)
                entry["theta_err"] = [float(jkf * math.sqrt(((ths[:, i] - ths[:, i].mean()) ** 2).sum())) for i in range(2)]
                entry["Y_err"] = {f: {k: float(jkf * math.sqrt(sum((y[k] - np.mean([q[k] for q in Ys[f]])) ** 2 for y in Ys[f]))) for k in Ys[f][0]} for f in FOOT}
            R_c["lcdm"][name] = entry
            ye = entry.get("Y_err")
            P(f"  LCDM {name}: theta ({th[0]:+.3f}, {th[1]:+.3f})" + (f" +- ({entry['theta_err'][0]:.3f}, {entry['theta_err'][1]:.3f})" if ye else "")
              + f" chi2 {x2:.2f} / {len(win) - 2}; <log M200> {entry['M200_wmean_log']:.2f}, <c> {entry['c_wmean']:.1f}  {tm()}")
            for f in FOOT:
                Y = entry["Y"][f]
                P(f"      {f}: Y 10/30/60 r_M {Y['10 r_M']:.2f}/{Y['30 r_M']:.2f}/{Y['60 r_M']:.2f}"
                  + (f" (+- {ye[f]['10 r_M']:.2f}/{ye[f]['30 r_M']:.2f}/{ye[f]['60 r_M']:.2f})" if ye else "")
                  + f"; R200c at {Y['R200c_in_rM']:.1f} r_M ({Y['R200c_kpc']:.0f} kpc), Y {Y['R200c']:.2f}"
                  + f"; F_out(60 r_M) R 5.41 {Fout(Y['60 r_M'], R541):.4f}, Planck {Fout(Y['60 r_M'], R_PL):.4f}")
        # ---- unfitted SHMR brackets (PROVISIONAL, LCDM-calibrated)
        if wn == "primary_6_14" and not MUT:
            for shmr in ("Moster13", "Behroozi13"):
                fc = lcdm_cell((0.0, 0.0), "shmr", False, shmr); Mf, _ = model_stack(c, fc, win); A, x2, sA = lin_fit(Dw, Ci, Mf)
                Yb = {f: Y_lcdm((0.0, 0.0), "shmr", c, win, f, shmr=shmr) for f in FOOT}
                R_c["lcdm"][f"{wn} SHMR {shmr} unfitted"] = dict(A_data_over_model=A, sA=sA, chi2=x2, Y=Yb)
                P(f"  LCDM SHMR {shmr} + DM14, unfitted (PROVISIONAL): data / model A {A:.3f} +- {sA:.3f}; Y(60 r_M) can {Yb['canonical']['60 r_M']:.2f}, "
                  f"alt {Yb['alt']['60 r_M']:.2f}; Y(R200c) {Yb['canonical']['R200c']:.2f}")
    # ---- the data's own mass, isothermal conversion (GAS1 L3 convention), bins 4-6: Y_iso + 1 = D / g_bar
    iso = {}
    for k in (4, 5, 6):
        D = DS[c]["D"][k]; sD = math.sqrt(DS[c]["C"][k, k])
        iso[str(k)] = dict(g_mid=float(GMID[k]), Y_iso=float(D / GMID[k] - 1), sY=float(sD / GMID[k]),
                           x={f: float(math.sqrt(A0[f] / GMID[k])) for f in FOOT})
        P(f"  data, isothermal: bin {k} (g_bar {GMID[k]:.2e}; x {iso[str(k)]['x']['canonical']:.1f} / {iso[str(k)]['x']['alt']:.1f} r_M): "
          f"Y_iso {D / GMID[k] - 1:.1f} +- {sD / GMID[k]:.1f}")
    R_c["data_iso"] = iso
    RES["fits"][c] = R_c

# ======================================================================= B1 inputs: need at fixed physical radii (G3) and G1, G2
if not MUT:
    P("\n================ B1 inputs (class all, primary LCDM fit; cells with log M_b in [10.48, 11.08] for G3)")
    th = RES["fits"]["all"]["lcdm"]["primary_6_14 NFW SHMR-anchored"]["theta"]
    M200, cc, _ = lcdm_params(th, "shmr"); win = WIN["primary_6_14"]; w = weights("all", win)
    rho_b = 6.204e9 * Msun / Mpc ** 3; xb2 = R541 * (1 + R541); B1 = {}
    sel = (np.log10(CM_Mg) >= 10.48) & (np.log10(CM_Mg) <= 11.08); ws = w * sel
    for f in FOOT:
        rM = np.sqrt(G * CM_Mg * Msun / A0[f]); xt = math.sqrt(XS[f] * (XS[f] + 1)); out = {}
        def YBx(x): return np.where(x < xt, Xof(x), XS[f])
        for lab, r in [("10 r_M", 10 * rM), ("30 r_M", 30 * rM), ("60 r_M", 60 * rM), ("196 kpc", np.full(NC, 196 * kpc)), ("250 kpc", np.full(NC, 250 * kpc))]:
            x = r / rM; Mb = CM_Mg * Msun
            YL = nfw_menc(r, M200 * Msun, cc, CM_z) / Mb; YB = YBx(x)
            needL3_L = (1 + YL) / (1 + R541) - 1; needL3_B = (1 + YB) / (1 + R541) - 1
            needL1_B = np.maximum(x ** 2 / xb2 - 1, 0.0)
            sph = rho_b * 4 / 3 * math.pi * r ** 3 / Mb
            ww = ws if "kpc" in lab else w
            def avg(v): return float(np.sum(ww * v) / ww.sum())
            out[lab] = dict(x=avg(x), Y_L=avg(YL), Y_B=avg(YB), need_L3_lcdm=avg(needL3_L), need_L3_formB=avg(needL3_B), need_L1_formB=avg(needL1_B),
                            G1_lcdm=avg(needL3_L / sph), G1_formB_L1=avg(needL1_B / sph), G1_formB_L3=avg(needL3_B / sph),
                            G2_lcdm=avg(needL3_L / (1 + YL)), G2_formB_L1=avg(needL1_B / (1 + YL)), G2_formB_L3=avg(needL3_B / (1 + YL)))
            o = out[lab]
            P(f"  {f} {lab:8s}: x {o['x']:6.1f}  Y_L {o['Y_L']:6.2f}  Y_B {o['Y_B']:6.2f} | need/M_b: LCDM L3 {o['need_L3_lcdm']:6.2f}, form B L3 {o['need_L3_formB']:6.2f}, L1 {o['need_L1_formB']:7.2f}"
              f" | G1 {o['G1_lcdm']:.3g} / {o['G1_formB_L1']:.3g} | G2 {o['G2_lcdm']:.3f} / {o['G2_formB_L1']:.3f}")
        B1[f] = out
    # G4 for form B: the L1 gas in g_bar (KO1-convention cells, untruncated law, bins 1-14, class all); LCDM: not applicable
    mk = CLS["all"]; Rn, okn = nodes(Mgal[mk] * Msun); win = WIN["bracket_1_14"]; Ci = Cinv("all", win); G4 = {}
    for f in FOOT:
        a0 = A0[f]; rM = np.sqrt(G * Mgal[mk] * Msun / a0)[:, None, None]; x = Rn / rM; gb = a0 / x ** 2
        out = {}
        for lab, cap in (("gas to 60 r_M", 60.0), ("gas unbounded (GAS1)", np.inf), ("no gas", None)):
            mg = 0.0 if cap is None else np.maximum(np.minimum(x, cap) ** 2 / xb2 - 1, 0.0)
            gt = gb * (1 + mg); cell = cellmean((0.5 + np.sqrt(0.25 + a0 / gt)) * gt, okn)
            M = ((WW[mk] * cell).sum(0) / WW[mk].sum(0))[win]; A, x2, sA = lin_fit(DS["all"]["D"][win], Ci, M)
            out[lab] = dict(A=A, sA=sA)
        G4[f] = out
        P(f"  G4 form B {f}: amplitude no gas {out['no gas']['A']:.3f} +- {out['no gas']['sA']:.3f}; gas to 60 r_M {out['gas to 60 r_M']['A']:.4f} +- {out['gas to 60 r_M']['sA']:.4f}; "
          f"unbounded {out['gas unbounded (GAS1)']['A']:.4f} +- {out['gas unbounded (GAS1)']['sA']:.4f} (line 0.891); LCDM: not applicable")
    del Rn, okn
    RES["B1"] = B1; RES["G4"] = G4

# ======================================================================= KA8 / KA10 plants (noise-free, class all, primary window)
if not MUT:
    win = WIN["primary_6_14"]; true = (0.30, -0.20)
    fc = lcdm_cell(true, "shmr")
    Mf, Ml = model_stack("all", fc, list(range(NB)))
    saveD, saveDl = DS["all"]["D"].copy(), DS["all"]["Dl"].copy()
    DS["all"]["D"] = Mf.copy(); DS["all"]["Dl"] = Ml.copy()
    thp, _ = fit_lcdm("all", win, "shmr", False)
    Yp = Y_lcdm(thp, "shmr", "all", win, "canonical")["60 r_M"]; Yt = Y_lcdm(true, "shmr", "all", win, "canonical")["60 r_M"]
    check("KA8 planted NFW (Delta +0.30, delta -0.20) recovered", abs(thp[0] - true[0]) <= 0.02 and abs(thp[1] - true[1]) <= 0.02 and abs(Yp / Yt - 1) <= 0.01,
          f"fit ({thp[0]:+.4f}, {thp[1]:+.4f}); Y(60 r_M) {Yp:.3f} vs {Yt:.3f}")
    Mf, Ml = model_stack("all", law_cell("canonical"), list(range(NB)))
    DS["all"]["D"] = 1.3 * Mf; AB, x2B, _ = lin_fit(DS["all"]["D"][win], Cinv("all", win), Mf[win])
    check("KA10 planted law x 1.3 recovered", abs(AB - 1.3) < 1e-9, f"A_B {AB:.9f}")
    DS["all"]["D"], DS["all"]["Dl"] = saveD, saveDl
RES["checks"] = CHK; RES["all_checks_pass"] = all(CHK.values())
P(f"\nchecks: {sum(CHK.values())} of {len(CHK)} pass. Total {time.time() - T0:.1f} s.")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
(HERE / f"{TAG}.json").write_text(json.dumps(RES, indent=1, default=float))
(HERE / f"{TAG}.out").write_text("\n".join(OUT) + "\n")
