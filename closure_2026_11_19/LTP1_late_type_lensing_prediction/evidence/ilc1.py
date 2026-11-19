#!/usr/bin/env python3
"""ILC1: isolated-galaxy lensing, the law against LCDM head to head (scratch, uncommitted; criteria FROZEN_CRITERIA.md).
Run from this folder after hostscan.py:  python3 -I ilc1.py  -> ilc1.out, ilc1.json
"""
import os, sys, json, math, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

P("criteria sha256 " + hashlib.sha256(open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest())
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; kpc = Mpc / 1e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
NPAT = 50
h = 0.7; Om = 0.3; Ob = 0.048; ns = 0.965; s8 = 0.81
rho_c0 = 3 * (100 * h * 1e3 / Mpc) ** 2 / (8 * math.pi * G)          # kg/m^3

# ---------------------------------------------------------------- data
ln = np.load(os.path.join(DATA, "lr_lenses.npz"))
PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
WG, WW, EDGES = PL["WG"], PL["WW"], PL["gbar_edges"]
patch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
WX = np.load(os.path.join(DATA, "cfg116_perlens.npz"))["WX"]
zl = ln["z"]; logMs = ln["logM"]; Mg = ln["Mgal"] * Msun; typ = ln["typ"]
NL = len(zl); NB = len(EDGES) - 1
hf = np.load(os.path.join(HERE, "hostfree.npz"))["dmin"] >= 230.0
check("host-free count reproduces KO1 (40,667)", int(hf.sum()) == 40667, f"{int(hf.sum()):,}")
SETS = {"host-free": hf, "W10 all": np.ones(NL, bool)}

# ---------------------------------------------------------------- annulus quadrature (KO1's t = R^2 nodes, 3 Mpc cap)
XG, WGL = np.polynomial.legendre.leggauss(24)
R3 = (3.0 * Mpc) ** 2
def nodes(Mg_arr):
    """physical R at the 24 nodes for every lens and bin: shape (n, NB, 24); ok mask (n, NB)."""
    t_lo = G * Mg_arr[:, None] / EDGES[None, 1:]; t_hi = np.minimum(G * Mg_arr[:, None] / EDGES[None, :-1], R3)
    ok = t_hi > t_lo
    t = t_lo[..., None] + (t_hi - t_lo)[..., None] * (XG + 1) / 2
    return np.sqrt(np.where(ok[..., None], t, 1.0)), ok
def cellmean(f, ok):
    return np.where(ok, (f * WGL).sum(-1) / 2, 0.0)

# ---------------------------------------------------------------- the law: universal 4 G DeltaSigma / a0 in X = R / r_M
def law_profile():
    # M(<r)/M = (1 + sqrt(1 + 4 x^2)) / 2 ;  dM/dx = M 2x / sqrt(1 + 4x^2) ; rho = dM/dr / (4 pi r^2)
    dm = lambda x: 2 * x / math.sqrt(1 + 4 * x * x)
    Xs = np.logspace(-3, 3.5, 400); out = []
    for X in Xs:
        # Sigma(X) r_M^2 / M = int_X^inf dm(x) / (4 pi x^2) * 2 x / sqrt(x^2 - X^2) dx
        sig = quad(lambda u: dm(math.sqrt(X * X + u * u)) / (2 * math.pi * (X * X + u * u)), 0, np.inf, limit=400)[0]
        # projected mass inside the cylinder: 1 (point) ... the point mass is the M at x -> 0 of M(<r); add it explicitly:
        # M(<r) = M [1 + (sqrt(1+4x^2) - 1)/2]; the halo part h(x) = (sqrt(1+4x^2) - 1)/2, dh = dm
        inner = (math.sqrt(1 + 4 * X * X) - 1) / 2
        outer = quad(lambda x: dm(x) * (1 - math.sqrt(1 - X * X / (x * x))), X, np.inf, limit=400)[0]
        m2d = 1.0 + inner + outer
        out.append(4 * (m2d / (math.pi * X * X) - sig))          # 4 G DeltaSigma / (G M / r_M^2) = 4 G DS / a0
    return Xs, np.array(out)
LX, LF = law_profile()
# deep-limit check: 4 G DS -> a0 / X (= sqrt(G M a0) / R)
def _sig(X):
    dm = lambda x: 2 * x / math.sqrt(1 + 4 * x * x)
    return quad(lambda u: dm(math.sqrt(X * X + u * u)) / (2 * math.pi * (X * X + u * u)), 0, np.inf, limit=500, epsabs=0, epsrel=1e-11)[0]
def _F2(X):
    return 4 * (1 / (math.pi * X * X) + 2 / X ** 2 * quad(lambda r: _sig(r) * r, 1e-9, X, limit=500, epsrel=1e-10)[0] - _sig(X))
_d = max(abs(np.exp(np.interp(np.log(X), np.log(LX), np.log(LF))) / _F2(X) - 1) for X in (1.0, 10.0, 100.0))
check("law projection (A1): two independent projections agree at X = 1, 10, 100 (table interp)", _d < 1e-4,
      f"max relative difference {_d:.1e}")
def law_cells(a0, mask):
    R, ok = nodes(Mg[mask]); rM = np.sqrt(G * Mg[mask] / a0)[:, None, None]
    f = a0 * np.exp(np.interp(np.log(R / rM), np.log(LX), np.log(LF)))
    return cellmean(f, ok)
def law_cells_ko1(a0, mask):                      # KO1 convention: area mean of g_law(g_bar)
    R, ok = nodes(Mg[mask]); g = G * Mg[mask][:, None, None] / R ** 2
    return cellmean((0.5 + np.sqrt(0.25 + a0 / g)) * g, ok)

# ---------------------------------------------------------------- LCDM pieces
def Ez(z): return np.sqrt(Om * (1 + z) ** 3 + 1 - Om)
def rho_c(z): return rho_c0 * Ez(z) ** 2
def growth(z):
    # Carroll, Press & Turner approximation, normalised to 1 at z = 0
    def g(z):
        om = Om * (1 + z) ** 3 / Ez(z) ** 2; ol = 1 - om
        return 2.5 * om / (om ** (4 / 7) - ol + (1 + om / 2) * (1 + ol / 70)) / (1 + z)
    return g(z) / g(0.0)
# Eisenstein & Hu 1998 no-wiggle transfer (k in h/Mpc)
def T_nw(k):
    omh2 = Om * h * h; obh2 = Ob * h * h; fb = Ob / Om
    s = 44.5 * np.log(9.83 / omh2) / np.sqrt(1 + 10 * obh2 ** 0.75)
    aG = 1 - 0.328 * np.log(431 * omh2) * fb + 0.38 * np.log(22.3 * omh2) * fb ** 2
    kk = k * h
    Ge = Om * h * (aG + (1 - aG) / (1 + (0.43 * kk * s) ** 4))
    q = k * (2.7255 / 2.7) ** 2 / Ge
    L0 = np.log(2 * math.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)
kgrid = np.logspace(-4, 2.5, 6000)
def Wth(x): return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
Praw = kgrid ** ns * T_nw(kgrid) ** 2
s8raw = math.sqrt(np.trapz(Praw * Wth(kgrid * 8) ** 2 * kgrid ** 2, kgrid) / (2 * math.pi ** 2))
Pk = Praw * (s8 / s8raw) ** 2                                       # (Mpc/h)^3, z = 0
def sigmaM(Mh_msun):                                                # z = 0, M in Msun (mean-density Lagrangian radius)
    rho_m_h = Om * 2.775e11                                          # h^2 Msun / Mpc^3
    R = (3 * Mh_msun * h / (4 * math.pi * rho_m_h)) ** (1 / 3)       # Mpc/h
    return np.sqrt(np.trapz(Pk[None, :] * Wth(np.outer(R, kgrid)) ** 2 * kgrid ** 2, kgrid, axis=1) / (2 * math.pi ** 2))
def tinker_bias(nu):
    y = math.log10(200.0); dc = 1.686
    A = 1 + 0.24 * y * math.exp(-(4 / y) ** 4); a = 0.44 * y - 0.88; B = 0.183; b = 1.5
    C = 0.019 + 0.107 * y + 0.19 * math.exp(-(4 / y) ** 4); c = 2.4
    return 1 - A * nu ** a / (nu ** a + dc ** a) + B * nu ** b + C * nu ** c
# xi_lin(r) at z = 0 (r in Mpc/h), damped integral
rr = np.logspace(-2, 2.7, 500)
xi = np.array([np.trapz(Pk * kgrid ** 2 * np.sinc(kgrid * r / math.pi) * np.exp(-(kgrid * 0.05) ** 2), kgrid) / (2 * math.pi ** 2) for r in rr])
# comoving Sigma_lin(R) / rho_m = int xi dpi (Mpc/h), and DeltaSigma_lin
Rc = np.logspace(-2, 1.6, 200); pis = np.linspace(0, 200, 4001)
Sig = np.array([2 * np.trapz(np.interp(np.sqrt(R * R + pis ** 2), rr, xi, right=0.0), pis) for R in Rc])
cum = np.concatenate([[0], np.cumsum(0.5 * (Sig[1:] * Rc[1:] + Sig[:-1] * Rc[:-1]) * np.diff(Rc))])
cum += Sig[0] * Rc[0] ** 2 / 2
DSlin = 2 * cum / Rc ** 2 - Sig                                      # (Mpc/h) units of rho_m-weighted length
def ds2h(Rphys_m, z, bias):
    """two-halo DeltaSigma (kg/m^2, physical) at physical R."""
    Rch = Rphys_m * (1 + z) / Mpc * h                                  # comoving Mpc/h
    v = np.interp(np.log(Rch), np.log(Rc), DSlin)
    rho_m_com = Om * rho_c0                                          # kg/m^3 comoving
    return bias * growth(z) ** 2 * rho_m_com * v * (Mpc / h) * (1 + z) ** 2
# NFW DeltaSigma, Wright & Brainerd 2000
def nfw_ds(R, M200, c, z):
    r200 = (3 * M200 / (4 * math.pi * 200 * rho_c(z))) ** (1 / 3)
    rs = r200 / c
    dch = (200 / 3) * c ** 3 / (np.log(1 + c) - c / (1 + c))
    k = rs * dch * rho_c(z)
    x = R / rs
    g = np.empty_like(x)
    lo = x < 1 - 1e-6; hi = x > 1 + 1e-6; mid = ~(lo | hi)
    xl = x[lo]; xh = x[hi]
    g[lo] = (8 * np.arctanh(np.sqrt((1 - xl) / (1 + xl))) / (xl ** 2 * np.sqrt(1 - xl ** 2)) + 4 / xl ** 2 * np.log(xl / 2)
             - 2 / (xl ** 2 - 1) + 4 * np.arctanh(np.sqrt((1 - xl) / (1 + xl))) / ((xl ** 2 - 1) * np.sqrt(1 - xl ** 2)))
    g[hi] = (8 * np.arctan(np.sqrt((xh - 1) / (1 + xh))) / (xh ** 2 * np.sqrt(xh ** 2 - 1)) + 4 / xh ** 2 * np.log(xh / 2)
             - 2 / (xh ** 2 - 1) + 4 * np.arctan(np.sqrt((xh - 1) / (1 + xh))) / ((xh ** 2 - 1) ** 1.5))
    g[mid] = 10 / 3 + 4 * np.log(0.5)
    return k * g                                                       # kg/m^2 (rs * rho has kg/m^2)
# known answer KA3: NFW against a direct numerical projection at three radii
def nfw_ds_num(R, M200, c, z):
    r200 = (3 * M200 / (4 * math.pi * 200 * rho_c(z))) ** (1 / 3); rs = r200 / c
    dch = (200 / 3) * c ** 3 / (np.log(1 + c) - c / (1 + c)); rho_s = dch * rho_c(z)
    rho = lambda r: rho_s / ((r / rs) * (1 + r / rs) ** 2)
    Sig = lambda Rx: 2 * rs * rho_s * quad(lambda u: rho(math.sqrt(Rx * Rx + (u * rs) ** 2)) / rho_s, 0, np.inf, limit=400, epsabs=0, epsrel=1e-10)[0]
    mean = 2 / R ** 2 * rs ** 2 * quad(lambda q: Sig(q * rs) * q, 1e-7, R / rs, limit=400, epsabs=0, epsrel=1e-9)[0]
    return mean - Sig(R)
dev = max(abs(nfw_ds(np.array([Rx]), 1e12 * Msun, 8.0, 0.2)[0] / nfw_ds_num(Rx, 1e12 * Msun, 8.0, 0.2) - 1) for Rx in (30 * kpc, 200 * kpc, 1500 * kpc))
check("KA3 NFW DeltaSigma closed form vs numerical projection (3 radii)", dev < 1e-4, f"max relative difference {dev:.1e}")
def c_dm14(M200, z):                                                # Dutton & Maccio 2014, c200c, M in Msun
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z ** 1.21); b = -0.101 + 0.026 * z
    return 10 ** (a + b * np.log10(M200 * h / 1e12))
# SHMRs: log M*(log Mh, z); inverted on a grid
def ms_moster13(lMh, z):
    zz = z / (1 + z)
    M1 = 11.590 + 1.195 * zz; N = 0.0351 - 0.0247 * zz; be = 1.376 - 0.826 * zz; ga = 0.608 + 0.329 * zz
    x = 10 ** (lMh - M1)
    return lMh + np.log10(2 * N / (x ** -be + x ** ga))
def ms_behroozi13(lMh, z):
    a = 1 / (1 + z); nu = np.exp(-4 * a * a)
    le = -1.777 + (-0.006 * (a - 1)) * nu - 0.119 * (a - 1)
    lM1 = 11.514 + (-1.793 * (a - 1) - 0.251 * z) * nu
    al = -1.412 + (0.731 * (a - 1)) * nu
    de = 3.508 + (2.608 * (a - 1) - 0.043 * z) * nu
    ga = 0.316 + (1.319 * (a - 1) + 0.279 * z) * nu
    f = lambda x: -np.log10(10 ** (al * x) + 1) + de * np.log10(1 + np.exp(x)) ** ga / (1 + np.exp(10 ** -x))
    return le + lM1 + f(lMh - lM1) - f(0 * lMh)
VIR_TO_200C = -math.log10(1.2)                                       # Behroozi masses are M_vir; M200c about M_vir / 1.2
def halo_mass(shmr, lMs, z):
    lg = np.linspace(10.0, 15.5, 1101); out = np.empty_like(lMs)
    for zb in np.unique(np.round(z, 2)):
        sel = np.round(z, 2) == zb
        f = ms_moster13 if shmr == "Moster13" else ms_behroozi13
        lm = f(lg, zb)
        out[sel] = np.interp(lMs[sel], lm, lg)
    return out + (VIR_TO_200C if shmr == "Behroozi13" else 0.0)
def lcdm_cells(mask, shmr, shift, w2h):
    R, ok = nodes(Mg[mask]); z = zl[mask]
    lMh = halo_mass(shmr, logMs[mask], z) + shift; M200 = 10 ** lMh * Msun
    c = c_dm14(10 ** lMh, z)
    nuv = 1.686 / (sigmaM(10 ** lMh) * growth(z))
    bias = np.array([tinker_bias(v) for v in nuv])
    n = mask.sum(); f = np.empty(R.shape)
    for i0 in range(0, n, 4000):
        sl = slice(i0, min(i0 + 4000, n))
        Rr = R[sl]; sh = Rr.shape
        ds = nfw_ds(Rr.ravel(), np.repeat(M200[sl], sh[1] * sh[2]), np.repeat(c[sl], sh[1] * sh[2]), np.repeat(z[sl], sh[1] * sh[2]))
        # nfw_ds wants scalar M, c, z per call in rho_c(z); vectorised form below handles arrays
        f[sl] = ds.reshape(sh)
    f += Mg[mask][:, None, None] / (math.pi * R ** 2)                 # baryons as a point mass
    if w2h:
        f += w2h * ds2h(R, z[:, None, None], bias[:, None, None])
    return cellmean(4 * G * f, ok), dict(lMh_med=float(np.median(lMh)), c_med=float(np.median(c)), b_med=float(np.median(bias)))

# ---------------------------------------------------------------- stacks, covariance, chi2
def stack(mask, Mcell=None, WGx=None):
    WGx = WG if WGx is None else WGx
    pm = patch[mask]
    Sg = np.stack([np.bincount(pm, weights=WGx[mask][:, k], minlength=NPAT) for k in range(NB)], 1)
    Sw = np.stack([np.bincount(pm, weights=WW[mask][:, k], minlength=NPAT) for k in range(NB)], 1)
    D = 4 * G * Sg.sum(0) / Sw.sum(0)
    Dl = 4 * G * (Sg.sum(0) - Sg) / (Sw.sum(0) - Sw)
    C = (NPAT - 1) / NPAT * (Dl - Dl.mean(0)).T @ (Dl - Dl.mean(0))
    M = None
    if Mcell is not None:
        M = (WW[mask] * Mcell).sum(0) / WW[mask].sum(0)
    return D, C, M
HART = (NPAT - NB - 2) / (NPAT - 1)
def fit(D, C, M):
    Ci = np.linalg.inv(C) * HART
    A = float(M @ Ci @ D / (M @ Ci @ M)); r = D - A * M
    return A, float(r @ Ci @ r), float(1 / math.sqrt(M @ Ci @ M))

# ---------------------------------------------------------------- run
VARIANTS = [(s, sh, w) for s in ("Moster13", "Behroozi13") for sh in (-0.15, 0.0, 0.15) for w in (0, 1)]
RES = {"checks": CHK}
for sname, mask in SETS.items():
    P(f"\n===== {sname}: {int(mask.sum()):,} lenses")
    D, C, _ = stack(mask)
    # cross-shear null (chi2 of WX stack against zero)
    Dx, Cx, _ = stack(mask, WGx=WX)
    from scipy.stats import chi2 as CH2
    cx = float(Dx @ (np.linalg.inv(Cx) * HART) @ Dx); px = float(CH2.sf(cx, NB))
    P(f"  cross-shear null: chi2 {cx:.1f} / {NB} dof, p {px:.3f}")
    if sname == "host-free":
        check("cross-shear null p >= 0.001", px >= 0.001, f"p {px:.4f}")
    P("  bin  g_bar_mid      D/g_bar   err")
    gm = np.sqrt(EDGES[1:] * EDGES[:-1])
    for k in range(NB):
        P(f"  {k:3d}  {gm[k]:.3e}  {D[k] / gm[k]:8.3f}  {math.sqrt(C[k, k]) / gm[k]:6.3f}")
    LAWm = {}
    for f in A0:
        Mc = law_cells(A0[f], mask); _, _, M = stack(mask, Mc)
        A, x2, sA = fit(D, C, M); LAWm[f] = (A, x2, M)
        Mk = law_cells_ko1(A0[f], mask); _, _, Mk_ = stack(mask, Mk); Ak, xk, _ = fit(D, C, Mk_)
        P(f"  LAW {f}: amplitude {A:.3f} +- {sA:.3f}, chi2 {x2:.2f} / {NB - 1}   (KO1-convention cell: A {Ak:.3f}, chi2 {xk:.2f})")
        if sname == "host-free":
            # KA1: inject the law x 1.3
            WGfull = np.zeros_like(WG); WGfull[mask] = WW[mask] * Mc / (4 * G) * 1.3
            Di, _, _ = stack(mask, WGx=WGfull)
            Ai, x2i, _ = fit(Di, C, M)
            check(f"KA1 injected law x1.3 ({f}) recovered", abs(Ai - 1.3) < 1e-9 and x2i < 1e-12, f"A {Ai:.6f}, chi2 {x2i:.1e}")
    rows = []
    for (s, sh, w) in VARIANTS:
        Mc, info = lcdm_cells(mask, s, sh, w); _, _, M = stack(mask, Mc)
        A, x2, sA = fit(D, C, M)
        d = {f: x2 - LAWm[f][1] for f in A0}
        rows.append(dict(shmr=s, shift=sh, w2h=w, A=A, sA=sA, chi2=x2, dchi2=d, **info))
        P(f"  LCDM {s:10s} shift {sh:+.2f} 2h {w}: lMh_med {info['lMh_med']:.2f} c {info['c_med']:.1f} b {info['b_med']:.2f} | "
          f"A {A:.3f} +- {sA:.3f} chi2 {x2:.2f}  Dchi2 vs law  canon {d['canonical']:+.2f}  alt {d['alt']:+.2f}")
        if sname == "host-free" and (s, sh, w) == ("Moster13", 0.0, 1):
            WGfull = np.zeros_like(WG); WGfull[mask] = WW[mask] * Mc / (4 * G)
            Di, _, _ = stack(mask, WGx=WGfull)
            _, x2L, _ = fit(Di, C, stack(mask, law_cells(A0["canonical"], mask))[2])
            _, x2C, _ = fit(Di, C, M)
            check("KA2 injected LCDM central variant: Delta chi2 <= -9 (vs canonical law)", x2C - x2L <= -9, f"Delta chi2 {x2C - x2L:+.1f}")
            # shape table for the report
            P("  shape (data / best-fit model) per bin, law canonical | LCDM central:")
            for k in range(NB):
                P(f"    {k:3d} {D[k] / (LAWm['canonical'][0] * LAWm['canonical'][2][k]):7.3f}  {D[k] / (A * M[k]):7.3f}   +- {math.sqrt(C[k, k]) / D[k] if D[k] != 0 else float('nan'):.3f} (frac)")
    labels = {}
    for f in A0:
        ds = [r["dchi2"][f] for r in rows]
        ok = all(CHK.values())
        lab = ("NO VERDICT" if not ok else "LAW PREFERRED" if min(ds) >= 9 else "LCDM PREFERRED" if max(ds) <= -9 else "NOT SEPARATED")
        labels[f] = lab
        P(f"  ==> {sname} {f}: Delta chi2 range [{min(ds):+.2f}, {max(ds):+.2f}]  label {lab}")
    RES[sname] = dict(n=int(mask.sum()), cross=(cx, px), law={f: LAWm[f][:2] for f in A0}, lcdm=rows, labels=labels)
json.dump(RES, open(os.path.join(HERE, "ilc1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "ilc1.out"), "w").write("\n".join(OUT) + "\n")
