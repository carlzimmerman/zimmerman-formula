#!/usr/bin/env python3
"""DFJ1 (criteria FROZEN_CRITERIA.md, written before this script): per-tracer likelihood for DF2 and DF4, form B vs Newton.

    OMP_NUM_THREADS=1 python3 -I dfj1.py --ka-only     -> dfj1_KA.out, dfj1_KA.json      (mock tests only)
    OMP_NUM_THREADS=1 python3 -I dfj1.py               -> dfj1.out, dfj1.json            (KA again, then real data)
    OMP_NUM_THREADS=1 python3 -I dfj1.py --mutate=M1   -> dfj1_MUTATE_M1.out/.json (likewise M2, M3; KA only)

Law code copied verbatim from RB2 (closure_2026_11_09/RB2_form_b_hosted_rows/rb2.py: gl, gNp, solve_rJ, rJ_iso, gB,
vir_B, df_E with its inputs). Velocities transcribed from the arXiv sources (see FROZEN_CRITERIA.md section 1).
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle."""
import json, math, os, sys, time
import numpy as np
from scipy.special import gammaincinv, logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), None)   # one of M1, M2, M3
KA_ONLY = ("--ka-only" in sys.argv) or bool(MUT)
TAG = f"dfj1_MUTATE_{MUT}" if MUT else ("dfj1_KA" if KA_ONLY else "dfj1")
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
T0 = time.time()

G_SI, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
GK = G_SI * MSUN / KPC / 1e6                       # kpc (km/s)^2 / Msun
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0_MOND = 1.2e-10
def a0k(a0_si): return a0_si * KPC / 1e6           # (km/s)^2 / kpc
ARCSEC = math.pi / 180 / 3600
LN10 = math.log(10)
MH_1052 = 1e11
SBIAS = 0.867      # amendment A1: ML inflation-factor bias, frozen from the seed-1104 diagnostic

# =============================================================================== RB2's law code (verbatim copy)
R12 = 4.0 / 3.0
def gl(gN):
    """isolated law, a0 units: g = nu(gN) gN with nu(y) = 1/2 + sqrt(1/4 + 1/y)."""
    gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN * gN + gN)
def gNp(r, y):
    return y * r / (1.0 + r * r) ** 1.5
def solve_rJ(hfun, K, lo=-12.0, hi=12.0, it=90):
    """largest r with hfun(r) = K for a decreasing hfun (vectorised bisection in log10 r); K <= 0 -> inf."""
    K = np.asarray(K, float); lo = np.full(K.shape, lo); hi = np.full(K.shape, hi)
    for _ in range(it):
        mid = 0.5 * (lo + hi); above = hfun(10 ** mid) > K
        lo = np.where(above, mid, lo); hi = np.where(above, hi, mid)
    return np.where(K > 0, 10 ** (0.5 * (lo + hi)), np.inf)
def rJ_iso(y, K):
    y = np.asarray(y, float); K = np.broadcast_to(np.asarray(K, float), y.shape)
    return solve_rJ(lambda r: gl(gNp(r, y)) / r, K)
def gB(r, y, rJ):
    """B's radial field at r (a = 1, a0 = 1): isolated law inside r_J, baryons + the phantom kept inside r_J outside it."""
    y = np.asarray(y, float); rJ = np.broadcast_to(np.asarray(rJ, float), y.shape)
    gi = gl(gNp(r, y))
    fin = np.isfinite(rJ); rJs = np.where(fin, rJ, 1.0)
    gt = gNp(r, y) + (gl(gNp(rJs, y)) - gNp(rJs, y)) * rJs ** 2 / r ** 2
    return np.where(fin & (rJs < r), gt, gi)
RV = np.geomspace(1e-5, 1e5, 24000); RHO = (3 / (4 * np.pi)) * (1 + RV * RV) ** -2.5
_trapz = getattr(np, "trapezoid", None) or np.trapz
def vir_B(y, rJ):
    """global virial sigma^2 (Plummer tracer, a = 1, a0 = 1) for B's field: int rho r g dV / 3."""
    g = gB(RV, np.full(RV.shape, float(y)), np.full(RV.shape, float(rJ)))
    return float(_trapz(RHO * RV * g * 4 * np.pi * RV * RV, RV) / 3.0)
G_U, MSUN_U, KPC_U = 6.674e-11, 1.989e30, 3.0857e19
DFG = {"DF2": dict(Ms=2.0e8, Re=2.0, D=20.0, obs=(8.5, 2.3, 3.1), pos=(40.4451, -8.4028)),
       "DF4": dict(Ms=1.5e8, Re=1.6, D=20.0, obs=(6.3, 2.5, 1.6), pos=(39.8128, -8.1160))}
HOSTS = {"NGC1052": (40.2700, -8.2558), "NGC1035": (39.8713, -8.1328)}
def df_geom(nm):
    gg_ = DFG[nm]; p, q = gg_["pos"], HOSTS["NGC1052"]
    ra1, d1, ra2, d2 = map(math.radians, (p[0], p[1], q[0], q[1]))
    cc = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(ra1 - ra2)
    return gg_["D"] * 1000 * math.acos(min(1.0, cc)) * KPC_U       # projected distance to NGC 1052 (m)
def df_E(nm, a0, mode, Mh_fac=1.0):
    """mode 'N' (U1's B0, Newton), 'iso' (B uncut), 'B' (B cut at r_J, k = 3, host = law mass of Mh_fac x 1e11 at d_proj)."""
    gg_ = DFG[nm]
    r12 = R12 * gg_["Re"] * KPC_U; aP = r12 / 1.30477; rev = 1.30477
    yv = G_U * gg_["Ms"] * MSUN_U / (aP ** 2 * a0)
    rJ = np.inf
    if mode == "N":
        g = float(gNp(rev, yv))
    else:
        if mode == "B":
            d = df_geom(nm); gh = float(gl(G_U * MH_1052 * Mh_fac * MSUN_U / d ** 2 / a0))   # host law field, a0 units
            K = 3.0 * gh / d * aP
            rJ = float(rJ_iso(np.array([yv]), np.array([K]))[0])
        g = float(gB(rev, np.array([yv]), rJ)[0])
    sp = math.sqrt(r12 * g * a0 / 3) / 1e3
    so, up, lo = gg_["obs"]; e = lo if so > sp else up
    return 2 * math.log(so / sp), 2 * e / so, sp, rJ / rev
# =============================================================================== end of RB2 copy

def solve_e_N(e_act):
    """actual-field reading (RT36 copy): e_N solves nu(e_N) e_N = e_act (a0 units)."""
    lo, hi = -14.0, 4.0
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if float(gl(10 ** m)) < e_act: lo = m
        else: hi = m
    return 10 ** (0.5 * (lo + hi))

# =============================================================================== density profiles (unit scale radius)
XU = np.geomspace(1e-5, 300.0, 1400)
def sersic_unit(n):
    b = float(gammaincinv(2 * n, 0.5))
    Sig = lambda X: np.exp(-b * X ** (1.0 / n))
    dSig = lambda X: -(b / n) * X ** (1.0 / n - 1.0) * Sig(X)
    nu = np.empty_like(XU)
    for k, x in enumerate(XU):
        T = math.acosh(max(XU[-1] / x, 1.0 + 1e-12))
        t = np.linspace(0, T, 4000)
        nu[k] = -_trapz(dSig(x * np.cosh(t)), t) / math.pi
    nu = np.maximum(nu, 1e-300)
    m = cum_mass(nu)
    return dict(kind="sersic", n=n, b=b, nu=nu, m=m, Sig=Sig)
def plummer_unit():
    nu = (3 / (4 * np.pi)) * (1 + XU * XU) ** -2.5
    return dict(kind="plummer", nu=nu, m=XU ** 3 / (1 + XU * XU) ** 1.5, Sig=lambda X: (1 / np.pi) * (1 + X * X) ** -2)
def cum_mass(nu):
    integ = 4 * np.pi * XU ** 3 * nu
    c = np.concatenate([[0.0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(np.log(XU)))])
    c += 4 * np.pi / 3 * XU[0] ** 3 * nu[0]
    return c / c[-1]
def interp_loglog(xq, x, y, floor=1e-300):
    return np.exp(np.interp(np.log(xq), np.log(x), np.log(np.maximum(y, floor)), left=np.log(max(y[0], floor)), right=np.log(floor)))

# =============================================================================== fields and Jeans
RG = None
def field(model, prof, Re, Ms, a0_si=None, dhost=None):
    """g(r) on the master grid RG (kpc), (km/s)^2/kpc. model: 'N', 'B', 'iso', 'efe'."""
    m = np.interp(np.log(RG / Re), np.log(XU), prof["m"], left=0.0, right=1.0)
    gN = GK * Ms * m / RG ** 2
    if model == "N": return gN
    a0 = a0k(a0_si)
    if MUT == "M1" and model in ("B", "iso"):        # M1: law slot set to Newton
        return gN
    gi = a0 * gl(gN / a0)
    if model == "iso": return gi
    if model == "B":
        gh = a0 * float(gl(GK * MH_1052 / dhost ** 2 / a0)); K = 3.0 * gh / dhost
        lr, lh = np.log(RG), np.log(gi / RG)
        hfun = lambda r: np.exp(np.interp(np.log(r), lr, lh))
        rJ = float(solve_rJ(hfun, np.array(K))) if K > 0 else np.inf
        if not np.isfinite(rJ) or rJ >= RG[-1]: return gi
        giJ = float(np.exp(np.interp(math.log(rJ), lr, np.log(gi)))); gNJ = float(np.exp(np.interp(math.log(rJ), lr, np.log(gN))))
        return np.where(RG > rJ, gN + (giJ - gNJ) * rJ ** 2 / RG ** 2, gi)
    if model == "efe":
        e_act = float(gl(GK * MH_1052 / dhost ** 2 / a0)); eN = solve_e_N(e_act)
        return a0 * (gl(gN / a0 + eN) - float(gl(eN)))
    raise ValueError(model)

def jeans(g, nu_r, beta, Rq):
    """projected sigma_los^2(R) and Sigma(R) for tracer density nu_r on RG in field g; constant beta."""
    integ = RG ** (2 * beta + 1) * nu_r * g
    lr = np.log(RG)
    seg = 0.5 * (integ[1:] + integ[:-1]) * np.diff(lr)
    F = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    f = RG ** (-2 * beta) * F                                  # nu sigma_r^2
    Rq = np.atleast_1d(np.asarray(Rq, float))
    I = np.empty(Rq.shape); S = np.empty(Rq.shape)
    lf = np.log(np.maximum(f, 1e-300)); ln_ = np.log(np.maximum(nu_r, 1e-300))
    fac = 1.0 if MUT == "M2" else 2.0                               # M2: factor 2 dropped (applied to I only)
    for k, R in enumerate(Rq):
        T = math.acosh(max(RG[-1] / R, 1.0 + 1e-12)); t = np.linspace(0, T, 3000); ch = np.cosh(t); r = R * ch
        fr = np.exp(np.interp(np.log(r), lr, lf)); nr = np.exp(np.interp(np.log(r), lr, ln_))
        I[k] = fac * _trapz((1 - beta / ch ** 2) * fr * r, t)
        S[k] = 2.0 * _trapz(nr * r, t)
    return I, S

def aperture_sig(g, nu_r, beta, ap, Re):
    """luminosity-weighted sigma over an aperture: ('box', wx, wy) or ('circ', R) in kpc."""
    Rt = np.geomspace(2e-3 * Re, 6 * Re, 90)
    I, S = jeans(g, nu_r, beta, Rt)
    if ap[0] == "box":
        xs = np.linspace(-ap[1] / 2, ap[1] / 2, 81); ys = np.linspace(-ap[2] / 2, ap[2] / 2, 81)
        X, Y = np.meshgrid(xs, ys); R = np.hypot(X, Y).ravel(); w = np.ones_like(R)
    else:
        R = np.linspace(0, ap[1], 400)[1:]; w = R
    R = np.maximum(R, Rt[0])
    Ii = np.interp(np.log(R), np.log(Rt), I); Si = np.interp(np.log(R), np.log(Rt), S)
    return math.sqrt(np.sum(w * Ii) / np.sum(w * Si))

# =============================================================================== data (transcribed; see FROZEN_CRITERIA.md)
def sym(v, lo, hi): return (v, 0.5 * (abs(lo) + abs(hi)))
DF2_GC = {  # name: (ra, dec, {inst: (v, e)})   K = Keck vD18 (+GC98 erratum), F = FLAMES, M = MUSE Fahrion, E = MUSE Emsellem
 "GC39": (40.43778, -8.42357, dict(F=sym(1800.6, 1.8, 1.3), K=sym(1818.0, 7, 7))),
 "GC59": (40.45037, -8.41578, dict(F=sym(1783.4, 2.8, 3.2), K=sym(1799.0, 15, 16))),
 "GC71": (40.43809, -8.40620, dict(F=sym(1794.4, 3.7, 4.1), K=sym(1805.0, 8, 6))),
 "GC73": (40.45093, -8.40486, dict(M=sym(1802.9, 3.7, 2.4), F=sym(1797.5, 1.3, 1.6), E=sym(1803.8, 3.0, 2.8), K=sym(1814.0, 3, 3))),
 "GC77": (40.44396, -8.40371, dict(M=sym(1791.0, 4.1, 4.2), F=sym(1800.0, 1.4, 1.0), E=sym(1792.6, 4.7, 4.4), K=sym(1804.0, 6, 6))),
 "GC85": (40.44896, -8.40147, dict(M=sym(1788.5, 3.8, 6.4), F=sym(1792.1, 0.9, 0.8), E=sym(1786.3, 4.8, 4.3), K=sym(1801.0, 6, 5))),
 "GC91": (40.42571, -8.39813, dict(F=sym(1796.7, 3.3, 4.9), K=sym(1802.0, 10, 10))),
 "GC92": (40.44536, -8.39741, dict(M=sym(1775.8, 5.9, 5.6), F=sym(1780.2, 1.0, 1.3), E=sym(1775.5, 4.2, 6.2), K=sym(1789.0, 7, 6))),
 "GC93": (40.44467, -8.39743, dict(M=sym(1812.4, 10.1, 6.6), E=sym(1819.1, 6.8, 7.7))),
 "GC98": (40.44726, -8.39293, dict(M=sym(1773.3, 8.4, 8.8), F=sym(1777.4, 5.2, 4.3), E=sym(1786.3, 11.6, 7.4), K=sym(1784.0, 10, 10), K0=sym(1764.0, 14, 11))),
 "GC101": (40.43832, -8.39104, dict(F=sym(1836.0, 2.6, 3.3), K=sym(1800.0, 14, 13))),
 "GCNEW2": (40.44836, -8.40506, dict(M=sym(1793.0, 9.4, 9.8))),
 "GCNEW3": (40.44264, -8.40203, dict(M=sym(1798.3, 7.7, 6.0), E=sym(1788.7, 10.9, 16.9))),
 "GCNEW4": (40.45166, -8.40222, dict(M=sym(1811.6, 15.4, 14.8))),
 "GCNEW5": (40.44270, -8.40079, dict(M=sym(1804.9, 7.2, 9.4))),
 "GCNEW9": (40.44205, -8.40753, dict(M=sym(1794.3, 10.7, 14.4))),
}
DF2_PN = {"PN1": (40.44758, -8.39473, dict(E=sym(1790.8, 1.8, 2.0))),
          "PN2": (40.44164, -8.39639, dict(E=sym(1786.4, 5.9, 7.2))),
          "PN3": (40.44305, -8.40783, dict(E=sym(1766.4, 7.1, 10.2)))}
def hms(h, m, s): return 15 * (h + m / 60 + s / 3600)
def dms(d, m, s): return -(abs(d) + m / 60 + s / 3600)
DF4_GC = {
 "GC-2726": (hms(2, 39, 16.75), dms(8, 6, 16.7), dict(K=sym(1441.2, 4.8, 4.9)), 4.69),
 "GC-2537": (hms(2, 39, 12.53), dms(8, 6, 41.4), dict(K=sym(1451.0, 3.3, 3.6)), 4.08),
 "GC-2239": (hms(2, 39, 15.23), dms(8, 6, 53.0), dict(K=sym(1457.1, 5.5, 4.6)), 0.57),
 "GC-1968": (hms(2, 39, 15.25), dms(8, 6, 58.8), dict(K=sym(1445.4, 2.3, 2.6)), 0.20),
 "GC-1790": (hms(2, 39, 17.24), dms(8, 7, 6.7), dict(K=sym(1438.4, 4.6, 4.8)), 3.17),
 "GC-1452": (hms(2, 39, 18.23), dms(8, 7, 24.1), dict(K=sym(1445.5, 4.1, 4.0)), 5.13),
 "GC-943": (hms(2, 39, 16.98), dms(8, 8, 5.3), dict(K=sym(1445.1, 5.2, 5.0)), 7.01),
}
GAL = {
 "DF2": dict(n=0.6, Re20=2.0, Ms20=2.0e8, dproj20=79.3, D=(21.7, 1.2), cen=(40.44542, -8.40333), vref=1795.0,
             stars={"KCWI": (8.5, 2.3, 3.1, ("box", 20.4, 16.5)), "MUSE*": (10.8, 3.2, 4.0, ("circR", None))}),
 "DF4": dict(n=0.79, Re20=1.6, Ms20=1.5e8, dproj20=165.3, D=(20.0, 1.6), cen=(hms(2, 39, 15.11), dms(8, 6, 58.6)), vref=1445.0,
             stars={"KCWI": (8.0, 2.3, 1.9, ("box", 12.25, 20.4))}),
}
V_GRP, S_GRP = 1438.0, 128.0
INST_ORDER = ["K", "F", "M", "E", "K0"]

def geom(cen, ra, dec):
    """angular radius (arcsec) and position angle (rad, N through E)."""
    dx = (ra - cen[0]) * math.cos(math.radians(cen[1])) * 3600; dy = (dec - cen[1]) * 3600
    return math.hypot(dx, dy), math.atan2(dx, dy)

def tracer_set(gal, setname):
    """returns list of tracers: dict(name, kind 'GC'/'PN', R_as, th, meas {inst: (v, e)}) and the list of stellar terms."""
    G_ = GAL[gal]; out = []
    if gal == "DF2":
        use = {"S0": ("KFM", True, ["KCWI", "MUSE*"]), "S1": ("K", False, []), "S2": ("K0", False, []), "S3": ("F3", False, []),
               "S4": ("KFM", False, []), "S5": ("", False, ["KCWI", "MUSE*"]), "S6": ("", False, ["KCWI"]),
               "S7": ("E", True, ["MUSE*"])}[setname]
        insts, pne, stars = use
        for nm, (ra, de, ms) in DF2_GC.items():
            R, th = geom(G_["cen"], ra, de)
            if insts == "KFM": mm = {k: ms[k] for k in ("K", "F", "M") if k in ms}
            elif insts == "K": mm = {"K": ms["K"]} if "K" in ms else {}
            elif insts == "K0":
                mm = {"K": ms["K0"]} if "K0" in ms else ({"K": ms["K"]} if "K" in ms else {})
            elif insts == "F3": mm = {"F": ms["F"]} if "F" in ms else ({"M": ms["M"]} if "M" in ms else {})
            elif insts == "E": mm = {"E": ms["E"]} if "E" in ms else {}
            else: mm = {}
            if mm: out.append(dict(name=nm, kind="GC", R_as=R, th=th, meas=mm))
        if pne:
            for nm, (ra, de, ms) in DF2_PN.items():
                R, th = geom(G_["cen"], ra, de); out.append(dict(name=nm, kind="PN", R_as=R, th=th, meas=dict(ms)))
    else:
        use = {"S0": (True, ["KCWI"]), "S1": (True, []), "S2": (False, ["KCWI"])}[setname]
        if use[0]:
            for nm, (ra, de, ms, Rk) in DF4_GC.items():
                R, th = geom(G_["cen"], ra, de); out.append(dict(name=nm, kind="GC", R_as=R, th=th, meas=dict(ms), R_tab_kpc20=Rk))
        stars = use[1]
    return out, stars

# =============================================================================== measurement patterns
def patterns(X, E, DL, valid, s, fb, sbad, mut3=False):
    """X (..., Ntr, J) velocities - vref; E, DL, valid (Ntr, J). Returns LW (..., Ntr, P), M, T2 for the 2^J good/failed patterns.
    Each pattern: product over valid measurements of N(x_j - delta_j | u, var_j) times its prior weight = exp(LW) N(u | M, T2)."""
    J = E.shape[-1]; P_ = 2 ** J
    bits = ((np.arange(P_)[:, None] >> np.arange(J)[None, :]) & 1).astype(bool)          # (P, J)
    sv = s * s if mut3 else s
    var = np.where(bits[None, :, :], sbad ** 2, (sv * E[:, None, :]) ** 2)              # (Ntr, P, J)
    with np.errstate(divide="ignore"):
        lw = np.where(bits[None], math.log(fb) if fb > 0 else -np.inf, math.log(1 - fb))
    lw = np.where(valid[:, None, :], lw, np.where(bits[None], -np.inf, 0.0))            # invalid: only the 'good' bit, weight 1
    prec = np.where(valid[:, None, :], 1.0 / var, 0.0)
    x = np.nan_to_num(X - DL)[..., :, None, :]                                           # (..., Ntr, 1, J)
    tp = prec.sum(-1); T2 = 1.0 / tp
    Mx = (x * prec).sum(-1) * T2
    lnC = (np.where(valid[:, None, :], -0.5 * np.log(2 * np.pi * var), 0.0)).sum(-1) - 0.5 * (x ** 2 * prec).sum(-1) \
          + 0.5 * np.log(2 * np.pi * T2) + 0.5 * Mx ** 2 / T2
    LW = lw.sum(-1) + lnC
    return LW, Mx, np.broadcast_to(T2, LW.shape)

def pack(tracers, vref, delta, s, fb, sbad=30.0, mut3=False):
    insts = [k for k in INST_ORDER if any(k in t["meas"] for t in tracers)]
    J = max(1, len(insts)); N = len(tracers)
    X = np.full((N, J), np.nan); E = np.ones((N, J)); DL = np.zeros((N, J)); V = np.zeros((N, J), bool)
    for i, t in enumerate(tracers):
        for j, k in enumerate(insts):
            if k in t["meas"]:
                X[i, j], E[i, j] = t["meas"][k]; X[i, j] -= vref; DL[i, j] = delta.get(k, 0.0); V[i, j] = True
    return dict(X=X, E=E, DL=DL, V=V, insts=insts, s=s, fb=fb, sbad=sbad, mut3=mut3)

def lnN(x, mu, var): return -0.5 * np.log(2 * np.pi * var) - 0.5 * (x - mu) ** 2 / var

# =============================================================================== instrument fit (repeat measurements only)
def fit_instruments(X, E, V, insts, fb, grid=None, mut3=False):
    """max-likelihood (delta_K, delta_F, s) from repeat measurements; MUSE frame = 0. X (..., N, J)."""
    dK = np.arange(0.0, 25.01, 0.5); dF = np.arange(-10.0, 15.01, 0.5); ss = np.arange(0.8, 3.01, 0.05)
    multi = V.sum(-1) >= 2
    Xm, Em, Vm = X[..., multi, :], E[multi], V[multi]
    jK = insts.index("K") if "K" in insts else None; jF = insts.index("F") if "F" in insts else None
    best = None
    # coarse-to-fine: profile s on its grid for each (dK, dF)
    res = np.full((len(dK), len(dF), len(ss)) + Xm.shape[:-2], -np.inf)
    for a, dk in enumerate(dK):
        for b, df in enumerate(dF):
            DL = np.zeros(Em.shape)
            if jK is not None: DL[:, jK] = dk
            if jF is not None: DL[:, jF] = df
            for c, s in enumerate(ss):
                LW, _, _ = patterns(Xm, Em, DL, Vm, s, fb, 30.0, mut3)
                res[a, b, c] = logsumexp(LW, axis=-1).sum(-1)
    flat = res.reshape(-1, *res.shape[3:])
    idx = np.argmax(flat, axis=0)
    a, b, c = np.unravel_index(idx, res.shape[:3])
    return dK[a], dF[b], np.maximum(ss[c], 1.0), ss[c]

# =============================================================================== model sigmas per configuration
PROF = {}
def gal_struct(gal, D, ups):
    G_ = GAL[gal]; f = D / 20.0
    return G_["Re20"] * f, G_["Ms20"] * f * f * ups / 2.0, G_["dproj20"] * f

def model_sigmas(gal, tracers, stars, model, a0_si, D, ups, beta, fgc):
    """sigma_model^2 at each discrete tracer and sigma_ap for each stellar term."""
    Re, Ms, dh = gal_struct(gal, D, ups)
    prof = PROF[gal]
    g = field(model, prof, Re, Ms, a0_si, dh)
    kpc_as = D * 1000 * ARCSEC
    sig2 = np.zeros(len(tracers))
    for kind, Ret in (("GC", fgc * Re), ("PN", Re)):
        idx = [i for i, t in enumerate(tracers) if t["kind"] == kind]
        if not idx: continue
        nu_r = interp_loglog(RG / Ret, XU, prof["nu"])
        R = np.array([max(tracers[i]["R_as"] * kpc_as, 1e-3) for i in idx])
        I, S = jeans(g, nu_r, beta, R)
        sig2[idx] = I / S
    sap = []
    nu_s = interp_loglog(RG / Re, XU, prof["nu"])
    for k in stars:
        so, ep, em, ap = GAL[gal]["stars"][k]
        apk = ("box", ap[1] * kpc_as, ap[2] * kpc_as) if ap[0] == "box" else ("circ", Re)
        sap.append((aperture_sig(g, nu_s, beta, apk, Re), so, ep, em))
    return sig2, sap

def star_ll(sap, lam=1.0, obs=None):
    tot = 0.0
    for k, (sm, so, ep, em) in enumerate(sap):
        if obs is not None: so = obs[..., k]
        smm = lam * sm
        e = np.where(smm > so, ep, em)
        tot = tot - 0.5 * ((smm - so) / e) ** 2
    return tot

# =============================================================================== likelihood
VS = np.arange(-25.0, 25.01, 1.0); VROT = np.linspace(0, 10, 5); TH0 = np.linspace(0, 2 * np.pi, 12, endpoint=False)
GH_Z, GH_W = np.polynomial.hermite_e.hermegauss(7); GH_W = GH_W / GH_W.sum()

def disc_ll(pk, LWMT, th, sig2, fint, intm, vs, vrot, th0, vcen):
    """sum over tracers of ln L_i on the grid (vs, vrot, th0). LWMT = (LW, M, T2) (Ntr, P)."""
    LW, M, T2 = LWMT
    if LW.shape[0] == 0: return np.zeros((len(vs), len(vrot), len(th0)))
    sn = np.sin(th[None, :] - th0[:, None])                                        # (Nth, Ntr)
    mu = (vcen + vs)[:, None, None, None] + vrot[None, :, None, None] * sn[None, None, :, :]
    var = np.maximum(sig2[None, None, :] - (vrot[:, None, None] * sn[None, :, :]) ** 2, 1.0)   # (NV, Nth, Ntr)
    lm = logsumexp(LW + lnN(M, mu[..., None], var[None, ..., None] + T2), axis=-1)  # (Nv, NV, Nth, Ntr)
    if fint > 0:
        if intm == "group": li = logsumexp(LW + lnN(M, V_GRP - pk["vref"], S_GRP ** 2 + T2), axis=-1)
        else: li = logsumexp(LW, axis=-1) - math.log(600.0)
        l = np.logaddexp(math.log(1 - fint) + lm, math.log(fint) + li)
    else:
        l = lm
    return l.sum(-1)

def marginal(gal, tracers, stars, pk, LWMT, model, a0_si, cfg, Dfix=None):
    """returns (ln marginal likelihood, ln max likelihood, best (D index, vsys))."""
    D0, sD = GAL[gal]["D"]
    nodes = [(Dfix, 1.0)] if Dfix is not None else [(D0 + z * sD, w) for z, w in zip(GH_Z, GH_W)]
    th = np.array([t["th"] for t in tracers]); vcen = pk["vcen"]
    lml, lmax = [], -np.inf
    for D, w in nodes:
        sig2, sap = model_sigmas(gal, tracers, stars, model, a0_si, D, cfg["ups"], cfg["beta"], cfg["fgc"])
        dl = disc_ll(pk, LWMT, th, sig2, cfg["fint"], cfg["intm"], VS, VROT, TH0, vcen) + star_ll(sap)
        lml.append(math.log(w) + logsumexp(dl) - math.log(dl.size)); lmax = max(lmax, float(dl.max()))
    return float(logsumexp(lml)), lmax

# ---------------- p-value machinery (V = 0, nuisances central, D at centre; profile over v_sys and lambda)
LAMS = np.linspace(0.1, 1.0, 46); VSP = np.arange(-15.0, 15.01, 1.0)
def T_stat(LW, M, T2, sig2, sap_list, obs_star, fint, intm, vref, vcen):
    """LW, M, T2: (Nm, Ntr, P); obs_star (Nm, Nst). returns T (Nm,)."""
    Nm = LW.shape[0]
    tot = np.zeros((Nm, len(LAMS)))
    if LW.shape[1] > 0:
        var = (LAMS[:, None] ** 2) * sig2[None, :]                                   # (Nl, Ntr)
        mu = vcen[:, None] + VSP[None, :]                                           # (Nm, Nv)
        lm = logsumexp(LW[:, None, None] + lnN(M[:, None, None], mu[:, None, :, None, None], var[None, :, None, :, None] + T2[:, None, None]), axis=-1)
        if fint > 0:
            if intm == "group": li = logsumexp(LW + lnN(M, V_GRP - vref, S_GRP ** 2 + T2), axis=-1)
            else: li = logsumexp(LW, axis=-1) - math.log(600.0)
            lm = np.logaddexp(math.log(1 - fint) + lm, math.log(fint) + li[:, None, None, :])
        tot = tot + lm.sum(-1).max(-1)                                              # profile v_sys
    if sap_list:
        for k, (sm, so, ep, em) in enumerate(sap_list):
            so_ = obs_star[:, k][:, None]; smm = LAMS[None, :] * sm
            e = np.where(smm > so_, ep, em); tot = tot - 0.5 * ((smm - so_) / e) ** 2
    return 2 * (tot.max(-1) - tot[:, -1])

def simulate(rng, Nm, tracers, pk, sig2, sap, fint, intm, vsys):
    """mock measurements with the real measurement structure. returns X (Nm, Ntr, J) and star obs (Nm, Nst)."""
    N = len(tracers); X = np.full((Nm, N, pk["E"].shape[1]), np.nan)
    if N:
        mem = rng.random((Nm, N)) >= fint
        u_m = vsys + rng.standard_normal((Nm, N)) * np.sqrt(sig2)[None, :]
        if intm == "group": u_i = (V_GRP - pk["vref"]) + rng.standard_normal((Nm, N)) * S_GRP
        else: u_i = vsys + rng.uniform(-300, 300, (Nm, N))
        u = np.where(mem, u_m, u_i)
        bad = rng.random(X.shape) < pk["fb"]
        noise = np.where(bad, rng.standard_normal(X.shape) * pk["sbad"], rng.standard_normal(X.shape) * pk["E"][None] * pk["s"])
        X = np.where(pk["V"][None], u[..., None] + pk["DL"][None] + noise, np.nan)
    so = np.zeros((Nm, len(sap)))
    for k, (sm, o, ep, em) in enumerate(sap):
        z = rng.standard_normal(Nm)
        so[:, k] = np.maximum(np.where(z < 0, sm + z * ep, sm + z * em), 0.0)   # below the model: e+ side
    return X, so

def p_value(gal, tracers, stars, pk, model, a0_si, cfg, Tobs_args, nmock, seed, chunk=40):
    """parametric bootstrap p of T under 'model' at central nuisances; returns (T_obs, p, n_exceed, nmock, p_asym)."""
    D0 = cfg.get("Dfix") or GAL[gal]["D"][0]
    sig2, sap = model_sigmas(gal, tracers, stars, model, a0_si, D0, cfg["ups"], cfg["beta"], cfg["fgc"])
    LW, M, T2 = patterns(pk["X"], pk["E"], pk["DL"], pk["V"], pk["s"], pk["fb"], pk["sbad"], pk["mut3"])
    obs_star = np.array([[GAL[gal]["stars"][k][0] for k in stars]]) if stars else np.zeros((1, 0))
    vcen0 = np.array([pk["vcen"]])
    Tobs = float(T_stat(LW[None], M[None], T2[None], sig2, sap, obs_star, cfg["fint"], cfg["intm"], pk["vref"], vcen0)[0])
    # best-fit v_sys under the model (lambda = 1) for the mocks
    if len(tracers):
        lmv = logsumexp(LW[None] + lnN(M[None], (pk["vcen"] + VSP)[:, None, None], sig2[None, :, None] + T2[None]), axis=-1).sum(-1)
        vsys = pk["vcen"] + VSP[int(np.argmax(lmv))]
    else: vsys = pk["vcen"]
    rng = np.random.default_rng(seed); Ts = []
    for c0 in range(0, nmock, chunk):
        n = min(chunk, nmock - c0)
        Xm, som = simulate(rng, n, tracers, pk, sig2, sap, cfg["fint"], cfg["intm"], vsys)
        if len(tracers):
            LWm, Mm, T2m = patterns(Xm, pk["E"], pk["DL"], pk["V"], pk["s"], pk["fb"], pk["sbad"], pk["mut3"])
            vc = np.round(np.nanmean(np.where(pk["V"][None], Xm - pk["DL"][None], np.nan), axis=(1, 2)))
        else:
            LWm = Mm = T2m = np.zeros((n, 0, 1)); vc = np.zeros(n)
        Ts.append(T_stat(LWm, Mm, np.asarray(T2m), sig2, sap, som, cfg["fint"], cfg["intm"], pk["vref"], vc))
    Ts = np.concatenate(Ts); k = int(np.sum(Ts >= Tobs - 1e-9))
    from scipy.stats import chi2
    pa = 0.5 * float(chi2.sf(Tobs, 1)) if Tobs > 0 else 1.0
    return dict(T_obs=Tobs, p=max(k, 0) / nmock, n_exceed=k, nmock=nmock, p_asym=pa, sigma_pred_tr=np.sqrt(sig2).round(2).tolist(),
                sigma_ap=[round(x[0], 2) for x in sap])

# =============================================================================== configuration helpers
CENTRAL = dict(ups=2.0, beta=0.0, fgc=1.5, fint=0.02, intm="group", fb=0.05, sfac=1.0, set="S0", Dfix=None)
def make_pack(gal, setname, cfg, inst):
    tr, st = tracer_set(gal, setname)
    s = inst["s"] * cfg["sfac"] if cfg["sfac"] != "one" else 1.0
    pk = pack(tr, GAL[gal]["vref"], {"K": inst["dK"], "F": inst["dF"], "K0": inst["dK"]} if gal == "DF2" else {}, s, cfg["fb"], mut3=False)
    if tr:
        LWMT = patterns(pk["X"], pk["E"], pk["DL"], pk["V"], pk["s"], pk["fb"], pk["sbad"])
        pk["vcen"] = float(np.round(np.nanmean(np.where(pk["V"], pk["X"] - pk["DL"], np.nan))))
    else:
        LWMT = (np.zeros((0, 1)), np.zeros((0, 1)), np.ones((0, 1))); pk["vcen"] = 0.0
    pk["vref"] = GAL[gal]["vref"]
    return tr, st, pk, LWMT

def word(lr, p):
    if lr < 1 / 100 and p < 0.003: return "FORM B EXCLUDED"
    if lr < 1 / 10 and p < 0.05: return "FORM B DISFAVOURED"
    return "NO VERDICT"

# =============================================================================== known-answer tests
def run_ka():
    global RG
    KA = {}; ok_all = True
    def check(name, ok, msg):
        nonlocal ok_all
        ok_all &= bool(ok); KA[name] = dict(ok=bool(ok), msg=msg); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
    P("\n================ known-answer tests (mock data only)")
    # KA1
    worst = 0.0
    for n in (0.6, 0.79, 1.0, 4.0):
        pr = sersic_unit(n) if n not in (0.6, 0.79) else PROF["DF2" if n == 0.6 else "DF4"]
        Rq = np.geomspace(0.05, 5, 25); Sn = []
        for R in Rq:
            t = np.linspace(0, math.acosh(XU[-1] / R), 6000); r = R * np.cosh(t)
            Sn.append(2 * _trapz(interp_loglog(r, XU, pr["nu"]) * r, t))
        Sn = np.array(Sn); Sa = pr["Sig"](Rq)
        rel = np.max(np.abs(Sn / Sa - 1)); worst = max(worst, rel)
    check("KA1", worst < 0.01, f"Abel-deprojected Sersic n 0.6/0.79/1/4 re-projects within {worst:.2e} over 0.05-5 R_e (line 0.01)")
    # KA2 Plummer Newton
    pl = plummer_unit(); a = 2.0; M = 1e8
    RG = np.geomspace(1e-4, 3000.0, 1600)
    m = np.interp(np.log(RG / a), np.log(XU), pl["m"], left=0.0, right=1.0); gN = GK * M * m / RG ** 2
    nu_r = interp_loglog(RG / a, XU, pl["nu"])
    I, S = jeans(gN, nu_r, 0.0, np.array([1e-3 * a]))
    s2 = I[0] / S[0]; s2a = 3 * math.pi * GK * M / (64 * a)
    Ip, Sp = jeans(gN, nu_r, 0.5, np.array([0.1 * a, 3 * a])); Im, Sm = jeans(gN, nu_r, -0.5, np.array([0.1 * a, 3 * a]))
    I0, S0 = jeans(gN, nu_r, 0.0, np.array([0.1 * a, 3 * a]))
    dpi = (Ip / Sp - I0 / S0) * (Im / Sm - I0 / S0)
    check("KA2", abs(s2 / s2a - 1) < 0.01 and np.all(dpi < 0), f"Plummer sigma_los^2(0) {s2:.4f} vs 3piGM/64a {s2a:.4f} (rel {s2 / s2a - 1:+.2e}); beta +-0.5 move sigma in opposite directions at 0.1a and 3a: {bool(np.all(dpi < 0))}")
    # KA3 RB2 vir_B and df_E
    rels = []
    for nm in ("DF2", "DF4"):
        gg_ = DFG[nm]
        for foot, a0s in A0.items():
            r12 = R12 * gg_["Re"]; aP = r12 / 1.30477
            y = GK * gg_["Ms"] / aP ** 2 / a0k(a0s)
            g = a0k(a0s) * gl(GK * gg_["Ms"] * np.interp(np.log(RG / aP), np.log(XU), pl["m"], left=0, right=1) / RG ** 2 / a0k(a0s))
            if MUT == "M1": g = GK * gg_["Ms"] * np.interp(np.log(RG / aP), np.log(XU), pl["m"], left=0, right=1) / RG ** 2
            nu_r = interp_loglog(RG / aP, XU, pl["nu"])
            Rt = np.geomspace(1e-3 * aP, 200 * aP, 300); I, S = jeans(g, nu_r, 0.0, Rt)
            glob = _trapz(I * Rt * Rt, np.log(Rt)) / _trapz(S * Rt * Rt, np.log(Rt))
            ref = vir_B(y, np.inf) * a0k(a0s) * aP
            rels.append(abs(glob / ref - 1))
    E = {(nm, f): df_E(nm, A0[f], "B")[0] / LN10 for nm in ("DF2", "DF4") for f in A0}
    target = {("DF2", "canonical"): -0.743, ("DF2", "alt"): -0.781, ("DF4", "canonical"): -0.943, ("DF4", "alt"): -0.981}
    dE = max(abs(E[k] - target[k]) for k in target)
    check("KA3", max(rels) < 0.005 and dE <= 0.003, f"Jeans global sigma^2 vs RB2 vir_B max rel {max(rels):.2e} (line 5e-3); RB2 df_E residuals "
          + ", ".join(f"{k[0]} {k[1]} {E[k]:+.3f}" for k in target) + f" (max |d| {dE:.4f}, line 0.003)")
    # set the master grid for galaxies
    RG = np.geomspace(1e-4, 3000.0, 1600)
    # KA4 instrument recovery on DF2 measurement structure
    tr, _ = tracer_set("DF2", "S4"); pk = pack(tr, 1795.0, {}, 1.0, 0.05)
    rng = np.random.default_rng(2208); Nm = 200   # A1: fresh seed (1104 was the diagnostic)
    u = rng.standard_normal((Nm, len(tr))) * 10.0
    insts = pk["insts"]; DLp = np.zeros(pk["E"].shape)
    DLp[:, insts.index("K")] = 12.0; DLp[:, insts.index("F")] = 4.0
    bad = rng.random((Nm,) + pk["E"].shape) < 0.05
    noise = np.where(bad, rng.standard_normal(bad.shape) * 30.0, rng.standard_normal(bad.shape) * pk["E"][None] * 1.5)
    Xm = np.where(pk["V"][None], u[..., None] + DLp[None] + noise, np.nan)
    dK, dF, s, s_raw = fit_instruments(Xm, pk["E"], pk["V"], insts, 0.05, mut3=(MUT == "M3"))
    md = (float(np.median(dK)), float(np.median(dF)), float(np.median(s_raw) / SBIAS))
    check("KA4", abs(md[0] - 12) <= 2 and abs(md[1] - 4) <= 2 and abs(md[2] - 1.5) <= 0.15,
          f"[A1: seed 2208, s corrected by /{SBIAS}] planted (12, 4, 1.5) recovered medians ({md[0]:.2f}, {md[1]:.2f}, {md[2]:.3f}) over {Nm} mocks")
    KA["KA4_values"] = md
    return ok_all, KA

def ka5(INST):
    """discrimination and calibration on mocks of DF2 / DF4 S0 structure (canonical)."""
    res = {}; ok = True
    for gal in ("DF2", "DF4"):
        cfg = dict(CENTRAL); tr, st, pk, LWMT = make_pack(gal, "S0", cfg, INST)
        D0 = GAL[gal]["D"][0]
        sigB, sapB = model_sigmas(gal, tr, st, "B", A0["canonical"], D0, 2.0, 0.0, 1.5)
        sigN, sapN = model_sigmas(gal, tr, st, "N", None, D0, 2.0, 0.0, 1.5)
        out = {}
        for truth, (sg, sp) in (("B", (sigB, sapB)), ("N", (sigN, sapN))):
            rng = np.random.default_rng(5150 + (gal == "DF4") * 7 + (truth == "N"))
            n = 200
            Xm, som = simulate(rng, n, tr, pk, sg, sp, cfg["fint"], cfg["intm"], pk["vcen"])
            lnlr = []; Tm = []
            for k in range(n):
                pk2 = dict(pk); pk2["X"] = Xm[k]
                L2 = patterns(Xm[k], pk["E"], pk["DL"], pk["V"], pk["s"], pk["fb"], pk["sbad"])
                pk2["vcen"] = float(np.round(np.nanmean(np.where(pk["V"], Xm[k] - pk["DL"], np.nan))))
                stars_obs = som[k]
                lB = lN = 0.0
                for mdl, a0s, sgm, spm in (("B", A0["canonical"], sigB, sapB), ("N", None, sigN, sapN)):
                    th = np.array([t["th"] for t in tr])
                    dl = disc_ll(pk2, L2, th, sgm, cfg["fint"], cfg["intm"], VS, VROT, TH0, pk2["vcen"])
                    spm2 = [(a_, stars_obs[j], b_, c_) for j, (a_, _, b_, c_) in enumerate(spm)]
                    dl = dl + star_ll(spm2)
                    v = float(logsumexp(dl) - math.log(dl.size))
                    if mdl == "B": lB = v
                    else: lN = v
                lnlr.append(lB - lN)
                # T under B for calibration
                Tm.append(float(T_stat(L2[0][None], L2[1][None], np.asarray(L2[2])[None], sigB, sapB, stars_obs[None], cfg["fint"], cfg["intm"], pk["vref"], np.array([pk2["vcen"]]))[0]))
            lnlr = np.array(lnlr); Tm = np.array(Tm)
            out[truth] = dict(median_lnLR=float(np.median(lnlr)), frac_lnLR_lt_ln100=float(np.mean(lnlr < -math.log(100))), T=Tm)
        # calibration: p of each B-truth mock against an independent B-truth null set
        rngc = np.random.default_rng(777 + (gal == "DF4"))
        Xn, son = simulate(rngc, 1000, tr, pk, sigB, sapB, cfg["fint"], cfg["intm"], pk["vcen"])
        LWn, Mn, T2n = patterns(Xn, pk["E"], pk["DL"], pk["V"], pk["s"], pk["fb"], pk["sbad"])
        vcn = np.round(np.nanmean(np.where(pk["V"][None], Xn - pk["DL"][None], np.nan), axis=(1, 2)))
        Tn = T_stat(LWn, Mn, np.asarray(T2n), sigB, sapB, son, cfg["fint"], cfg["intm"], pk["vref"], vcn)
        pB = np.array([np.mean(Tn >= t - 1e-9) for t in out["B"]["T"]])
        pNm = np.array([np.mean(Tn >= t - 1e-9) for t in out["N"]["T"]])
        fr = float(np.mean(pB < 0.05)); powN = float(np.mean(pNm < 0.003))
        # planted interloper robustness
        rng = np.random.default_rng(99 + (gal == "DF4"))
        Xm, som = simulate(rng, 1, tr, pk, sigB, sapB, 0.0, cfg["intm"], pk["vcen"])
        dd = []
        for planted in (False, True):
            X1 = Xm[0].copy()
            if planted:
                j0 = int(np.argmax(pk["V"][0])); X1[0, :] = np.where(pk["V"][0], X1[0, :] + 50.0, np.nan)
            L2 = patterns(X1, pk["E"], pk["DL"], pk["V"], pk["s"], pk["fb"], pk["sbad"])
            vc = float(np.round(np.nanmean(np.where(pk["V"], X1 - pk["DL"], np.nan)))); pk2 = dict(pk)
            th = np.array([t["th"] for t in tr]); ll = []
            for sgm, spm in ((sigB, sapB), (sigN, sapN)):
                dl = disc_ll(pk2, L2, th, sgm, cfg["fint"], cfg["intm"], VS, VROT, TH0, vc)
                dl = dl + star_ll([(a_, som[0][j], b_, c_) for j, (a_, _, b_, c_) in enumerate(spm)])
                ll.append(float(logsumexp(dl) - math.log(dl.size)))
            dd.append(ll[0] - ll[1])
        shift = dd[1] - dd[0]
        okg = out["B"]["median_lnLR"] > 0 and 0.01 <= fr <= 0.10 and out["N"]["median_lnLR"] < 0   # A1: interloper clause reported
        ok &= okg
        res[gal] = dict(B_median_lnLR=out["B"]["median_lnLR"], N_median_lnLR=out["N"]["median_lnLR"],
                        N_frac_LR_lt_1_100=out["N"]["frac_lnLR_lt_ln100"], B_frac_LR_lt_1_100=out["B"]["frac_lnLR_lt_ln100"],
                        B_frac_p_lt_0p05=fr, N_power_pB_lt_0p003=powN, interloper_shift_lnLR=shift, ok=bool(okg),
                        sigma_B=np.sqrt(sigB).round(2).tolist(), sigma_N=np.sqrt(sigN).round(2).tolist(),
                        sap_B=[x[0] for x in sapB], sap_N=[x[0] for x in sapN])
        P(f"  [{'PASS' if okg else 'FAIL'}] KA5 {gal}: B mocks median ln LR {out['B']['median_lnLR']:+.2f}, frac p_B<0.05 {fr:.3f} (0.01-0.10); "
          f"N mocks median ln LR {out['N']['median_lnLR']:+.2f} (frac LR<1/100 {out['N']['frac_lnLR_lt_ln100']:.2f}; power p_B<0.003 {powN:.2f}); "
          f"B mocks frac LR<1/100 {out['B']['frac_lnLR_lt_ln100']:.3f}; planted 50 km/s interloper shifts ln LR by {shift:+.2f} (reported under A1)")
    return ok, res

# =============================================================================== main
def main():
    global RG
    RES = dict(criteria="FROZEN_CRITERIA.md", mode=TAG)
    P(f"DFJ1 {TAG}: per-tracer likelihood for DF2 / DF4, form B vs Newton. kappa = 1/2 FITTED; not theory closed.")
    PROF["DF2"] = sersic_unit(0.6); PROF["DF4"] = sersic_unit(0.79)
    ok, KA = run_ka(); RES["KA"] = KA
    # instrument reconciliation (frozen procedure) on the real repeat measurements: model-free, needed for KA5 structure
    tr, _ = tracer_set("DF2", "S4"); pk = pack(tr, 1795.0, {}, 1.0, 0.05)
    dK, dF, s, s_raw = fit_instruments(pk["X"][None], pk["E"], pk["V"], pk["insts"], 0.05)
    INST = dict(dK=float(dK[0]), dF=float(dF[0]), s=max(1.0, float(s_raw[0]) / SBIAS), s_raw=float(s_raw[0]))
    P(f"\n  instrument fit (repeat measurements only, model-free): delta_Keck {INST['dK']:+.1f} km/s (Emsellem 2019: +12.5 +2.6 -2.5), "
      f"delta_FLAMES {INST['dF']:+.1f}, error inflation s {INST['s_raw']:.2f} (used {INST['s']:.2f})")
    RES["instruments"] = INST
    ok5, K5 = ka5(INST); RES["KA"]["KA5"] = K5; ok &= ok5
    RES["KA_all_pass"] = bool(ok)
    P(f"\n  KA all pass: {ok}   ({time.time() - T0:.0f} s)")
    if MUT:
        tgt = {"M1": not ok5, "M2": not KA["KA2"]["ok"], "M3": not KA["KA4"]["ok"]}[MUT]
        RES["MUTATE"] = dict(mutation=MUT, note="M1 law slot -> Newton (KA5 must fail); M2 projection factor 2 dropped (KA2 must fail); M3 error inflation applied twice (KA4 must fail)", bites=bool(tgt))
        P(f"  MUTATE {MUT}: bites {bool(tgt)}")
    if KA_ONLY or not ok:
        if not ok and not KA_ONLY: P("STOPPED AT KA: no real-data likelihood evaluated.")
        dump(RES); return
    real_data(RES, INST)
    dump(RES)

def dump(RES):
    def cv(x):
        if isinstance(x, (np.floating, np.integer)): return x.item()
        if isinstance(x, np.ndarray): return x.tolist()
        return str(x)
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=cv)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

def evaluate(gal, cfg, INST, nmock, seed, want_N_p=False, extra_models=False):
    tr, st, pk, LWMT = make_pack(gal, cfg["set"], cfg, INST)
    out = dict(set=cfg["set"], n_tracers=len(tr), stars=st)
    lN, lNm = marginal(gal, tr, st, pk, LWMT, "N", None, cfg, cfg["Dfix"])
    out["lnZ_N"] = lN
    for foot, a0s in A0.items():
        lB, lBm = marginal(gal, tr, st, pk, LWMT, "B", a0s, cfg, cfg["Dfix"])
        pv = p_value(gal, tr, st, pk, "B", a0s, cfg, None, nmock, seed)
        lr = math.exp(lB - lN); pB = pv["p"] if pv["n_exceed"] > 0 else 1.0 / nmock * 0.999
        out[foot] = dict(lnLR=lB - lN, LR=lr, ln_maxLR=lBm - lNm, p_B=pv["p"], n_exceed=pv["n_exceed"], nmock=nmock, p_asym=pv["p_asym"],
                         T_obs=pv["T_obs"], word=word(lr, pB), sigma_pred_tracers=pv["sigma_pred_tr"], sigma_ap=pv["sigma_ap"])
    if want_N_p:
        out["p_N"] = p_value(gal, tr, st, pk, "N", None, cfg, None, nmock, seed + 1)
    if extra_models:
        for lab, fac in (("MOND_EFE_dproj", 1.0), ("MOND_EFE_1.5dproj", 1.5)):
            GAL[gal]["dproj20"] *= fac
            lE, _ = marginal(gal, tr, st, pk, LWMT, "efe", A0_MOND, cfg, cfg["Dfix"])
            GAL[gal]["dproj20"] /= fac
            out[lab] = dict(lnLR_vs_N=lE - lN)
        lI, _ = marginal(gal, tr, st, pk, LWMT, "iso", A0_MOND, cfg, cfg["Dfix"])
        out["MOND_isolated_noEFE"] = dict(lnLR_vs_N=lI - lN)
    return out, tr, st, pk, LWMT

def real_data(RES, INST):
    P("\n================ REAL DATA (criteria frozen; KA passed)")
    R = {}
    for gal in ("DF2", "DF4"):
        P(f"\n---------------- {gal}")
        cfg = dict(CENTRAL)
        cen, tr, st, pk, LWMT = evaluate(gal, cfg, INST, 4000, 4242, want_N_p=True, extra_models=True)
        P(f"  central S0: {cen['n_tracers']} discrete tracers + stars {cen['stars']}")
        for t in tr:
            P(f"    {t['name']:8s} {t['kind']} R {t['R_as']:5.1f}\" PA {math.degrees(t['th']):6.1f}  " + ", ".join(f"{k} {v[0]:.1f}+-{v[1]:.1f}" for k, v in t["meas"].items()))
        for foot in A0:
            c = cen[foot]
            P(f"  [{foot}] LR(B/N) {c['LR']:.3e} (ln {c['lnLR']:+.2f}; max-likelihood ratio ln {c['ln_maxLR']:+.2f}); p_B {c['p_B']:.4f} "
              f"({c['n_exceed']} of {c['nmock']}; asymptotic {c['p_asym']:.2e}; T {c['T_obs']:.2f}) -> {c['word']}")
            P(f"      form B sigma at tracers (km/s, D centre): {c['sigma_pred_tracers']}; aperture {c['sigma_ap']}")
        P(f"  Newton p_N {cen['p_N']['p']:.3f} (T {cen['p_N']['T_obs']:.2f}); Newton sigma at tracers {cen['p_N']['sigma_pred_tr']}; aperture {cen['p_N']['sigma_ap']}")
        P(f"  REPORTED constant-a0 MOND (a0 1.2e-10): ln LR vs Newton with EFE at d_proj {cen['MOND_EFE_dproj']['lnLR_vs_N']:+.2f}, at 1.5 d_proj "
          f"{cen['MOND_EFE_1.5dproj']['lnLR_vs_N']:+.2f}, isolated (no EFE) {cen['MOND_isolated_noEFE']['lnLR_vs_N']:+.2f}")
        G = dict(central=cen)
        # jackknife (reported): drop each tracer and each stellar term, form B canonical vs N
        jk = {}
        for k in range(len(tr) + len(st)):
            tr2 = [t for i, t in enumerate(tr) if i != k]; st2 = [s for j, s in enumerate(st) if j + len(tr) != k]
            lab = tr[k]["name"] if k < len(tr) else st[k - len(tr)]
            pk2 = pack(tr2, GAL[gal]["vref"], {"K": INST["dK"], "F": INST["dF"]} if gal == "DF2" else {}, INST["s"], cfg["fb"])
            pk2["vcen"] = pk["vcen"]; pk2["vref"] = pk["vref"]
            L2 = patterns(pk2["X"], pk2["E"], pk2["DL"], pk2["V"], pk2["s"], pk2["fb"], pk2["sbad"]) if tr2 else (np.zeros((0, 1)),) * 3
            vals = {}
            for foot in A0:
                lB, _ = marginal(gal, tr2, st2, pk2, L2, "B", A0[foot], cfg); lN, _ = marginal(gal, tr2, st2, pk2, L2, "N", None, cfg)
                vals[foot] = (lB - lN) - cen[foot]["lnLR"]
            jk[lab] = vals
        G["jackknife_dlnLR"] = jk
        top = sorted(jk.items(), key=lambda kv: -abs(kv[1]["canonical"]))[:5]
        P("  jackknife (drop one; change in ln LR, canonical / alt), largest five: " + "; ".join(f"{k} {v['canonical']:+.2f}/{v['alt']:+.2f}" for k, v in top))
        # brackets
        edges = [("fint", 0.0), ("fint", 0.05), ("fint", 0.10), ("intm", "flat"), ("fb", 0.0), ("fb", 0.10), ("beta", -0.5), ("beta", 0.5),
                 ("fgc", 1.0), ("fgc", 2.5), ("Dfix", GAL[gal]["D"][0] - GAL[gal]["D"][1]), ("Dfix", GAL[gal]["D"][0] + GAL[gal]["D"][1]),
                 ("ups", 1.2), ("ups", 1.67), ("ups", 2.5), ("sfac", "one"), ("sfac", 1.5)]
        sets = ["S1", "S3", "S4", "S5", "S6", "S7"] if gal == "DF2" else ["S1", "S2"]
        edges += [("set", s_) for s_ in sets]
        reported = [("Dfix", 13.0 if gal == "DF2" else 13.5)] + ([("Dfix", 16.2), ("set", "S2")] if gal == "DF2" else [])
        BR = {}
        for key, val in edges + reported:
            c2 = dict(cfg); c2[key] = val
            if key == "intm": c2["fint"] = 0.05
            o, *_ = evaluate(gal, c2, INST, 1000, 9000 + len(BR))
            lab = f"{key}={val}"; o["reported_only"] = (key, val) in reported; BR[lab] = o
            P(f"  {'(reported) ' if o['reported_only'] else ''}{lab:18s} " + " | ".join(
                f"{f}: LR {o[f]['LR']:.2e} p_B {o[f]['p_B']:.4f}{'(<1/N)' if o[f]['n_exceed'] == 0 else ''} {o[f]['word']}" for f in A0))
        G["brackets"] = BR
        for foot in A0:
            w0 = cen[foot]["word"]
            changed = [k for k, o in BR.items() if not o["reported_only"] and o[foot]["word"] != w0]
            G[f"word_{foot}"] = w0 + (", FRAGILE" if changed else "")
            G[f"fragile_edges_{foot}"] = changed
            lrs = [o[foot]["LR"] for o in BR.values() if not o["reported_only"]]; ps = [o[foot]["p_B"] for o in BR.values() if not o["reported_only"]]
            G[f"range_{foot}"] = dict(LR_min=min(lrs), LR_max=max(lrs), p_min=min(ps), p_max=max(ps))
            P(f"  WORD [{foot}]: {G[f'word_{foot}']}" + (f"  (changes at: {', '.join(changed)})" if changed else "")
              + f"; bracket LR range {min(lrs):.2e} - {max(lrs):.2e}, p_B range {min(ps):.4f} - {max(ps):.4f}")
        R[gal] = G
        P(f"  ({time.time() - T0:.0f} s)")
    RES["real"] = R

if __name__ == "__main__":
    main()
