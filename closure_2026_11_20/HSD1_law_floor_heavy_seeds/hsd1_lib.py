"""HSD1 shared library (FROZEN_CRITERIA.md, sealed in SEAL.md). kappa = 1/2 FITTED; not theory closed. Adopts nothing.
NOT ADOPTED candidate. Halo structure, the three gravity brackets (N, a, b), virial fragment scale, onset of gas
self-gravity, the largest monolithic unit, primordial H2 chemistry, abundance and growth (QSG2's library, read only).
Paths relative to this file; nothing is downloaded."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True                      # never write __pycache__ into QSG2's folder
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "closure_2026_11_19" / "QSG2_form_b_seed_timing"))
import qsg2_lib as Q  # noqa: E402  (read only; cached CAMB spectra in its parts/)
sys.path.insert(0, str(REPO / "a0kit")); import a0kit  # noqa: E402
NOTE = "kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate."

A0F = a0kit.footings()
MUT = os.environ.get("HSD1_MUTATE", "0")             # "1": a0 -> 1e-30 ; "2": a0 -> 100 a0 (brackets a, b only)
A0_SCALE = {"0": 1.0, "1": None, "2": 100.0}[MUT]
SUF = "" if MUT == "0" else f"_MUTATE{MUT}"


def a0_law(foot):
    """a0 used by the law brackets (a, b). MUTATE changes only this."""
    return 1e-30 if A0_SCALE is None else A0F[foot] * A0_SCALE

# ---------------------------------------------------------------- constants (SI unless _cgs)
G = Q.G; MSUN = Q.MSUN; KB = Q.KB; MP = Q.MP; C = Q.C; MYR = Q.MYR
PC = 3.0856775814913673e16; KPC = 1e3 * PC; YR = 3.15576e7
MH = 1.6735575e-27; MU = 1.22; XH = 0.76; HE_PER_H = 0.0789
KB_CGS = 1.380649e-16


def sig2(T, mu=MU):
    return KB * T / (mu * MH)

# ---------------------------------------------------------------- kernels
def nu_a0kit(y):
    return np.sqrt(1.0 + 1.0 / np.maximum(y, 1e-300))


def nu_e(y):
    s = np.sqrt(np.maximum(y, 1e-300))
    return 1.0 / (-np.expm1(-s))


KERNELS = {"a0kit": nu_a0kit, "nu_e": nu_e}


def g_law(gN, a0, kern):
    """nu(gN/a0) gN, safe at gN -> 0."""
    gN = np.asarray(gN, float)
    out = np.zeros_like(gN)
    m = gN > 0
    out[m] = gN[m] * KERNELS[kern](gN[m] / a0)
    return out

# ---------------------------------------------------------------- halos
_SPEC = {}


def spec(name):
    if name not in _SPEC:
        _SPEC[name] = Q.camb_spectra(name)          # cached file; CAMB never called
    return _SPEC[name]


def mfun(x):
    x = np.asarray(x, float)
    return np.log1p(x) - x / (1 + x)


class Halo:
    def __init__(self, Mh, z, cosmo, c=4.0):
        cx = Q.cosmo(cosmo); s = spec(cosmo)
        self.Mh, self.z, self.cosmo, self.c = Mh, z, cosmo, c
        self.h = cx["h"]; self.Om = float(s["omega_m_tot"]); self.OL = float(s["OL"])
        self.fb = cx["ob"] / (cx["ob"] + cx["oc"])
        self.rvir = Q.r_vir_phys_kpc(Mh, z, self.h, self.Om, self.OL) * KPC
        self.rs = self.rvir / c; self.mc = float(mfun(c))
        self.Md = (1 - self.fb) * Mh * MSUN; self.Mg = self.fb * Mh * MSUN
        self.rho_s_d = self.Md / (4 * math.pi * self.rs ** 3 * self.mc)
        self.gd0 = 2 * math.pi * G * self.rho_s_d * self.rs               # NFW central dust field
        self.Tvir_N = Q.T_vir(Mh, z, self.h, self.Om, self.OL)

    def Md_enc(self, r):
        return self.Md * mfun(np.asarray(r, float) / self.rs) / self.mc

    def Mg0_enc(self, r):
        return self.Mg * mfun(np.asarray(r, float) / self.rs) / self.mc

    def gd(self, r):
        r = np.asarray(r, float)
        x = r / self.rs
        small = x < 1e-4
        out = np.empty_like(r)
        out[~small] = G * self.Md_enc(r[~small]) / r[~small] ** 2
        out[small] = self.gd0 * (1 - 4 * x[small] / 3)                   # series of m(x)/x^2 -> 1/2 - 2x/3
        return out

    def r_fair(self, M_kg):
        """radius enclosing gas mass M in the fair-share (pre-cooling) profile."""
        t = M_kg / self.Mg * self.mc
        if t >= self.mc: return self.rvir
        return self.rs * brentq(lambda x: float(mfun(x)) - t, 1e-14, self.c, xtol=1e-14, rtol=1e-12)

# ---------------------------------------------------------------- field on the gas, per bracket
def g_on_gas(gNg, gNd, br, a0, kern):
    if br == "N":
        return gNg + gNd
    if br == "a":
        return g_law(gNg, a0, kern) + gNd
    if br == "b":
        return g_law(gNg + gNd, a0, kern)
    raise ValueError(br)


def W_gas_halo(h, br, a0, kern, n=3000):
    """sum r g dM over the fair-share gas of the halo (positive number)."""
    lr = np.linspace(math.log(1e-6 * h.rvir), math.log(h.rvir), n); r = np.exp(lr)
    x = r / h.rs
    dMg_dlnr = 4 * math.pi * r ** 3 * (h.Mg / (4 * math.pi * h.rs ** 3 * h.mc)) / (x * (1 + x) ** 2)
    gNg = G * h.Mg0_enc(r) / r ** 2; gNd = h.gd(r)
    integ = r * g_on_gas(gNg, gNd, br, a0, kern) * dMg_dlnr
    return float(np.trapz(integ, lr))


def chi(h, br, a0, kern):
    if br == "N": return 1.0
    return W_gas_halo(h, br, a0, kern) / W_gas_halo(h, "N", a0, kern)


def M_atom(z, cosmo, br, a0, kern, c=4.0, T_thr=1e4):
    """halo mass with T_vir,br = T_thr (T_vir,br = T_vir,N x chi)."""
    cx = Q.cosmo(cosmo); s = spec(cosmo); h_ = cx["h"]; Om = float(s["omega_m_tot"]); OL = float(s["OL"])
    MN = Q.M_of_T(T_thr, z, h_, Om, OL)
    if br == "N": return MN
    f = lambda lm: math.log(Q.T_vir(math.exp(lm), z, h_, Om, OL) * chi(Halo(math.exp(lm), z, cosmo, c), br, a0, kern) / T_thr)
    lo, hi = math.log(MN) - 12, math.log(MN) + 1e-9
    if f(hi) < 0: return MN
    if f(lo) > 0: return math.exp(lo)
    return math.exp(brentq(f, lo, hi, xtol=1e-6))

# ---------------------------------------------------------------- virial fragment scale
_XG, _WG = np.polynomial.legendre.leggauss(96)
_XG = 0.5 * (_XG + 1); _WG = 0.5 * _WG


def Wself_over_M(M_kg, R, br, a0, kern, h=None):
    """|W_self|/M of a central uniform gas sphere: int_0^1 3 x^2 (x R) g_self(x R) dx."""
    r = _XG * R
    gNg = G * M_kg * r / R ** 3
    if br == "N":
        gs = gNg
    elif br == "a":
        gs = g_law(gNg, a0, kern)
    elif br == "b":
        gNd = h.gd(r) if h is not None else 0.0 * r
        tot = gNg + gNd
        gs = gNg * KERNELS[kern](np.maximum(tot, 1e-300) / a0)
    else:
        raise ValueError(br)
    return float(np.sum(_WG * 3 * _XG ** 2 * r * gs))


def M_min(rho, T, br, a0, kern, h=None):
    """mass (kg) with 3 M sigma^2 = |W_self| at mean density rho (kg/m^3)."""
    s2 = sig2(T)
    def f(lm):
        M = math.exp(lm); R = (3 * M / (4 * math.pi * rho)) ** (1 / 3)
        return math.log(Wself_over_M(M, R, br, a0, kern, h) / (3 * s2))
    lo, hi = math.log(1e-8 * MSUN), math.log(1e16 * MSUN)
    return math.exp(brentq(f, lo, hi, xtol=1e-10, rtol=1e-10))


def M_jeans_vir(rho, T):
    return (5 * sig2(T) / G) ** 1.5 * (3 / (4 * math.pi * rho)) ** 0.5


def M_L(T, a0):
    return 81 * sig2(T) ** 2 / (4 * G * a0)


def rho_cross(M_kg, a0):
    rM = math.sqrt(G * M_kg / a0)
    return 3 * M_kg / (4 * math.pi * rM ** 3)

# ---------------------------------------------------------------- onset and unit
def R_onset(M_kg, h, br, a0, kern):
    R0 = h.r_fair(M_kg)
    def hfun(R):
        R = np.asarray(R, float)
        if br == "a":
            S = M_kg * KERNELS[kern](np.maximum(G * M_kg / (R ** 2 * a0), 1e-300))
        else:
            S = M_kg + 0 * R
        return S - h.Md_enc(R)
    if float(hfun(np.array([R0]))[0]) >= 0: return R0
    Rg = R0 * np.logspace(0, -9, 1200)
    hv = hfun(Rg); idx = np.where(hv >= 0)[0]
    if len(idx) == 0: return float("nan")
    i = idx[0]
    return math.exp(brentq(lambda lr: float(hfun(np.array([math.exp(lr)]))[0]), math.log(Rg[i]), math.log(Rg[i - 1]), xtol=1e-12))


def unit(h, T, br, a0, kern, nM=70):
    """largest monolithic unit M_U (Msun) and onset diagnostics."""
    Ms = np.logspace(2, math.log10(h.Mg / MSUN), nM)
    def NJ(Msun_):
        M = Msun_ * MSUN; R = R_onset(M, h, br, a0, kern); rho = 3 * M / (4 * math.pi * R ** 3)
        return M / M_min(rho, T, br, a0, kern, h)
    nj = np.array([NJ(m) for m in Ms])
    ok = np.where(nj <= 1)[0]
    flag = ""
    if nj[-1] <= 1:
        MU = Ms[-1]; flag = "whole gas (N_J <= 1 at onset)"
    elif len(ok) == 0:
        MU = Ms[0]; flag = "every grid mass fragments"
    else:
        i = ok[-1]
        MU = math.exp(brentq(lambda lm: math.log(NJ(math.exp(lm))), math.log(Ms[i]), math.log(Ms[i + 1]), xtol=1e-5))
    M = MU * MSUN; R = R_onset(M, h, br, a0, kern); rho = 3 * M / (4 * math.pi * R ** 3)
    Mdin = float(h.Md_enc(np.array([R]))[0])
    gNg = G * M / R ** 2; gNd = G * Mdin / R ** 2
    ya = gNg / a0; yb = (gNg + gNd) / a0
    gedge = float(g_on_gas(np.array([gNg]), np.array([gNd]), br, a0, kern)[0])
    rho_eff = 3 * gedge / (4 * math.pi * G * R)
    tcoll = math.sqrt(3 * math.pi / (32 * G * rho_eff))
    return dict(M_U=MU, flag=flag, NJ_whole=float(nj[-1]), R_on_pc=R / PC, n_H_on=XH * rho / MH * 1e-6,
                rho_on=rho, y_a=ya, y_b=yb, y_arg=(ya if br == "a" else yb), t_coll_Myr=tcoll / (1e6 * YR),
                Mdot=MU / (tcoll / YR), s3G=sig2(T) ** 1.5 / G / MSUN * YR, Md_in_Msun=Mdin / MSUN)

# ---------------------------------------------------------------- regime map
def regime(h, a0):
    out = {}
    lr = np.linspace(math.log(1e-4 * h.rvir), math.log(h.rvir), 2000); r = np.exp(lr)
    gNg = G * h.Mg0_enc(r) / r ** 2; gNd = h.gd(r); x = r / h.rs
    dM = 4 * math.pi * r ** 3 / (x * (1 + x) ** 2)
    for nm, rr in (("rvir", h.rvir), ("rs", h.rs), ("0.1rs", 0.1 * h.rs)):
        gg = G * float(h.Mg0_enc(np.array([rr]))[0]) / rr ** 2; gd_ = float(h.gd(np.array([rr]))[0])
        out[nm] = dict(y_a=gg / a0, y_b=(gg + gd_) / a0)
    out["frac_gas_y_lt_1_a"] = float(np.trapz(dM * (gNg / a0 < 1), lr) / np.trapz(dM, lr))
    out["frac_gas_y_lt_1_b"] = float(np.trapz(dM * ((gNg + gNd) / a0 < 1), lr) / np.trapz(dM, lr))
    out["gd0_over_a0"] = h.gd0 / a0
    return out

# ---------------------------------------------------------------- chemistry (cgs; rates FROM MEMORY)
def _Llow(T):
    lT = min(max(math.log10(T), 1.0), 4.0)
    return 10 ** (-103.0 + 97.59 * lT - 48.05 * lT ** 2 + 10.80 * lT ** 3 - 0.9032 * lT ** 4)


def rates(T):
    k1 = 1.4e-18 * T ** 0.928 * math.exp(-T / 16200.0)
    k2 = 4.0e-9 * T ** -0.17 if T > 300 else 1.5e-9
    kmn = 5.7e-6 / math.sqrt(T) + 6.3e-8 - 9.2e-11 * math.sqrt(T) + 4.4e-13 * T
    aB = 2.59e-13 * (T / 1e4) ** -0.7
    kci = 5.85e-11 * math.sqrt(T) * math.exp(-157809.1 / T) / (1 + math.sqrt(T / 1e5))
    return k1, k2, kmn, aB, kci


def chem(nH, z, xe0, t_end_s, T0=8000.0, xh20=2e-6, suppressed=False, freeze=False, thresholds=(4000., 3000., 2000., 1000.)):
    Tc = Q.TCMB * (1 + z)
    def rhs(t, y):
        xe, xh2, T = y; T = max(T, Tc); xe = max(xe, 0.0)
        k1, k2, kmn, aB, kci = rates(T)
        form = 0.0 if suppressed else k1 * xe * nH * k2 / (k2 + kmn * xe)
        neut = 0.0 if suppressed else k1 * xe * nH * kmn * xe / (k2 + kmn * xe)
        if freeze: return [0.0, form, 0.0]
        dxe = kci * nH * xe * (1 - xe) - aB * nH * xe ** 2 - neut
        LH2 = nH * (xh2 * nH) * max(_Llow(T) - _Llow(Tc), 0.0) / (1 + nH / 1e4)
        Lly = 7.5e-19 * math.exp(-118348.0 / T) / (1 + math.sqrt(T / 1e5)) * (xe * nH) * nH * (1 - xe)
        LC = 5.65e-36 * (1 + z) ** 4 * (T - Tc) * xe * nH
        ntot = nH * (1 + xe - xh2 + HE_PER_H)
        dT = -(LH2 + Lly + LC) / (1.5 * ntot * KB_CGS)
        return [dxe, form, dT]
    evs = []
    for Tt in thresholds:
        ev = (lambda TT: (lambda t, y: y[2] - TT))(Tt); ev.terminal = False; ev.direction = -1; evs.append(ev)
    sol = solve_ivp(rhs, (0.0, t_end_s), [xe0, xh20, T0], method="LSODA", rtol=1e-6, atol=[1e-14, 1e-14, 1e-3],
                    events=evs, dense_output=False)
    times = {int(Tt): (float(sol.t_events[i][0]) if len(sol.t_events[i]) else None) for i, Tt in enumerate(thresholds)}
    return dict(times_s=times, T_end=float(sol.y[2, -1]), xh2_end=float(sol.y[1, -1]), xe_end=float(sol.y[0, -1]),
                ok=bool(sol.success))

# ---------------------------------------------------------------- abundance and growth
_NC = {}


def ncum(cosmo):
    if cosmo not in _NC:
        s = spec(cosmo); rho = Q.RHO_CRIT_H2 * float(s["omega_cb"])
        Pg = Q.P_on_grid(s); sg = Q.sigma_tophat(Pg, rho)
        _NC[cosmo] = Q.n_cum_fine(sg, list(s["z"]), rho)
    return _NC[cosmo]


def n_DC_curve(cosmo, br, a0, kern, c=4.0, z_nodes=None):
    """n(> M_atom,br(z)) on Q.Z_FINE (cMpc^-3), plus the node table."""
    z_nodes = z_nodes if z_nodes is not None else np.arange(6.0, 81.0, 1.0)
    lM = np.array([math.log(M_atom(float(z), cosmo, br, a0, kern, c)) for z in z_nodes])
    lMf = np.interp(Q.Z_FINE, z_nodes, lM)
    nc = ncum(cosmo)
    n = np.array([math.exp(np.interp(lMf[i], Q.LNM, np.log(np.maximum(nc[i], 1e-300)))) for i in range(len(Q.Z_FINE))])
    return n, dict(z=list(map(float, z_nodes)), logM=list(map(float, lM / math.log(10))))


def z_first(n, nlrd):
    for i, z in enumerate(Q.Z_FINE):
        if n[i] >= nlrd: return float(z)
    return None


def n_at(n, z):
    return float(np.interp(-z, -Q.Z_FINE, n))


def z_latest(Mseed, target, duty, cosmo):
    s = spec(cosmo)
    dt = (target - math.log10(Mseed)) * math.log(10) * Q.T_E / duty
    t_seed = float(s["t_obs"]) - dt
    f = lambda z: float(Q.t_of_z(s, z)) - t_seed
    if f(7.0451) < 0: return None
    if f(99.0) > 0: return None
    return brentq(f, 7.0451, 99.0, xtol=1e-6)


class Log:
    def __init__(self, path):
        self.f = open(path, "w"); self.t0 = time.time()
    def __call__(self, *a):
        s = " ".join(str(x) for x in a); print(s, flush=True); self.f.write(s + "\n"); self.f.flush()
    def close(self):
        self(f"wall time {time.time() - self.t0:.1f} s"); self.f.close()
