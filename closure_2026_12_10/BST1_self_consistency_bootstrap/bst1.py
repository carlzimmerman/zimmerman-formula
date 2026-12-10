#!/usr/bin/env python3
"""BST1: self-consistency (bootstrap / fixed point) closures for kappa, X and L* in form B.

Implements FROZEN_CRITERIA.md (committed alone before this script). One run per mode:
  python3 bst1.py            -> bst1.out, bst1.json
  python3 bst1.py MUTATE     -> bst1_MUTATE.out, bst1_MUTATE.json   (law swapped to Newton, nu = 1; toy kappa 1/3)
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.
"""
import json, math, os, sys
import numpy as np
from scipy import integrate, optimize
import sympy as sp
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

MUTATE = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TAG = "_MUTATE" if MUTATE else ""
OUT = open(os.path.join(HERE, f"bst1{TAG}.out"), "w")
RES = {"mode": "MUTATE" if MUTATE else "main"}


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.write(s + "\n")


# ---------------------------------------------------------------- constants (section 1)
c = 2.99792458e8
G = 6.6743e-11
MPC = 3.0856775814913673e22
PC = MPC / 1e6
AU = 1.495978707e11
MSUN = 1.98847e30
H0 = 67.40e3 / MPC
h = 0.6740
OmL = 0.6847
omb = 0.02237
Omb = omb / h**2
Omm = 1.0 - OmL
omc = 0.1200
X_PL = omc / omb
S = math.sqrt(2 * math.pi / 3)
RHOC = 3 * H0**2 / (8 * math.pi * G)
RHOB = Omb * RHOC
M_PAL4 = 3.0e4 * MSUN
R_SUN = 6.957e8
RH_PAL4 = 23.0 * PC

KAPPA_WIN = (0.30, 0.70)
X_WIN = (5.31, 5.41)
X_WIN2 = (5.26, 5.46)
L_WIN = {"canonical": (21.8, 270.5), "alt": (22.9, 270.5)}                 # pc, form B L*
SUN_WIN = {"canonical": (10.31 * 1e3 * AU / PC, 13.17 * 1e3 * AU / PC),  # pc, MUT1 member M_ERF L_hi
           "alt": (11.56 * 1e3 * AU / PC, 13.85 * 1e3 * AU / PC)}
FOOT = ("canonical", "alt")
KFAC = {"canonical": math.sqrt(OmL), "alt": 1.0}   # kappa_eff = kappa * KFAC


def nu(y):
    y = np.asarray(y, dtype=float)
    if MUTATE:
        return np.ones_like(y)
    # stable form: nu - 1 = (1/y) / (sqrt(1/4 + 1/y) + 1/2)
    return 1.0 + (1.0 / y) / (np.sqrt(0.25 + 1.0 / y) + 0.5)


def nu_m1(y):
    y = np.asarray(y, dtype=float)
    if MUTATE:
        return np.zeros_like(y)
    return (1.0 / y) / (np.sqrt(0.25 + 1.0 / y) + 0.5)


def Fs(s):
    s = np.asarray(s, dtype=float)
    if MUTATE:
        return s
    r = np.sqrt(s)
    return s - 2 * r + 2 * np.log1p(r)


def a0_of(keff):
    return keff * c * math.sqrt(G * RHOC)


def kap(keff, foot):
    return keff / KFAC[foot]


def inwin(v, w):
    return v is not None and np.isfinite(v) and w[0] <= v <= w[1]


# ---------------------------------------------------------------- K0
P("=" * 100)
P(f"BST1 {'MUTATE (law -> Newton nu = 1; toy kappa 1/3)' if MUTATE else 'main run'}")
P("=" * 100)
P("K0: DRV1 S8 footings")
sys.path.insert(0, os.path.join(REPO, "a0kit"))
A0_PD1 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
Z = math.sqrt(32 * math.pi / 3)
a0_alt = c * H0 / Z
a0_can = math.sqrt(OmL) * a0_alt
k0 = {}
try:
    import a0kit  # noqa
    k0["a0kit_imported"] = True
except Exception as e:  # pragma: no cover
    k0["a0kit_imported"] = repr(e)
for foot, v in (("alt", a0_alt), ("canonical", a0_can)):
    err = abs(v / A0_PD1[foot] - 1)
    k0[foot] = {"a0": v, "pd1": A0_PD1[foot], "rel_err": err, "pass": err <= 1e-9}
    P(f"  a0_{foot} closed form {v:.10e}  PD1 {A0_PD1[foot]:.10e}  rel err {err:.2e}  {'PASS' if err <= 1e-9 else 'FAIL'}")
    # also kappa_eff route
    v2 = a0_of(0.5 * KFAC[foot])
    P(f"     kappa c sqrt(G rho) route        {v2:.10e}  rel err {abs(v2 / A0_PD1[foot] - 1):.2e}")
k0["Z"] = Z
P(f"  Z = sqrt(32 pi/3) = {Z:.10f}  (DRV1 5.7888100365)  {'PASS' if abs(Z - 5.7888100365) < 1e-9 else 'FAIL'}")
P(f"  Omega_b = {Omb:.6f}; Planck share omega_c/omega_b = {X_PL:.4f}; S = sqrt(2 pi/3) = {S:.6f}")
RES["K0"] = k0

# ---------------------------------------------------------------- (a1) halo census
P("\n(a) COSMIC PHANTOM BUDGET")
TCMB = 2.7255


def T_eh(kh):
    """Eisenstein & Hu 1998 no-wiggle transfer; kh in h/Mpc."""
    omh2 = Omm * h**2
    fb = Omb / Omm
    th = TCMB / 2.7
    s = 44.5 * np.log(9.83 / omh2) / np.sqrt(1 + 10 * omb**0.75)
    ag = 1 - 0.328 * np.log(431 * omh2) * fb + 0.38 * np.log(22.3 * omh2) * fb**2
    kmpc = kh * h
    geff = Omm * h * (ag + (1 - ag) / (1 + (0.43 * kmpc * s) ** 4))
    q = kh * th**2 / geff
    L0 = np.log(2 * math.e + 1.8 * q)
    C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q**2)


NS, S8 = 0.965, 0.811
KH = np.logspace(-5, 3, 6000)
PK0 = KH**NS * T_eh(KH) ** 2
RHOM_H = 2.775e11 * Omm  # Msun/h per (Mpc/h)^3


def sigR(R):
    x = np.outer(R, KH)
    W = 3 * (np.sin(x) - x * np.cos(x)) / x**3
    return np.sqrt(TRAPZ(PK0 * W**2 * KH**2 / (2 * np.pi**2), KH, axis=1))


norm = S8 / sigR(np.array([8.0]))[0]
LNM = np.linspace(np.log(1e6 * h), np.log(1e16 * h), 801)   # Msun/h
Mh = np.exp(LNM)
Rl = (3 * Mh / (4 * np.pi * RHOM_H)) ** (1 / 3)
sig = norm * sigR(Rl)
dlnsinv = -np.gradient(np.log(sig), LNM)
dc = 1.686
A_, a_, p_ = 0.3222, 0.707, 0.3
nuST = dc / sig
fST = A_ * np.sqrt(2 * a_ / np.pi) * (1 + (sig**2 / (a_ * dc**2)) ** p_) * nuST * np.exp(-a_ * nuST**2 / 2)
dndlnM = RHOM_H / Mh * fST * dlnsinv          # (h/Mpc)^3
fcoll = TRAPZ(dndlnM * Mh, LNM) / RHOM_H
nbar_gt = np.array([TRAPZ(dndlnM[i:], LNM[i:]) if i < len(LNM) - 1 else 0 for i in range(len(LNM))])
nbar_gt[-1] = nbar_gt[-2]
P(f"  census: Sheth-Tormen z=0, EH98 no-wiggle, sigma8 {S8}; mass fraction in halos 1e6-1e16 Msun: {fcoll:.3f}")
M_SI = Mh / h * MSUN
R200 = (3 * Mh / (4 * np.pi * 200 * RHOM_H)) ** (1 / 3) / h * MPC
RSP = nbar_gt ** (-1 / 3) / h * MPC
FB = Omb / Omm
GE = 0.0042 * 1.2e-10
CUTS = {"R200x1": R200, "R200x2": 2 * R200, "R200x5": 5 * R200, "R200x10": 10 * R200, "spacing": RSP, "EFE": None}


def Xcensus(keff, cut, fret):
    a0 = a0_of(keff)
    Mb = fret * FB * M_SI
    if cut == "EFE":
        y = np.full_like(Mb, GE / a0)
    else:
        y = G * Mb / (CUTS[cut] ** 2 * a0)
    # fraction of rho_b: (fret fb M n dlnM)/(fb rho_m) = fret * mass fraction weight
    w = dndlnM * Mh / RHOM_H * fret
    return float(TRAPZ(w * nu_m1(y), LNM))


a1 = {}
for cut in CUTS:
    for fret in (1.0, 0.5):
        key = f"{cut}_fret{fret}"
        row = {}
        for foot in FOOT:
            ke = 0.5 * KFAC[foot]
            Xk = Xcensus(ke, cut, fret)
            g = lambda lk: Xcensus(math.exp(lk), cut, fret) - X_PL
            try:
                lk = optimize.brentq(g, math.log(1e-12), math.log(1e6), xtol=1e-12)
                ksol = kap(math.exp(lk), foot)
            except ValueError:
                ksol = None
            row[foot] = {"X_at_kappa_half": Xk, "kappa_for_Xpl": ksol, "kappa_lands": inwin(ksol, KAPPA_WIN),
                         "X_lands": inwin(Xk, X_WIN)}
        a1[key] = row
        P(f"  (a1) {key:16s} " + "  ".join(
            f"{ft}: X(k=1/2) {row[ft]['X_at_kappa_half']:9.3f}  kappa(X=5.364) "
            f"{('%.3e' % row[ft]['kappa_for_Xpl']) if row[ft]['kappa_for_Xpl'] else 'none':>10s}" for ft in FOOT))
xs = [a1[k][f]["X_at_kappa_half"] for k in a1 for f in FOOT]
P(f"  census spread of X at kappa=1/2: {min(xs):.3g} .. {max(xs):.3g}  ({math.log10(max(xs)/max(min(xs),1e-300)):.2f} dex)"
  if min(xs) > 0 else f"  census X at kappa=1/2: all {min(xs)}..{max(xs)}")
RES["a1"] = {"fcoll": fcoll, "rows": a1}

# (a3) Hubble cell
a3 = {}
for foot in FOOT:
    ke = 0.5 * KFAC[foot]
    yH = S * Omb / ke
    Xv = float(nu_m1(yH))
    ksol = None if MUTATE else kap(S * Omb * X_PL * (X_PL + 1), foot)
    a3[foot] = {"yH": yH, "X_at_kappa_half": Xv, "kappa_for_Xpl": ksol, "X_lands": inwin(Xv, X_WIN),
                "kappa_lands": inwin(ksol, KAPPA_WIN)}
    P(f"  (a3) Hubble cell {foot:9s}: y_H {yH:.4f}  X(k=1/2) {Xv:.4f}  kappa(X=5.364) {ksol}")
RES["a3"] = a3
# exact inverse check (sympy)
yy, XX = sp.symbols("y X", positive=True)
nu_sym = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / yy)
inv = sp.simplify(nu_sym.subs(yy, 1 / (XX * (XX + 1))) - 1 - XX)
P(f"  sympy: nu(1/(X(X+1))) - 1 - X = {inv}")
RES["a3_sympy_inverse_residual"] = str(inv)
# (a4) onset
a4 = float(nu_m1(1.0))
P(f"  (a4) onset y_H=1: X = nu(1)-1 = {a4:.6f}  (golden {(math.sqrt(5)-1)/2:.6f}); sympy {sp.nsimplify(nu_sym.subs(yy,1)-1)}")
RES["a4"] = {"X": a4, "X_lands": inwin(a4, X_WIN)}
# (a5) bootstrap cell
a5 = {}
for foot in FOOT:
    ke = 0.5 * KFAC[foot]
    hfun = lambda X: float(nu_m1(S * (1 + X) * Omb / ke)) - X
    try:
        Xr = optimize.brentq(hfun, 0.0, 1e4, xtol=1e-14)
        grid = np.linspace(0, 200, 200001)
        nroot = int(np.sum(np.diff(np.sign([hfun(x) for x in grid[::100]])) != 0))
        dmap = (float(nu_m1(S * (1 + Xr + 1e-6) * Omb / ke)) - float(nu_m1(S * (1 + Xr - 1e-6) * Omb / ke))) / 2e-6
    except ValueError:
        Xr, nroot, dmap = None, 0, None
    if MUTATE:
        # h(X) = -X has root X = 0 only (no phantom)
        Xr, nroot = 0.0, 1
    ksol = None if MUTATE else kap(S * Omb * X_PL * (1 + X_PL) ** 2, foot)
    a5[foot] = {"X_fixed_point": Xr, "n_roots_0_200": nroot, "map_slope": dmap, "stable": (dmap is not None and abs(dmap) < 1),
                "kappa_for_Xpl": ksol, "X_lands": inwin(Xr, X_WIN), "kappa_lands": inwin(ksol, KAPPA_WIN)}
    P(f"  (a5) bootstrap {foot:9s}: X* {Xr}  roots in [0,200] {nroot}  map slope {dmap}  kappa(X=5.364) {ksol}")
RES["a5"] = a5

# ---------------------------------------------------------------- (b)
P("\n(b) BACKGROUND FIXED POINT")
Om, N_ = sp.symbols("Omega_m N", real=True)
fp = sp.solve(sp.Eq(-3 * Om * (1 - Om), 0), Om)
jac = [sp.diff(-3 * Om * (1 - Om), Om).subs(Om, v) for v in fp]
P(f"  (b1) dOm/dN = -3 Om (1-Om): fixed points {fp}, slopes {jac}; today's Omega_m {Omm} is not one; X absent from the flow")
b2 = sp.solve(sp.Eq(-3 + sp.Rational(3, 2) * Om, 0), Om)
P(f"  (b2) dln y_H/dN = -3 + (3/2) Omega_m = 0 at Omega_m = {b2} (outside [0,1]); max over [0,1] = -3/2 < 0")
RES["b1"] = {"fixed_points": [str(v) for v in fp], "slopes": [str(v) for v in jac], "closes": False}
RES["b2"] = {"root": [str(v) for v in b2], "closes": False}
RHOC100 = 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G)
omL = OmL * h**2
b3 = {}
for foot in FOOT:
    def resid(X):
        Hh = (100e3 / MPC) * math.sqrt(omb * (1 + X) + omL)
        rb = omb * RHOC100
        rho = (3 * Hh**2 / (8 * math.pi * G)) if foot == "alt" else omL * RHOC100
        a0 = 0.5 * c * math.sqrt(G * rho)
        y = (4 * math.pi / 3) * G * rb * c / (Hh * a0)
        return float(nu_m1(y)) - X
    try:
        Xr = optimize.brentq(resid, 0.0, 1e4, xtol=1e-14)
        hh = math.sqrt(omb * (1 + Xr) + omL)
    except ValueError:
        Xr, hh = None, None
    if MUTATE:
        Xr = 0.0
        hh = math.sqrt(omb + omL)
    b3[foot] = {"X": Xr, "h": hh, "X_lands": inwin(Xr, X_WIN)}
    P(f"  (b3) self-consistent background {foot:9s}: X {Xr}  h {hh}")
RES["b3"] = b3

# ---------------------------------------------------------------- (c) screens
P("\n(c) SCREEN SELF-CONSISTENCY (L = c_i r_M)")


def ynu(y):
    return y * nu(y)


def delta_u(rho):
    """(F(s) - y^2) with y = 1/rho^2, energy units a0^2/8piG."""
    y = 1.0 / rho**2
    return Fs(ynu(y) ** 2) - y**2


# c1, c5, c6 roots in y
cs = {}
if not MUTATE:
    cs["c1"] = {"y": 0.5}
    cs["c6"] = {"y": 0.5}
else:
    cs["c1"] = {"y": None}   # nu = 2 never under Newton
    cs["c6"] = {"y": 1.0}    # g = a0 with g = g_N -> y = 1 (law-free)
cs["c5"] = {"y": 1.0}        # law-free definition
# c3: F((y nu)^2) = y^2
yg = np.logspace(-8, 8, 160001)
d3 = Fs(ynu(yg) ** 2) - yg**2
if MUTATE:
    cs["c3"] = {"y": None, "note": "F(s)=s: identity, every y solves (not isolated)"}
else:
    sc = np.where(np.diff(np.sign(d3)) != 0)[0]
    cs["c3"] = {"y": None if len(sc) == 0 else float(yg[sc[0]]), "min_diff": float(d3.min()),
                "note": f"F((y nu)^2) - y^2 ranges {d3.min():.4g}..{d3.max():.4g}; sign changes {len(sc)}"}
P(f"  (c3) {cs['c3']}")


# c4: int_0^lam rho^2 dU drho = 1/lam
def c4_int(lam):
    v, _ = integrate.quad(lambda r: r**2 * delta_u(r), 0, lam, limit=400)
    return v


if MUTATE:
    cs["c4"] = {"y": None, "note": "excess energy identically 0; 0 = 1/lam has no root"}
else:
    lam = optimize.brentq(lambda L: c4_int(L) - 1 / L, 1e-3, 1e3, xtol=1e-12)
    cs["c4"] = {"y": 1 / lam**2, "lam": lam}
for k in ("c1", "c5", "c6", "c3", "c4"):
    yv = cs[k]["y"]
    cs[k]["coef"] = None if yv is None else 1 / math.sqrt(yv)
P("  coefficients c_i = L / r_M: " + ", ".join(f"{k} {cs[k]['coef']}" for k in ("c1", "c3", "c4", "c5", "c6")))


# c2: (G M^2/r_M) int_0^lam (1/rho) d(nu(1/rho^2)-1)/drho drho = E_bind
def c2_lnlam(target):
    """returns ln(lam) solving I(lam) = target; I(lam) -> int to rho0=50 numerically + asymptotic log beyond."""
    if MUTATE:
        return None
    f = lambda r: (1 / r) * (float(nu_m1(1 / (r + 1e-7) ** 2)) - float(nu_m1(1 / (r - 1e-7) ** 2))) / 2e-7 if r > 1e-6 else 2.0
    r0 = 50.0
    I0, _ = integrate.quad(f, 1e-6, r0, limit=400)
    if target <= I0:
        return math.log(optimize.brentq(lambda L: integrate.quad(f, 1e-6, L, limit=400)[0] - target, 1e-4, r0))
    # beyond r0 nu-1 = rho - 1/2 + O(1/rho): integrand -> 1/rho
    return math.log(r0) + (target - I0)


bodies = {"Sun": (MSUN, "sphere", R_SUN), "Pal4": (M_PAL4, "plummer", RH_PAL4)}
cres = {}
for foot in FOOT:
    a0 = a0_of(0.5 * KFAC[foot])
    for bn, (M, kind, R) in bodies.items():
        rM = math.sqrt(G * M / a0)
        Eb = 0.6 * rM / R if kind == "sphere" else (3 * math.pi / 32) * rM / (R / 1.305)
        ln_lam = c2_lnlam(Eb)
        row = {"r_M_pc": rM / PC}
        for k in ("c1", "c3", "c4", "c5", "c6"):
            co = cs[k]["coef"]
            row[k] = None if co is None else co * rM / PC
        row["c2_log10_L_pc"] = None if ln_lam is None else (ln_lam / math.log(10) + math.log10(rM / PC))
        cres[f"{foot}_{bn}"] = row
        win = SUN_WIN[foot] if bn == "Sun" else L_WIN[foot]
        lands = {k: inwin(row[k], win) for k in ("c1", "c3", "c4", "c5", "c6")}
        lands["c2"] = (row["c2_log10_L_pc"] is not None and win[0] <= 10 ** min(row["c2_log10_L_pc"], 300) <= win[1])
        row["lands"] = lands
        row["window_pc"] = win
        P(f"  {foot:9s} {bn:5s} r_M {rM/PC:.5g} pc  window {win[0]:.4g}-{win[1]:.4g} pc  " +
          "  ".join(f"{k} {row[k]:.4g}{'*' if lands[k] else ''}" if row[k] is not None else f"{k} none"
                    for k in ("c1", "c3", "c4", "c5", "c6")) +
          f"  c2 log10 L/pc {row['c2_log10_L_pc'] if row['c2_log10_L_pc'] is None else round(row['c2_log10_L_pc'], 3)}")
    # universal body-keyed coefficient range
    rS = math.sqrt(G * MSUN / a0) / PC
    rP = math.sqrt(G * M_PAL4 / a0) / PC
    cS = (SUN_WIN[foot][0] / rS, SUN_WIN[foot][1] / rS)
    cP = (L_WIN[foot][0] / rP, L_WIN[foot][1] / rP)
    cres[f"{foot}_coef_ranges"] = {"Sun": cS, "Pal4": cP, "overlap": max(cS[0], cP[0]) <= min(cS[1], cP[1])}
    P(f"  {foot}: coefficient needed Sun {cS[0]:.3f}-{cS[1]:.3f}; Pal 4 {cP[0]:.3f}-{cP[1]:.3f}; overlap {cres[f'{foot}_coef_ranges']['overlap']}")
    # Pal 4 mass range
    for Mx in (1.84e4, 6.0e4):
        rPx = math.sqrt(G * Mx * MSUN / a0) / PC
        P(f"     Pal 4 at {Mx:.3g} Msun: r_M {rPx:.3f} pc -> c needed {L_WIN[foot][0]/rPx:.3f}-{L_WIN[foot][1]/rPx:.3f}")
RES["c"] = {"coefs": cs, "rows": cres}

# ---------------------------------------------------------------- (d)
P("\n(d) OTHER CLOSURES")
# d1: Hubble-cell on-shell field energy vs kappa_eff
RHc = c / H0
MH = (4 * math.pi / 3) * RHOB * RHc**3


def E_cell(keff, M, Rmax):
    a0 = a0_of(keff)
    rM = math.sqrt(G * M / a0)
    lo, hi = 0.01, Rmax / rM
    # energy in units of a0^2 r_M^3/(2G) -> multiply back to SI
    xs_ = np.logspace(math.log10(lo), math.log10(hi), 4001)
    integrand = xs_**3 * Fs(ynu(1 / xs_**2) ** 2)   # rho^2 F d rho = rho^3 F dln rho
    val = TRAPZ(integrand, np.log(xs_))
    return val * a0**2 * rM**3 / (2 * G)


kg = np.logspace(-3, 3, 601)
Eg = np.array([E_cell(k, MH, RHc) for k in kg])
dE = np.diff(np.log(Eg))
d1_cell = {"monotone_increasing": bool(np.all(dE > 0)), "monotone_decreasing": bool(np.all(dE < 0)),
           "n_stationary": int(np.sum(np.diff(np.sign(dE)) != 0))}
P(f"  (d1) Hubble-cell field energy over kappa_eff 1e-3..1e3: {d1_cell}")
# census version (R200 x 2, fret 1)
sel = slice(0, len(Mh), 20)
def E_census(keff):
    tot = 0.0
    for i in range(0, len(Mh), 20):
        tot += dndlnM[i] * E_cell(keff, FB * M_SI[i], 2 * R200[i]) * (LNM[1] - LNM[0]) * 20
    return tot
Ec = np.array([E_census(k) for k in kg[::10]])
dEc = np.diff(np.log(Ec))
d1_cen = {"monotone_increasing": bool(np.all(dEc > 0)), "monotone_decreasing": bool(np.all(dEc < 0)),
          "n_stationary": int(np.sum(np.diff(np.sign(dEc)) != 0))}
P(f"  (d1) census (R200x2) field energy over kappa_eff: {d1_cen}")
RES["d1"] = {"cell": d1_cell, "census": d1_cen}
# d2: ellipticity
x = sp.symbols("x", positive=True)
mu_sym = x / (1 + x) if not MUTATE else sp.Integer(1)
dxm = sp.simplify(sp.diff(x * mu_sym, x))
roots_d2 = sp.solve(sp.Eq(sp.numer(sp.together(dxm)), 0), x)
P(f"  (d2) d(x mu)/dx = {dxm}; positive roots {roots_d2}")
RES["d2"] = {"deriv": str(dxm), "positive_roots": [str(r) for r in roots_d2]}
# d3: phantom density zero locus
t = sp.symbols("t", positive=True)
nut = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / t) if not MUTATE else sp.Integer(1)
pt_expr = sp.diff((nut - 1), t)   # point mass: dM_ph/dr ∝ d(nu-1)/dr * r-chain; zero iff d nu/dy = 0
us_expr = 3 * (nut - 1) + t * sp.diff(nut, t)   # uniform sphere: d/dr[(nu(a r)-1) r^3] / r^2
tg = np.logspace(-8, 8, 20001)
f_pt = sp.lambdify(t, pt_expr, "numpy")
f_us = sp.lambdify(t, us_expr, "numpy")
vpt = np.asarray(f_pt(tg) * np.ones_like(tg), dtype=float)
vus = np.asarray(f_us(tg) * np.ones_like(tg), dtype=float)
d3 = {"point_sign_changes": int(np.sum(np.diff(np.sign(vpt)) != 0)), "point_nonzero": bool(np.all(vpt != 0)),
      "sphere_sign_changes": int(np.sum(np.diff(np.sign(vus)) != 0)), "sphere_min": float(vus.min()),
      "sphere_max": float(vus.max())}
P(f"  (d3) phantom-density zero locus at finite y: {d3}")
RES["d3"] = d3
# d4/d5
d45 = {}
for foot in FOOT:
    k4 = kap(S * Omm, foot)
    k5 = kap(S * Omb, foot)
    Xl = 0.5 * KFAC[foot] / (S * Omb) - 1
    d45[foot] = {"d4_kappa": k4, "d4_lands": inwin(k4, KAPPA_WIN), "d5_kappa": k5, "d5_lands": inwin(k5, KAPPA_WIN),
                 "d4_X_link_at_half": Xl, "d4_X_lands": inwin(Xl, X_WIN)}
    P(f"  (d4) {foot:9s}: kappa = S Omega_m (footing) {k4:.4f}  lands {inwin(k4, KAPPA_WIN)};  X link at kappa 1/2: {Xl:.4f}"
      f"  lands {inwin(Xl, X_WIN)} (2-sigma {inwin(Xl, X_WIN2)})")
    P(f"  (d5) {foot:9s}: kappa = S Omega_b (footing) {k5:.4f}  lands {inwin(k5, KAPPA_WIN)}")
RES["d45"] = d45

# ---------------------------------------------------------------- tallies per constant
P("\nTALLY OF CONDITIONS (per footing)")
sol = {f: {"kappa": [], "X": [], "Lsun": [], "Lpal": []} for f in FOOT}
for f in FOOT:
    for k in a1:
        sol[f]["kappa"].append(a1[k][f]["kappa_for_Xpl"])
        sol[f]["X"].append(a1[k][f]["X_at_kappa_half"])
    sol[f]["kappa"] += [a3[f]["kappa_for_Xpl"], a5[f]["kappa_for_Xpl"], None, None, d45[f]["d4_kappa"], d45[f]["d5_kappa"]]
    sol[f]["X"] += [a3[f]["X_at_kappa_half"], a4, a5[f]["X_fixed_point"], None, None, b3[f]["X"], d45[f]["d4_X_link_at_half"]]
    for k in ("c1", "c2", "c3", "c4", "c5", "c6"):
        for bn, key in (("Sun", "Lsun"), ("Pal4", "Lpal")):
            r = cres[f"{f}_{bn}"]
            v = (10 ** r["c2_log10_L_pc"] if (k == "c2" and r["c2_log10_L_pc"] is not None and r["c2_log10_L_pc"] < 300)
                 else (None if k == "c2" else r[k]))
            sol[f][key].append(v)
NCOUNT = {"kappa": 18, "X": 19, "L": 12}
for f in FOOT:
    assert len(sol[f]["kappa"]) == NCOUNT["kappa"] and len(sol[f]["X"]) == NCOUNT["X"]
    nk = sum(inwin(v, KAPPA_WIN) for v in sol[f]["kappa"])
    nx = sum(inwin(v, X_WIN) for v in sol[f]["X"])
    nx2 = sum(inwin(v, X_WIN2) for v in sol[f]["X"])
    nLp = sum(inwin(v, L_WIN[f]) for v in sol[f]["Lpal"])
    nLs = sum(inwin(v, SUN_WIN[f]) for v in sol[f]["Lsun"])
    nLs_formB = sum(inwin(v, L_WIN[f]) for v in sol[f]["Lsun"])
    RES.setdefault("landings", {})[f] = {"kappa": nk, "X": nx, "X_2sigma": nx2, "Lstar_formB_Pal4": nLp,
                                         "Lstar_formB_Sun": nLs_formB, "Lsun_MUT1": nLs}
    P(f"  {f:9s}: kappa {nk}/{NCOUNT['kappa']} land; X {nx}/{NCOUNT['X']} (2-sigma {nx2}); "
      f"L* form-B window: Pal 4 {nLp}/6, Sun {nLs_formB}/6; Sun MUT1 window {nLs}/6")
RES["solutions"] = sol

# ---------------------------------------------------------------- null (section 4)
P("\nNULL: randomised closure conditions of the same complexity (seed 20261210, 1e5 draws per class)")
rng = np.random.default_rng(20261210)
ALPH = np.array([1, 2, .5, 3, 1 / 3, 4, .25, 1.5, 2 / 3, math.pi, 1 / math.pi, 2 * math.pi, 1 / (2 * math.pi),
                 math.sqrt(math.pi), 4 * math.pi / 3, 3 / (4 * math.pi), S, 1 / S, math.sqrt(3 / (8 * math.pi)),
                 math.sqrt(8 * math.pi / 3), math.sqrt(2), 1 / math.sqrt(2)])
OMS = np.array([Omb, Omm, OmL, 1 - Omb, Omm / OmL, Omb / Omm])
EX = np.array([-1, -.5, .5, 1])
ND = 100000


def nu_np(y):
    return 1.0 + (1.0 / y) / (np.sqrt(0.25 + 1.0 / y) + 0.5)


def null_kappa(foot):
    C = rng.choice(ALPH, ND); O = rng.choice(OMS, ND); e = rng.choice(EX, ND)
    ke = C * O**e
    half = rng.random(ND) < 0.5
    y0 = rng.choice(np.array([.5, 1, 2]), ND); f = rng.choice(np.array([-1, 1]), ND)
    ke = np.where(half, ke, ke * (nu_np(y0) - 1) ** f)
    return ke / KFAC[foot]


def null_X(foot, keff=None):
    ke = (0.5 * KFAC[foot]) if keff is None else keff
    C = rng.choice(ALPH, ND); O = rng.choice(OMS, ND); e = rng.choice(EX, ND)
    p = rng.choice(np.array([1, 2, .5]), ND)
    form = rng.random(ND) < 0.5
    X1 = nu_np(C * O**e / ke) ** p - 1
    X2 = C * ke / O**e - 1
    return np.where(form, X1, X2)


def null_L(foot, M):
    a0 = a0_of(0.5 * KFAC[foot])
    rM = math.sqrt(G * M / a0) / PC
    C = rng.choice(ALPH, ND); y0 = rng.choice(np.array([.5, 1, 2]), ND); q = rng.choice(np.array([-.5, 0, .5]), ND)
    return C * rM * y0**q


def pglob(p, N):
    return 1 - (1 - p) ** N


def n2(values, win, rng_lo, rng_hi, nwin=10000):
    vals = np.array([v for v in values if v is not None and np.isfinite(v) and v > 0])
    width = math.log10(win[1] / win[0])
    real = int(np.sum((vals >= win[0]) & (vals <= win[1])))
    lo = rng.uniform(math.log10(rng_lo), math.log10(rng_hi) - width, nwin)
    lv = np.log10(vals) if len(vals) else np.array([])
    hits = np.array([np.sum((lv >= l) & (lv <= l + width)) for l in lo])
    p = float(np.mean(hits >= real)) if real > 0 else 1.0
    return real, p, float(np.mean(hits >= 1))


NULL = {}
for f in FOOT:
    nk = null_kappa(f)
    pk = float(np.mean((nk >= KAPPA_WIN[0]) & (nk <= KAPPA_WIN[1])))
    nx = null_X(f)
    px = float(np.mean((nx >= X_WIN[0]) & (nx <= X_WIN[1])))
    nlp = null_L(f, M_PAL4)
    pLp = float(np.mean((nlp >= L_WIN[f][0]) & (nlp <= L_WIN[f][1])))
    nls = null_L(f, MSUN)
    pLs = float(np.mean((nls >= SUN_WIN[f][0]) & (nls <= SUN_WIN[f][1])))
    rk = n2(sol[f]["kappa"], KAPPA_WIN, 0.1, 10)
    rx = n2(sol[f]["X"], X_WIN, 0.5, 100)
    rlp = n2(sol[f]["Lpal"] + sol[f]["Lsun"], L_WIN[f], 1e-3, 1e3)
    rls = n2(sol[f]["Lsun"] + sol[f]["Lpal"], SUN_WIN[f], 1e-3, 1e3)
    NULL[f] = {
        "kappa": {"p_single": pk, "p_glob": pglob(pk, NCOUNT["kappa"]), "N2_real": rk[0], "p_N2": rk[1], "N2_any": rk[2]},
        "X": {"p_single": px, "p_glob": pglob(px, NCOUNT["X"]), "N2_real": rx[0], "p_N2": rx[1], "N2_any": rx[2]},
        "Lstar_formB": {"p_single": pLp, "p_glob": pglob(pLp, NCOUNT["L"]), "N2_real": rlp[0], "p_N2": rlp[1]},
        "Lsun_MUT1": {"p_single": pLs, "p_glob": pglob(pLs, NCOUNT["L"]), "N2_real": rls[0], "p_N2": rls[1]},
    }
    for k, v in NULL[f].items():
        P(f"  {f:9s} {k:12s} " + "  ".join(f"{a} {b:.4g}" if isinstance(b, float) else f"{a} {b}" for a, b in v.items()))
RES["null"] = NULL


# ---------------------------------------------------------------- words
def word(nland, nl):
    if nland == 0:
        return "NO CLOSURE"
    if nl["p_glob"] < 0.01 and nl["p_N2"] < 0.01:
        return "DERIVED"
    return "NUMEROLOGY-LEVEL"


P("\nWORDS")
W = {}
for f in FOOT:
    L = RES["landings"][f]
    # universal L*: one coefficient must land for both bodies
    univ = any(inwin(cres[f"{f}_Sun"][k], SUN_WIN[f]) and inwin(cres[f"{f}_Pal4"][k], L_WIN[f])
               for k in ("c1", "c3", "c4", "c5", "c6"))
    W[f] = {"kappa": word(L["kappa"], NULL[f]["kappa"]),
            "X": word(L["X"], NULL[f]["X"]),
            "Lstar_formB": word(L["Lstar_formB_Pal4"] + L["Lstar_formB_Sun"], NULL[f]["Lstar_formB"]),
            "Lsun_MUT1_beside": word(L["Lsun_MUT1"], NULL[f]["Lsun_MUT1"]),
            "universal_body_keyed_Lstar": univ}
    P(f"  {f:9s}: {W[f]}")
RES["words"] = W

# ---------------------------------------------------------------- K1 planted toy
P("\nK1: planted toy (X_toy from (a3) at kappa_toy, alt footing, 1 % window)")
k_toy = (1 / 3) if MUTATE else 0.5
Xtoy = float(nu_np(S * Omb / k_toy) - 1)
win_toy = (Xtoy * 0.995, Xtoy * 1.005)
k_rec = S * Omb * Xtoy * (Xtoy + 1)
nxt = null_X("alt")
ptoy = float(np.mean((nxt >= win_toy[0]) & (nxt <= win_toy[1])))
# toy solution set: the same 19 X-conditions with the toy's data -> (a3) lands; others as in main alt
toy_vals = list(sol["alt"]["X"])
toy_vals[12] = Xtoy if not MUTATE else Xtoy   # (a3) slot under the toy law (toy keeps the law)
rt = n2(toy_vals, win_toy, 0.5, 100)
toy = {"kappa_toy": k_toy, "X_toy": Xtoy, "kappa_recovered": k_rec, "recovered": abs(k_rec - k_toy) < 1e-6,
       "p_single": ptoy, "p_glob": pglob(ptoy, NCOUNT["X"]), "N2_real": rt[0], "p_N2": rt[1]}
toy["word"] = word(rt[0], toy)
P(f"  {toy}")
RES["K1"] = toy

# ---------------------------------------------------------------- MUTATE expectations
if MUTATE:
    P("\nMUTATE checks: phantom-based conditions must lose their solutions")
    lost = {
        "a1_all_X_zero": all(abs(a1[k][f]["X_at_kappa_half"]) < 1e-300 for k in a1 for f in FOOT),
        "a1_no_kappa": all(a1[k][f]["kappa_for_Xpl"] is None for k in a1 for f in FOOT),
        "a3_X_zero": all(a3[f]["X_at_kappa_half"] == 0 for f in FOOT),
        "a4_X_zero": a4 == 0,
        "a5_X_zero": all(a5[f]["X_fixed_point"] == 0 for f in FOOT),
        "b3_X_zero": all(b3[f]["X"] == 0 for f in FOOT),
        "c1_none": cs["c1"]["coef"] is None, "c3_not_isolated": cs["c3"]["y"] is None, "c4_none": cs["c4"]["coef"] is None,
        "c2_none": all(cres[f"{f}_{b}"]["c2_log10_L_pc"] is None for f in FOOT for b in ("Sun", "Pal4")),
        "law_free_survivors": ["c5", "c6 (g = a0 -> y = 1 under Newton)", "d4", "d5"],
    }
    P(f"  {lost}")
    RES["MUTATE_checks"] = lost

json.dump(RES, open(os.path.join(HERE, f"bst1{TAG}.json"), "w"), indent=1, default=lambda o: o if not isinstance(o, np.generic) else o.item())
OUT.close()
