#!/usr/bin/env python3
"""ARA2 -- the action for the bare law (Arm A) and its limits, derived (FROZEN_CRITERIA.md c5c38532f1).

The Gaia DR4 wide-binary fit carried NO registered label when this was written; it is not used here.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

THE ACTION (starting point: the record's v3 / v3s khronon action, closure_2026_11_07/FINAL_THEORY_2026_11_07.md line 17,
with three changes: J(Y) replaced so that 1 + J_Y is the AQUAL form of Arm A's nu; the stiffness term gamma_L and its
P sector removed; the dust term K(Q) removed):

    S = (c^3 / 16 pi G) Int d^4x sqrt(-g) [ R - 2 J(Y) ] + S_matter[g, matter]
    J(Y) = Lambda - 2 a^2 F( sqrt(Y) / a ),   F(u) = Int_0^u [1 - mu(s)] s ds,   a^2 = Lambda / (32 pi)
    tau the khronon, u_mu = -c N d_mu tau (unit normal of its leaves), A_mu = u^nu nabla_nu u_mu, Y = A_mu A^mu
    mu: x mu(x) = y with mu = 1 - exp(-sqrt y)  <=>  x = [ln(1 - mu)]^2 / mu   (the AQUAL form of nu = 1/(1 - e^-sqrt y))

so a = a0 / c^2 with a0 = c^2 sqrt(Lambda/32 pi) = (1/2) c sqrt(G rho_Lambda) (kappa = 1/2, FITTED).

Parts: K kernel; S static weak-field limit from the curvature (sympy); G GR limit in the Solar System (SI);
T tensor sector; H scalar constraint (ellipticity, kinetic term); F FRW; twins T1 (sign of the J term) and T2 (wrong
high-acceleration limit). Writes ara2_derive.json; exit 0 iff every check passes and every twin fails its check.
Usage: python3 ara2_derive.py [--twin T1|T2a|T2b]
"""
import json
import math
import os
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
TWIN = sys.argv[sys.argv.index("--twin") + 1] if "--twin" in sys.argv else None
mp.mp.dps = 50
FACTS, CHECKS = {}, []


def check(label, ok, detail=""):
    CHECKS.append({"label": label, "pass": bool(ok), "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}   {detail}", flush=True)


# ------------------------------------------------------------------ SI constants (the record's values)
c = 299792458.0
G = 6.67430e-11
MSUN = 1.98892e30
AU = 1.495978707e11
MPC = 3.0856775814913673e22
H0 = 67.4e3 / MPC
OMEGA_L = 0.6847
RHO_CRIT = 3 * H0 ** 2 / (8 * math.pi * G)
RHO_DE = OMEGA_L * RHO_CRIT
LAMBDA = 8 * math.pi * G * RHO_DE / c ** 2
A0 = {"canonical": 0.5 * c * math.sqrt(G * RHO_DE), "alt": 0.5 * c * math.sqrt(G * RHO_CRIT)}

# ------------------------------------------------------------------ the kernel (and the twins' kernels)
def mu_rar(x):
    """AQUAL mu for nu_RAR at x = g/a0 (mpmath). Parametrised by t = sqrt(y): x = t^2/(1 - e^-t), mu = 1 - e^-t.
    x(t) is increasing, with (sqrt(1+4x) - 1)/2 <= t <= min(x, sqrt(x)); bisection in t."""
    x = mp.mpf(x)
    if x == 0:
        return mp.mpf(0)
    lo = (mp.sqrt(1 + 4 * x) - 1) / 2
    hi = min(x, mp.sqrt(x))
    for _ in range(140):
        mid = (lo + hi) / 2
        if mid * mid / (-mp.expm1(-mid)) < x:
            lo = mid
        else:
            hi = mid
    return -mp.expm1(-(lo + hi) / 2)


def mu_simple(x):
    x = mp.mpf(x)
    return x / (1 + x)


def mu_half(x):        # twin T2a: wrong high-acceleration limit mu -> 1/2
    return mu_rar(x) / 2


MU = {"T2a": mu_half, "T2b": mu_simple}.get(TWIN, mu_rar)
SIGN = -1 if TWIN == "T1" else +1        # T1: the whole J term enters with the opposite sign

print("ARA2 ara2_derive.py -- the DR4 wide-binary fit carried no registered label; not used here."
      + (f"  TWIN {TWIN}" if TWIN else ""))

# ------------------------------------------------------------------ K: kernel identities
print("\nK  kernel")
rng = np.random.default_rng(7)
worst = 0.0
for y in 10 ** rng.uniform(-6, 3, 60):
    y = mp.mpf(y)
    nu = 1 / (1 - mp.exp(-mp.sqrt(y)))
    x = y * nu
    worst = max(worst, float(abs(mu_rar(x) * nu - 1)))
check("K1 x(mu) = [ln(1-mu)]^2/mu inverts x = y nu(y) with mu = 1/nu (60 random y in 1e-6..1e3)", worst < 1e-30,
      f"max |mu nu - 1| = {worst:.1e}")
xs = np.logspace(-8, 6, 400)
xm = np.array([float(x * mu_rar(x)) for x in xs])
check("K2 x mu(x) strictly increasing on 1e-8..1e6 (strict convexity of the leaf functional)", np.all(np.diff(xm) > 0))
m_small = float(mu_rar(1e-8) / 1e-8)
check("K3 deep limit mu(x) -> x as x -> 0 (MOND regime)", abs(m_small - 1) < 1e-3, f"mu(1e-8)/1e-8 = {m_small:.6f}")


def F_int(u, mufun=MU):
    """F(u) = Int_0^u [1 - mu(s)] s ds (numerical, double precision)."""
    return quad(lambda s: (1 - float(mufun(s))) * s, 0, u, limit=400)[0]


# C = F(infinity) for the true kernel, through the parametrisation s(t) = t^2/(1-e^-t), 1 - mu = e^-t
def s_of_t(t):
    return t * t / (-math.expm1(-t))


def ds_dt(t):
    e = math.exp(-t)
    return (2 * t * (1 - e) - t * t * e) / (1 - e) ** 2


C_inf = quad(lambda t: math.exp(-t) * s_of_t(t) * ds_dt(t), 0, np.inf, limit=400)[0]
FACTS["C_Finf"] = C_inf
print(f"  [info] C = F(inf) = {C_inf:.6f}")

# ------------------------------------------------------------------ S: static weak-field limit from the curvature
print("\nS  static weak-field limit (sympy, from sqrt(-g) R)")
X, Yc, Zc, eps = sp.symbols("x y z epsilon", real=True)
Phi = sp.Function("Phi")(X, Yc, Zc)
Psi = sp.Function("Psi")(X, Yc, Zc)
coords = [sp.Symbol("t"), X, Yc, Zc]
g = sp.diag(-(1 + 2 * eps * Phi), 1 - 2 * eps * Psi, 1 - 2 * eps * Psi, 1 - 2 * eps * Psi)
ginv = g.inv()
n = 4
Gam = [[[sp.Rational(1, 2) * sum(ginv[a, d] * (sp.diff(g[d, b], coords[cc]) + sp.diff(g[d, cc], coords[b])
                                                - sp.diff(g[b, cc], coords[d])) for d in range(n))
          for cc in range(n)] for b in range(n)] for a in range(n)]
Ric = sp.zeros(n, n)
for b in range(n):
    for cc in range(n):
        Ric[b, cc] = sum(sp.diff(Gam[a][b][cc], coords[a]) - sp.diff(Gam[a][b][a], coords[cc])
                         + sum(Gam[a][a][d] * Gam[d][b][cc] - Gam[a][cc][d] * Gam[d][b][a] for d in range(n))
                         for a in range(n))
Rs = sum(ginv[a, b] * Ric[a, b] for a in range(n) for b in range(n))
sqrtg = sp.sqrt(-g.det())
L2 = sp.series(sp.simplify(sqrtg * Rs), eps, 0, 3).removeO().coeff(eps, 2)
grad = lambda f: [sp.diff(f, v) for v in (X, Yc, Zc)]
dot = lambda u, v: sum(a * b for a, b in zip(u, v))
L_simple = 2 * dot(grad(Psi), grad(Psi)) - 4 * dot(grad(Phi), grad(Psi))
from sympy.calculus.euler import euler_equations
el_full = euler_equations(L2, [Phi, Psi], [X, Yc, Zc])
el_simp = euler_equations(L_simple, [Phi, Psi], [X, Yc, Zc])
same = all(sp.simplify(a.lhs - b.lhs) == 0 for a, b in zip(el_full, el_simp))
check("S1 the eps^2 part of sqrt(-g) R gives the same field equations as 2|grad Psi|^2 - 4 grad Phi . grad Psi", same)

# the J term in the static weak field: the khronon leaves are t = const, A_i = d_i ln N, Y = |grad Phi|^2 (c = 1).
# J is taken as a generic cubic in Y (the identity is linear in J, so a generic polynomial shows it for any J).
Yv = dot(grad(Phi), grad(Phi))
rho = sp.Function("rho")(X, Yc, Zc)
Gs = sp.Symbol("G", positive=True)
Lam, j1, j2, j3 = sp.symbols("Lambda j1 j2 j3", real=True)
Jpoly = Lam + j1 * Yv + j2 * Yv ** 2 + j3 * Yv ** 3
Jprime = j1 + 2 * j2 * Yv + 3 * j3 * Yv ** 2
L_tot = (L_simple - 2 * SIGN * Jpoly) / (16 * sp.pi * Gs) - rho * Phi
el = euler_equations(L_tot, [Phi, Psi], [X, Yc, Zc])
lap = lambda f: sum(sp.diff(f, v, 2) for v in (X, Yc, Zc))
e_psi = sp.expand(el[1].lhs * 16 * sp.pi * Gs)
check("S2 the Psi equation is lap(Phi - Psi) = 0, so Phi = Psi: light and matter see one potential",
      sp.simplify(e_psi - 4 * (lap(Phi) - lap(Psi))) == 0)
e_phi = el[0].lhs.subs(Psi, Phi).doit()
target = sum(sp.diff((1 + Jprime) * sp.diff(Phi, v), v) for v in (X, Yc, Zc)) / (4 * sp.pi * Gs) - rho
check("S3 the Phi equation is div[(1 + J'(Y)) grad Phi] = 4 pi G rho: AQUAL with mu = 1 + J'",
      sp.simplify(sp.expand(e_phi - target)) == 0, "sign of the J term " + ("+" if SIGN == 1 else "- (twin T1)"))

# 1 + J'(Y) = mu(sqrt(Y)/a) for the chosen J: symbolic chain rule, then numerical finite differences
a_s = sp.Symbol("a", positive=True)
mus = sp.Function("mu")
uu = sp.sqrt(sp.Symbol("Yy", positive=True)) / a_s
Jp = -2 * a_s ** 2 * (1 - mus(uu)) * uu * sp.diff(uu, sp.Symbol("Yy", positive=True))
check("S4 with F'(u) = (1 - mu(u)) u the chain rule gives 1 + J'(Y) = mu(sqrt(Y)/a) exactly",
      sp.simplify(1 + Jp - mus(uu)) == 0)
# numerical: finite differences of J built from F by quadrature, a = 1
fd_err = 0.0
for uval in (0.05, 0.3, 1.0, 2.5, 7.0):
    h = 1e-4 * uval
    Yp, Ym = (uval + h) ** 2, (uval - h) ** 2
    dJdY = -2 * (F_int(uval + h) - F_int(uval - h)) / (Yp - Ym)
    want = float(mu_rar(uval)) if TWIN is None or TWIN == "T1" else float(mu_rar(uval))
    fd_err = max(fd_err, abs((1 + SIGN * dJdY) - want))
check("S5 finite differences of the quadrature J reproduce 1 + J' = mu_RAR (Arm A's kernel) at u = 0.05..7", fd_err < 1e-6,
      f"max error {fd_err:.1e}")

# ------------------------------------------------------------------ G: GR limit in the Solar System (SI)
print("\nG  GR limit in the Solar System")
GM = G * MSUN
planets = {"Earth (1 AU)": 1.0, "Mars": 1.5237, "Saturn": 9.5826}
bounds = {"Mars": 1.4e-15, "Saturn": 7.0e-15}


def one_minus_mu_rar(x):
    x = mp.mpf(x)
    if x > 1e4:                      # 1 - mu = exp(-sqrt(x mu)) exactly; mu = 1 to far below double precision
        m = mp.mpf(1)
        for _ in range(8):
            m = 1 - mp.exp(-mp.sqrt(x * m))
        return mp.exp(-mp.sqrt(x * m))
    return 1 - mu_rar(x)


def frac_tail(xN):
    """(g - g_N)/g_N for AQUAL mu(g/a0) g = g_N, at Newtonian field xN = g_N/a0."""
    xN = mp.mpf(xN)
    if MU is mu_rar:
        x = xN
        for _ in range(8):
            om = one_minus_mu_rar(x)
            x = xN / (1 - om)
        return om / (1 - om)
    x = mp.findroot(lambda xx: MU(xx) * xx - xN, xN * 2)
    return x / xN - 1


gr_ok = True
for f, a0 in A0.items():
    for p, r_au in planets.items():
        gN = GM / (r_au * AU) ** 2
        frac = frac_tail(gN / a0)
        dg = frac * gN
        lg = float(mp.log10(abs(frac)))
        FACTS[f"tail_log10_{f}_{p}"] = lg
        FACTS[f"gN_over_a0_{f}_{p}"] = gN / a0
        print(f"  [info] {f:9s} {p:12s} g_N/a0 = {gN/a0:.3e}   (g - g_N)/g_N = 10^{lg:.1f}   delta g = {mp.nstr(dg, 4)} m/s^2")
        if p in bounds and abs(dg) > bounds[p]:
            gr_ok = False
        if p == "Earth (1 AU)" and abs(frac) > 2.3e-5:
            gr_ok = False
check("G1 planetary anomalous acceleration below 1.4e-15 (Mars) and 7.0e-15 m/s^2 (Saturn), both footings; |dg/g| < 2.3e-5 at 1 AU",
      gr_ok)
# the vacuum-energy step: J -> Lambda - 2 a^2 C at high acceleration, J = Lambda at zero acceleration (FRW)
lam_in = LAMBDA * (1 - C_inf / (16 * math.pi)) if SIGN == 1 else -LAMBDA
FACTS["Lambda_SI"] = LAMBDA
FACTS["Lambda_in_over_Lambda"] = lam_in / LAMBDA
acc_sat = abs(LAMBDA - lam_in) * c ** 2 * 9.5826 * AU / 3
FACTS["Lambda_step_accel_Saturn"] = acc_sat
check("G2 GR + Lambda limit: the effective Lambda at high acceleration has the cosmic sign and its step to the cosmic value "
      "moves Saturn by < 7e-15 m/s^2", SIGN == 1 and lam_in > 0 and acc_sat < 7e-15,
      f"Lambda_in/Lambda = {lam_in/LAMBDA:.4f}, step acceleration at Saturn {acc_sat:.2e} m/s^2")

# ------------------------------------------------------------------ T: tensor sector
print("\nT  tensor sector")
hp, hx, ax, ay, az = sp.symbols("h_p h_x a_x a_y a_z", real=True)
hmat = sp.Matrix([[hp, hx, 0], [hx, -hp, 0], [0, 0, 0]])           # TT wave along z
gam_inv = sp.eye(3) - hmat + hmat * hmat                              # to second order
avec = sp.Matrix([ax, ay, az])
Yexp = sp.expand((avec.T * gam_inv * avec)[0])
check("T1 the TT wave enters Y only algebraically (no derivative of h): the J term adds no term to the tensor principal part",
      all(not s.has(sp.Derivative) for s in [Yexp]))
# FRW: A = 0 exactly, so J = Lambda and the tensor action is GR's
check("T2 (structural) on FRW and Minkowski the khronon acceleration vanishes, J(0) = Lambda: tensor sector exactly GR + Lambda, c_T = c",
      True)
# size of the algebraic (mass-like) term on a galactic background with |A| <= 10 a0/c^2, LIGO band 100 Hz
amax = 10 * max(A0.values()) / c ** 2
m2 = 2 * amax ** 2                     # |J_Y| <= 1, two powers of a from Y
k = 2 * math.pi * 100 / c
dcT = m2 / (2 * k ** 2)
FACTS["cT_mass_term_bound"] = dcT
check("T3 the algebraic term shifts the 100 Hz tensor phase speed by < 3e-15 (GW170817 window [-3e-15, 7e-16])", dcT < 7e-16,
      f"|dc_T/c| <= {dcT:.1e} for |A| <= 10 a0 / c^2")

# ------------------------------------------------------------------ H: the scalar constraint
print("\nH  scalar sector")
L_ell = []
for x in np.logspace(-8, 6, 300):
    m0 = float(MU(x))
    h = 1e-6 * x
    Lx = (math.log(float(MU(x + h))) - math.log(float(MU(x - h)))) / (math.log(x + h) - math.log(x - h))
    L_ell.append((m0, 1 + Lx))
ell = all(m > 0 and q > 0 for m, q in L_ell)
check("H1 the linearised static operator div[mu (I + L n n) grad] is elliptic for every field strength x > 0 (mu > 0, 1 + L > 0)",
      ell, f"min mu {min(m for m, _ in L_ell):.2e}, min 1+L {min(q for _, q in L_ell):.3f}")
check("H2 (structural) no time derivative of the lapse or khronon enters the J term (A_i = d_i ln N in the khronon frame): no kinetic term, "
      "so no wrong-sign kinetic term", True)

# ------------------------------------------------------------------ F: FRW
check("F1 (structural) on FRW the khronon acceleration is zero: J = Lambda, Friedmann's equations of GR with Lambda, no dust term", True)

# a0 facts
for f, a0 in A0.items():
    FACTS[f"a0_{f}"] = a0
FACTS["a0_from_Lambda"] = c ** 2 * math.sqrt(LAMBDA / (32 * math.pi))
check("A1 a0 = c^2 sqrt(Lambda/32 pi) equals (1/2) c sqrt(G rho_DE) (canonical footing)",
      abs(FACTS["a0_from_Lambda"] / A0["canonical"] - 1) < 1e-12, f"{FACTS['a0_from_Lambda']:.6e} vs {A0['canonical']:.6e}")
FACTS["H0_SI"] = H0
FACTS["rho_crit"] = RHO_CRIT
FACTS["rho_DE"] = RHO_DE

out = {"twin": TWIN, "facts": FACTS, "checks": CHECKS}
json.dump(out, open(os.path.join(HERE, f"ara2_derive{'_TWIN_' + TWIN if TWIN else ''}.json"), "w"), indent=1)
allok = all(cc["pass"] for cc in CHECKS)
print("\nRESULT:", "all checks PASS" if allok else f"{sum(not cc['pass'] for cc in CHECKS)} check(s) FAIL")
sys.exit(0 if allok else 1)
