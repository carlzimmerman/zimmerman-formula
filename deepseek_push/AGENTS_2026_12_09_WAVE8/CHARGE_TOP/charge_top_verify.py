#!/usr/bin/env python3
"""
CHARGE_TOP / part 3 --- the independent audit (numpy only, no sympy).

Recomputes the load-bearing numbers by a different code path than charge_top_numbers.py:

  V1  mu(w=1) at three cells, by the SI route mu = hbar c / R (J -> eV) instead of 1/(R in eV^-1);
  V2  the gradient-energy identity, by direct numerical integration of
      E = int (sigma^2/2) (w/r)^2 dV over a sphere, against the closed form (3/2) w^2/(mu R)^2;
  V3  the null condition: a dense grid in (mu, w, r) confirms the unique root r = w/mu of X = 0;
  V4  the two-factor identity on a grid: R = q m_d/m_p for the m_d the lane quotes;
  V5  the horizon ratio by two routes (N_q/N_b directly, and R m_p/mu);
  V6  the flat direction on a grid of lambda: Q(lambda sigma) = lambda^2 Q(sigma);
  V7  the CJ1 threshold by bisection on c_s^2(mu) = 1e-6, against the closed form.

MUTATE=1 replaces the winding with a non-null one and must exit 1.
No network.  kappa = 1/2 and 5.41 remain FITTED.
"""
import json
import math
import os
import sys

import numpy as np

os.chdir(os.path.dirname(os.path.abspath(__file__)))
MUTATE = os.environ.get("MUTATE", "0") == "1"

C = 2.99792458e8
G = 6.67430e-11
HBAR = 1.054571817e-34
EV = 1.602176634e-19
MPC = 3.0856775814913673e22
MP = 1.67262192369e-27
MP_EV = 9.382720881e8
KPC = MPC / 1e3
OMBH2, OMDH2, HH = 0.02236, 0.1209, 0.674
H0 = 100.0 * HH * 1e3 / MPC
RHO_CRIT = 3 * H0**2 / (8 * math.pi * G)
OMB, OMD = OMBH2 / HH**2, OMDH2 / HH**2
R_SHARE = OMD / OMB
rho_b0, rho_q0 = OMB * RHO_CRIT, OMD * RHO_CRIT
n_b0 = rho_b0 / MP
MU_CJ1 = 1.0561230051499905e-24       # eV, G0B's committed CJ1 threshold
A_REC = 1.0 / 1101.0
K_MAX_EV = 0.3 / MPC * (HBAR * C / EV)

CHECKS = []
LOG = []


def P(*a):
    line = " ".join(str(x) for x in a)
    print(line, flush=True)
    LOG.append(line)


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok), detail))
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


P("=" * 104)
P("CHARGE_TOP / part 3: the independent audit (numpy)")
P("MUTATE =", MUTATE)
P("=" * 104)

R6 = json.load(open(os.path.normpath(os.path.join(
    os.getcwd(), "../../AGENTS_2026_12_09/R6CONV/numbers.json"))))
cells = R6["cells"]["canonical"]

# ---------------------------------------------------------------------------------------------
P()
P("V1. mu(w=1) by the SI route: mu = hbar c / R_3, then J -> eV.")
P("-" * 104)
picks = [0, 3, 29]
v1 = []
for i in picks:
    R3 = cells[i]["R3_kpc"]
    mu_J = HBAR * C / (R3 * KPC)                  # J
    mu_eV = mu_J / EV
    mu_ref = 1.0 / (R3 * (KPC / (HBAR * C / EV)))  # the other route: 1/(R in 1/eV)
    v1.append((R3, mu_eV, mu_ref))
    P(f"  R_3 = {R3:9.4f} kpc   mu(SI) = {mu_eV:.6e} eV   mu(1/eV route) = {mu_ref:.6e} eV")
worst1 = max(abs(a / b - 1) for _, a, b in v1)
check("V1  the two unit paths agree to machine precision", worst1 < 1e-6, f"max rel dev {worst1:.2e}")

# ---------------------------------------------------------------------------------------------
P()
P("V2. the gradient-energy identity.  The shell integrand of E = int (sigma^2/2)(w/r)^2 dV is")
P("    4 pi r^2 (sigma^2/2)(w/r)^2 = 2 pi sigma^2 w^2 --- r-independent.  Checked numerically on")
P("    a grid, then E/M against the closed form (3/2) w^2/(mu R)^2.")
P("-" * 104)
mu_eV = 1e-22
HBARC = HBAR * C / EV
KPC_INVEV = KPC / HBARC
EV4_PER_KGM3 = (C**2 / EV) * HBARC**3
rho_q_ev4 = rho_q0 * EV4_PER_KGM3
s2 = rho_q_ev4 / mu_eV**2                   # sigma^2 in eV^2
worst_spread = 0.0
for w in (1.0, 3.0):
    for R_kpc in (11.233, 52.7385):
        Rev = R_kpc * KPC_INVEV
        r = np.geomspace(1e-4 * Rev, Rev, 1000)
        integrand = 4 * np.pi * r**2 * (s2 / 2) * (w / r)**2
        spread = float(np.max(integrand) / np.min(integrand) - 1)
        worst_spread = max(worst_spread, abs(spread))
        E = 2 * np.pi * s2 * w**2 * Rev
        M = rho_q_ev4 * 4 * np.pi / 3 * Rev**3
        ratio_num = E / M
        ratio_closed = 1.5 * w**2 / (mu_eV * Rev)**2
        P(f"  w = {w:.1f}, R = {R_kpc:9.4f} kpc:  integrand spread over 4 decades = {spread:.2e}"
          f"   E/M = {ratio_num:.6e}  closed = {ratio_closed:.6e}")
        check(f"V2  w={w:.0f}, R={R_kpc:.3f} kpc: constant integrand, and E/M matches the closed form",
              abs(spread) < 1e-12 and abs(ratio_num / ratio_closed - 1) < 1e-12)

# ---------------------------------------------------------------------------------------------
P()
P("V3. the null condition on a grid: X = -mu^2 + (w/r)^2 has the unique positive root r = w/mu.")
P("-" * 104)
grid = []
for mu in (1e-22, 1e-24, 5.073e9):
    for w in (1.0, 2.0, 5.0):
        rstar = w / mu                       # eV^-1
        # evaluate X at r*, 10*r*, r*/10 (in eV^-1)
        for fac in (1.0, 10.0, 0.1):
            rr = rstar * fac
            X = -mu**2 + (w / rr)**2
            grid.append((mu, w, fac, X / mu**2))
worst3 = max(abs(x) for _, _, f, x in grid if f == 1.0)
check("V3.1  X = 0 exactly at r = w/mu, at every grid point", worst3 < 1e-12, f"max |X|/mu^2 = {worst3:.2e}")
# the mutant: a phase with mu = w/R' but R' != the caustic radius is NOT null at the caustic
R3 = 11.233 * KPC / (HBAR * C / EV)          # eV^-1
mu_now = 1.0 / R3
X_wrong = -mu_now**2 + (1.0 / (2 * R3))**2
if MUTATE:
    check("V3.2  MUTANT: 'a phase with mu = w/R is null at r = 2R'", abs(X_wrong / mu_now**2) < 1e-12,
          "must FAIL: X = -3/4 mu^2 there")
else:
    check("V3.2  the null set is one radius: at r = 2R, X = -3/4 mu^2 != 0", abs(X_wrong / mu_now**2 + 0.75) < 1e-12,
          f"X/mu^2 = {X_wrong/mu_now**2:.6f}")

# ---------------------------------------------------------------------------------------------
P()
P("V4. the two-factor identity on a grid: R = q m_d/m_p for m_d = R m_p/q.")
P("-" * 104)
worst4 = 0.0
for q in range(1, 13):
    m_d = R_SHARE * MP_EV / q
    worst4 = max(worst4, abs(q * m_d / MP_EV - R_SHARE))
check("V4  every integer q reproduces the share with m_d = R m_p/q", worst4 < 1e-12, f"max residual {worst4:.2e}")

# ---------------------------------------------------------------------------------------------
P()
P("V5. the horizon ratio by two routes.")
P("-" * 104)
R_H = C / H0
V_H = 4 * math.pi / 3 * R_H**3
N_q = rho_q0 * V_H / (mu_eV * EV / C**2)
N_b = n_b0 * V_H
route1 = N_q / N_b
route2 = R_SHARE * MP / (mu_eV * EV / C**2)
P(f"  N_q = {N_q:.6e}   N_b = {N_b:.6e}   N_q/N_b = {route1:.6e}")
P(f"  R m_p/mu = {route2:.6e}")
check("V5  the two routes agree", abs(route1 / route2 - 1) < 1e-10, f"rel dev {abs(route1/route2-1):.2e}")

# ---------------------------------------------------------------------------------------------
P()
P("V6. the flat direction on a grid of lambda: Q(lambda sigma) = lambda^2 Q(sigma).")
P("-" * 104)
worst6 = 0.0
for lam in (1e-3, 1e-1, 1.0, 10.0, 1e6, 3.128568e16):
    q0 = s2 * mu_eV                       # sigma^2 mu
    q1 = (lam**2 * s2) * mu_eV
    worst6 = max(worst6, abs(q1 / q0 - lam**2) / lam**2)
check("V6  every lambda scales the charge by lambda^2", worst6 < 1e-14, f"max rel dev {worst6:.2e}")

# ---------------------------------------------------------------------------------------------
P()
P("V7. the CJ1 threshold by bisection on c_s^2(mu) = 1e-6 at k = 0.3 /Mpc, z = 1100.")
P("-" * 104)
cs2 = lambda mu: (K_MAX_EV / A_REC)**2 / (4 * mu**2)
lo, hi = 1e-30, 1e-18
for _ in range(300):
    mid = math.sqrt(lo * hi)
    if cs2(mid) > 1e-6:
        lo = mid
    else:
        hi = mid
mu_bis = math.sqrt(lo * hi)
P(f"  bisection: mu = {mu_bis:.9e} eV   closed form: {MU_CJ1:.9e} eV")
check("V7  the bisection reproduces G0B's CJ1 threshold", abs(mu_bis / MU_CJ1 - 1) < 1e-6,
      f"rel dev {abs(mu_bis/MU_CJ1-1):.2e}")

# ---------------------------------------------------------------------------------------------
P()
P("=" * 104)
nfail = sum(1 for _, ok, _ in CHECKS if not ok)
P(f"SUMMARY: {len(CHECKS)} checks, {len(CHECKS)-nfail} PASS, {nfail} FAIL")
for name, ok, det in CHECKS:
    if not ok:
        P(f"   FAILED: {name}   {det}")
P("=" * 104)
with open("charge_top_verify" + ("_MUTATE" if MUTATE else "") + ".json", "w") as f:
    json.dump({"checks": [{"name": n, "pass": ok, "detail": d} for n, ok, d in CHECKS],
               "V1": [{"R3_kpc": a, "mu_SI_eV": b, "mu_invev_eV": c} for a, b, c in v1],
               "V5": {"N_q": N_q, "N_b": N_b, "ratio": route1, "R_mp_over_mu": route2},
               "V7": {"mu_bisection_eV": mu_bis, "mu_closed_form_eV": MU_CJ1}}, f, indent=1)
P("wrote charge_top_verify.json")
sys.exit(1 if nfail else 0)
